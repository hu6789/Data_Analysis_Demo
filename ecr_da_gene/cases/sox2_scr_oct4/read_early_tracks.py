import csv
import math
import re
import struct
import time
import zlib
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import URLError
from http.client import IncompleteRead

CASE = Path(__file__).resolve().parent
OUT = CASE / "evidence" / "early_range_signals.tsv"
OUT.parent.mkdir(parents=True, exist_ok=True)
SERIES = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174774/suppl"
SAMPLES = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5327nnn"

# mm10，0-based，右端不包含。TT 只选正链文件。
REGIONS = {
    "OCT4": ("OCT4_peak_10469", 34757702, 34758399),
    "SOX2": ("OCT4_peak_10469", 34757702, 34758399),
    "ATAC": ("ATAC_peak_29030", 34757810, 34758151),
    "TT":   ("transcript_11843_plus", 34649288, 34677838),
}

class RemoteBigWig:
    def __init__(self, url):
        self.url = url
        self.received = 0

    def read(self, offset, size):
        if not 0 < size <= 16 * 1024 * 1024:
            raise ValueError("索引给出的数据块大小异常：%d" % size)
        end = offset + size - 1
        for attempt in range(3):
            req = Request(self.url, headers={
                "Range": "bytes=%d-%d" % (offset, end),
                "Accept-Encoding": "identity",
            })
            try:
                with urlopen(req, timeout=40) as response:
                    span = response.headers.get("Content-Range", "")
                    expected = r"bytes %d-%d/\d+" % (offset, end)
                    if response.getcode() != 206 or not re.fullmatch(expected, span):
                        raise ValueError("服务器未按指定区间返回数据：" + span)
                    data = response.read(size)
                    if len(data) != size:
                        raise OSError("区间数据未收全")
                    self.received += size
                    return data
            except (URLError, OSError, IncompleteRead):
                if attempt == 2:
                    raise
                time.sleep(2 ** attempt)

    def chromosome_id(self, tree, chrom):
        magic, _, key_size, value_size = struct.unpack_from(
            "<4I", self.read(tree, 32))
        if magic != 0x78CA8C91 or value_size != 8:
            raise ValueError("染色体索引格式异常")
        target = chrom.encode()
        node = tree + 32
        while True:
            leaf, _, count = struct.unpack("<BBH", self.read(node, 4))
            stride = key_size + 8
            entries = self.read(node + 4, count * stride)
            child = None
            for i in range(0, len(entries), stride):
                key = entries[i:i+key_size].rstrip(b"\0")
                pos = i + key_size
                if leaf and key == target:
                    return struct.unpack_from("<I", entries, pos)[0]
                if not leaf and key <= target:
                    child = struct.unpack_from("<Q", entries, pos)[0]
            if leaf or child is None:
                raise ValueError("轨迹中找不到 " + chrom)
            node = child

    def blocks(self, index, cid, start, end):
        if struct.unpack_from("<I", self.read(index, 48))[0] != 0x2468ACE0:
            raise ValueError("区间索引格式异常")
        pending = [index + 48]
        found = set()
        while pending:
            node = pending.pop()
            leaf, _, count = struct.unpack("<BBH", self.read(node, 4))
            stride = 32 if leaf else 24
            entries = self.read(node + 4, count * stride)
            for i in range(0, len(entries), stride):
                c0, p0, c1, p1, ptr = struct.unpack_from("<4IQ", entries, i)
                if (c0, p0) >= (cid, end) or (c1, p1) <= (cid, start):
                    continue
                if leaf:
                    size = struct.unpack_from("<Q", entries, i + 24)[0]
                    found.add((ptr, size))
                else:
                    pending.append(ptr)
        return sorted(found)

    def mean_signal(self, chrom, start, end):
        header = self.read(0, 64)
        magic, _, _, tree, _, index = struct.unpack_from("<IHHQQQ", header)
        if magic != 0x888FFC26:
            raise ValueError("不是预期的小端 bigWig")
        compressed = struct.unpack_from("<I", header, 52)[0] > 0
        cid = self.chromosome_id(tree, chrom)
        total, covered = 0.0, 0
        for ptr, size in self.blocks(index, cid, start, end):
            block = self.read(ptr, size)
            if compressed:
                block = zlib.decompress(block)
            pos = 0
            while pos < len(block):
                c, first, _, step, span, kind, _, n = struct.unpack_from(
                    "<5IBBH", block, pos)
                pos += 24
                for j in range(n):
                    if kind == 1:
                        a, b, value = struct.unpack_from("<IIf", block, pos)
                        pos += 12
                    elif kind == 2:
                        a, value = struct.unpack_from("<If", block, pos)
                        b = a + span
                        pos += 8
                    elif kind == 3:
                        value = struct.unpack_from("<f", block, pos)[0]
                        a = first + j * step
                        b = a + span
                        pos += 4
                    else:
                        raise ValueError("未知 bigWig 记录类型：%d" % kind)
                    if c == cid:
                        overlap = max(0, min(b, end) - max(a, start))
                        if overlap:
                            total += overlap * value
                            covered += overlap
        if covered > end - start or not math.isfinite(total):
            raise ValueError("覆盖长度或信号异常")
        return total / (end - start), covered

def jobs():
    for i, hour in enumerate((0, 3, 6)):
        for assay, prefix in (("OCT4", "Oct4"), ("SOX2", "Sox2")):
            name = "GSE174774_%s_%dh.bw" % (prefix, hour)
            yield assay, hour, "series", name, SERIES + "/" + name
        for assay, first in (("ATAC", 5327538), ("TT", 5327526)):
            for rep in (1, 2):
                gsm = "GSM%d" % (first + 2*i + rep - 1)
                strand = "_plus" if assay == "TT" else ""
                name = "%s_%s-seq_%dh_rep%d%s.bw" % (
                    gsm, assay, hour, rep, strand)
                yield assay, hour, str(rep), name, "%s/%s/suppl/%s" % (
                    SAMPLES, gsm, name)

fields = ["assay", "hour", "rep", "file", "url", "region", "chrom",
          "bed_start", "bed_end", "covered_bp", "region_bp", "mean0"]
rows = {}
if OUT.exists():
    with OUT.open() as f:
        rows = {r["file"]: r for r in csv.DictReader(f, delimiter="\t")}

baseline = {}
print("测定  时间  重复  区间均值  覆盖bp/区间bp  相对0h", flush=True)
for assay, hour, rep, name, url in jobs():
    if name not in rows:
        region, start, end = REGIONS[assay]
        print("正在局部读取", name, flush=True)
        track = RemoteBigWig(url)
        try:
            value, covered = track.mean_signal("chr3", start, end)
        except Exception as exc:
            raise SystemExit("停在 %s：%s\n已完成的行保留在 %s" % (name, exc, OUT))
        rows[name] = dict(zip(fields, [
            assay, hour, rep, name, url, region, "chr3", start, end,
            covered, end-start, value]))
        tmp = OUT.with_suffix(".tmp")
        with tmp.open("w", newline="") as f:
            w = csv.DictWriter(f, fields, delimiter="\t")
            w.writeheader()
            w.writerows(rows.values())
        tmp.replace(OUT)
        print("  本轨迹实际读取 %.1f KiB" % (track.received / 1024), flush=True)

    row = rows[name]
    v = float(row["mean0"])
    k = (assay, rep)
    if hour == 0:
        baseline[k] = v
    ratio = ("%.3f" % (v / baseline[k])
             if baseline[k] > 0 and int(row["covered_bp"]) > 0 else "NA")
    print("%-5s %dh  %-6s %.6g  %s/%s  %s" %
          (assay, hour, rep, v, row["covered_bp"], row["region_bp"], ratio),
          flush=True)
print("已保存", OUT)
