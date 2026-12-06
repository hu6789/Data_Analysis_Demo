import csv
import runpy
from pathlib import Path

case = Path(__file__).resolve().parent
reader = runpy.run_path(str(case / "read_early_tracks.py"))
RemoteBigWig = reader["RemoteBigWig"]
regions = reader["REGIONS"]

out = case / "evidence" / "recovery_range_signals.tsv"
fields = ["condition", "assay", "rep", "gsm", "file", "region",
          "covered_bp", "region_bp", "mean0", "url"]
rows = {}
if out.exists():
    with out.open() as f:
        rows = {r["gsm"]: r for r in csv.DictReader(f, delimiter="\t")}

def save():
    tmp = out.with_suffix(".tmp")
    with tmp.open("w", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows.values())
    tmp.replace(out)

conditions = [
    ("基线0h", "0h"),
    ("耗竭15h", "15h"),
    ("恢复4.5h", "4.5h_Recovery"),
    ("恢复9h", "9h_Recovery"),
]

print("\n开始恢复实验", flush=True)
for i, (condition, label) in enumerate(conditions):
    for assay, first in (("ATAC", 5896532), ("TT", 5896524)):
        region, start, end = regions[assay]
        for rep in (1, 2):
            gsm = "GSM%d" % (first + 2*i + rep - 1)
            if gsm in rows:
                continue
            strand = "_plus" if assay == "TT" else ""
            name = f"{gsm}_{assay}-seq_{label}_rep{rep}{strand}.bw"
            url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5896nnn/{gsm}/suppl/{name}"
            print("局部读取", name, flush=True)
            track = RemoteBigWig(url)
            try:
                value, covered = track.mean_signal("chr3", start, end)
            except Exception as exc:
                raise SystemExit(f"停在 {gsm}：{exc}\n已完成的行保留在 {out}")
            rows[gsm] = dict(zip(fields, [
                condition, assay, rep, gsm, name, region,
                covered, end-start, value, url]))
            save()

print("\n条件       测定  重复   区间均值   覆盖bp/总bp   相对本批0h")
baseline = {}
for condition, _ in conditions:
    for assay in ("ATAC", "TT"):
        for rep in (1, 2):
            row = next(r for r in rows.values()
                       if r["condition"] == condition and r["assay"] == assay
                       and int(r["rep"]) == rep)
            value = float(row["mean0"])
            covered = int(row["covered_bp"])
            key = (assay, rep)
            if condition == "基线0h":
                baseline[key] = value if covered else None
            ref = baseline[key]
            ratio = f"{value/ref:.3f}" if ref and covered else "NA"
            print(f"{condition:8} {assay:4} {rep}   {value:9.4f}   "
                  f"{covered}/{row['region_bp']}   {ratio}")
print("已保存", out)
