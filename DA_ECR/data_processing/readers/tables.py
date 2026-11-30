"""读取带表头的 CSV 或 TSV，并保留每条记录的来源。"""

import csv
from pathlib import Path


def read_table(path):
    """逐条返回来源文件、起始行号和以表头为键的原始文本值。"""
    path = Path(path)
    delimiters = {".csv": ",", ".tsv": "\t"}
    suffix = path.suffix.lower()

    if suffix not in delimiters:
        raise ValueError(f"{path}: 目前支持 .csv 和 .tsv 文件")

    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter=delimiters[suffix], strict=True)
        try:
            headers = next(reader, None)
            if not headers or any(not name.strip() for name in headers):
                raise ValueError(f"{path}: 缺少表头或存在空列名")
            if len(headers) != len(set(headers)):
                raise ValueError(f"{path}: 表头存在重复列名")

            while True:
                start_line = reader.line_num + 1
                values = next(reader, None)
                if values is None:
                    break
                if not values:
                    continue
                if len(values) != len(headers):
                    raise ValueError(
                        f"{path}:{start_line}: 应有 {len(headers)} 列，"
                        f"实际有 {len(values)} 列"
                    )

                yield {
                    "source_file": str(path),
                    "source_line": start_line,
                    "values": dict(zip(headers, values)),
                }
        except csv.Error as error:
            raise ValueError(
                f"{path}:{reader.line_num}: 表格格式有误：{error}"
            ) from error
