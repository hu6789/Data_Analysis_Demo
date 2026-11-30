"""将表格中的一条数值读数整理为可追溯的观测记录。"""

from math import isfinite


def make_observation(row, *, columns, metadata=None):
    """columns 指定各字段来自哪一列；metadata 提供整张表共用的说明。"""
    location = f"{row['source_file']}:{row['source_line']}"
    cells = row["values"]
    fields = dict(metadata or {})

    for field, column in columns.items():
        if field in fields:
            raise ValueError(f"{location}: 字段 {field!r} 同时来自列和共用说明")
        if column not in cells:
            raise ValueError(f"{location}: 原表缺少列 {column!r}")
        fields[field] = cells[column]

    for field in ("object_id", "quantity"):
        if not str(fields.get(field) or "").strip():
            raise ValueError(f"{location}: 缺少观测字段 {field!r}")

    if "value" not in columns:
        raise ValueError(f"{location}: 需要指定读数 value 来自哪一列")

    raw_value = fields.pop("value")
    text = raw_value.strip()
    value = None
    if text:
        try:
            value = float(text)
        except ValueError as error:
            raise ValueError(f"{location}: 无法解释数值 {raw_value!r}") from error
        if not isfinite(value):
            raise ValueError(f"{location}: 读数 {raw_value!r} 不是有限数值")

    return {
        "kind": "observation",
        "source_file": row["source_file"],
        "source_line": row["source_line"],
        "fields": fields,
        "raw_value": raw_value,
        "value": value,
    }
