"""将表格中的一条生物关系整理为可追溯的记录。"""


def make_relation(row, *, columns, metadata=None):
    """读取作用双方和关系，保留状态、位点及其他随附说明。"""
    location = f"{row['source_file']}:{row['source_line']}"
    cells = row["values"]
    fields = dict(metadata or {})

    for field, column in columns.items():
        if field in fields:
            raise ValueError(f"{location}: 字段 {field!r} 同时来自列和共用说明")
        if column not in cells:
            raise ValueError(f"{location}: 原表缺少列 {column!r}")
        fields[field] = cells[column]

    for field in ("source_object", "relation", "target_object"):
        value = fields.get(field)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{location}: 缺少关系字段 {field!r}")

    return {
        "kind": "relation",
        "source_file": row["source_file"],
        "source_line": row["source_line"],
        "fields": fields,
    }
