"""整理反应速率公式及其对各分子状态的化学计量贡献。"""

import json
from math import isfinite


def make_reaction_formula(row, *, columns, metadata=None):
    """读取一条反应公式。化学计量可来自 JSON 单元格或随附说明。"""
    location = f"{row['source_file']}:{row['source_line']}"
    cells = row["values"]
    fields = dict(metadata or {})

    for field, column in columns.items():
        if field in fields:
            raise ValueError(f"{location}: 字段 {field!r} 同时来自列和共用说明")
        if column not in cells:
            raise ValueError(f"{location}: 原表缺少列 {column!r}")
        fields[field] = cells[column]

    for field in ("reaction_id", "rate_expression"):
        value = fields.get(field)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{location}: 缺少公式字段 {field!r}")

    coefficients = fields.get("stoichiometry")
    if isinstance(coefficients, str):
        try:
            coefficients = json.loads(coefficients)
        except json.JSONDecodeError as error:
            raise ValueError(f"{location}: 化学计量列不是有效 JSON") from error

    if not isinstance(coefficients, dict) or not coefficients:
        raise ValueError(f"{location}: stoichiometry 需要给出状态名和对应系数")

    for state, coefficient in coefficients.items():
        if not isinstance(state, str) or not state.strip():
            raise ValueError(f"{location}: 化学计量中存在空状态名")
        if type(coefficient) not in (int, float):
            raise ValueError(f"{location}: 状态 {state!r} 的系数必须是数值")
        if not isfinite(coefficient) or coefficient == 0:
            raise ValueError(f"{location}: 状态 {state!r} 的系数必须有限且非零")

    fields["stoichiometry"] = coefficients
    return {
        "kind": "reaction_formula",
        "source_file": row["source_file"],
        "source_line": row["source_line"],
        "fields": fields,
    }
