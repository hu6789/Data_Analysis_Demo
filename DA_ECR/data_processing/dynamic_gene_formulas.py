"""把一行已映射字段整理成 dynamic_gene_formula 历史记录。"""

import json
from copy import deepcopy

from model_output.select_dynamic_gene import _check_plan, _input_signature


def _structured_field(fields, name, expected_type):
    value = fields[name]
    if isinstance(value, str):
        try:
            value = json.loads(value)
        except ValueError as error:
            raise ValueError(f"{name} 中的 JSON 无法解析：{error}") from error

    if not isinstance(value, expected_type):
        label = "列表" if expected_type is list else "对象"
        raise ValueError(f"{name} 需要一个 JSON {label}")
    return value


def build_dynamic_gene_record(fields, *, source_file, source_line):
    """接收列映射和 metadata 合并后的字段，返回可交给历史模块的记录。"""
    location = f"{source_file}:{source_line}"
    try:
        data = deepcopy(fields)
        for name in ("object_id", "context_id", "purpose"):
            value = data[name]
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"{name} 需要非空文本")

        if data["purpose"] != "dynamic_transcription":
            raise ValueError("动态 Gene 公式的 purpose 需要是 dynamic_transcription")

        bindings = _structured_field(data, "bindings", list)
        plan = _structured_field(data, "plan", dict)

        # 与历史选择器使用相同的边、角色和状态一致性检查。
        _input_signature(bindings)
        _check_plan(data["object_id"], bindings, plan)

        data["bindings"] = bindings
        del data["plan"]
        record = {
            "kind": "dynamic_gene_formula",
            "source_file": str(source_file),
            "source_line": source_line,
            "fields": data,
            "plan": plan,
        }
        # Python 的 JSON 读取器可以接受 NaN，正式历史需要可移植的 JSON 数值。
        json.dumps(record, allow_nan=False)
        return record
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(f"{location}: 动态 Gene 公式记录无效：{error}") from error
