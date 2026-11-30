"""根据历史观测的测量性质，选择对应的轨迹核对方法。"""

from math import isfinite

from .compare_interval import compare_initiation_interval
from .compare_state import compare_state_observation


def _time_field(fields, name):
    """表格字段可保留原始文本，核对时才将时间转换成数值。"""
    raw = fields.get(name)
    if isinstance(raw, bool) or not isinstance(raw, (str, int, float)):
        raise ValueError(f"{name} 需要是有限的时间数值")
    try:
        value = float(raw)
    except (ValueError, OverflowError) as error:
        raise ValueError(f"{name} 不是有效时间：{raw!r}") from error
    if not isfinite(value):
        raise ValueError(f"{name} 需要是有限的时间数值")
    return value


def compare_history_observation(evidence_id, record, trace, cell):
    """比较一条历史观测；返回带原始来源的 matched 或 gap 结果。"""
    if record["kind"] != "observation":
        raise ValueError(f"{evidence_id}: 需要 observation 历史记录")
    if (trace["cell_id"], trace["graph_id"]) != (cell["cell_id"], cell["graph_id"]):
        raise ValueError("所给轨迹与 cell 快照的身份不一致")

    fields = record["fields"]
    quantity = fields.get("quantity")
    result = {
        "observation_id": evidence_id,
        "source_file": record["source_file"],
        "source_line": record["source_line"],
        "quantity": quantity,
        "observed": record.get("value"),
        "unit": fields.get("unit"),
        "context_id": fields.get("context_id"),
        "model_context_id": cell.get("context_id"),
        "graph_id": trace["graph_id"],
        "cell_id": trace["cell_id"],
    }

    def gap(reason, **details):
        return {**result, "status": "gap", "reason": reason, **details}

    if not fields.get("context_id") or not cell.get("context_id"):
        return gap("missing_context")
    if fields["context_id"] != cell["context_id"]:
        return gap("context_mismatch")

    # 若观测还指明具体 graph 或 cell，这些限定也要满足。
    for key in ("graph_id", "cell_id"):
        if fields.get(key) and fields[key] != cell[key]:
            return gap(f"{key}_mismatch", **{f"observation_{key}": fields[key]})

    if quantity == "state_amount":
        target_key, time_keys = "state_id", ("time",)
    elif quantity == "initiations_during_interval":
        target_key, time_keys = "behavior_id", ("start", "end")
    else:
        return gap("unsupported_quantity")

    required = (target_key, "unit", "time_unit", *time_keys)
    missing = [key for key in required if fields.get(key) in (None, "")]
    if missing:
        return gap("missing_fields", missing_fields=missing)
    if record.get("value") is None:
        return gap("missing_observed_value")

    observation = {
        "observation_id": evidence_id,
        "quantity": quantity,
        "unit": fields["unit"],
        "value": record["value"],
        "time_unit": fields["time_unit"],
        target_key: fields[target_key],
    }
    try:
        for key in time_keys:
            observation[key] = _time_field(fields, key)
        if quantity == "state_amount":
            comparison = compare_state_observation(observation, trace, cell)
        else:
            comparison = compare_initiation_interval(observation, trace)
    except ValueError as error:
        raise ValueError(
            f"{record['source_file']}:{record['source_line']} ({evidence_id}): {error}"
        ) from error

    return {**result, **comparison}
