"""在同一参考背景下，合算多条直接 TF 边的局部起始率变化。"""

from math import fsum, isfinite


RATE_UNIT = "initiations/(copy*min)"


def _number(value, label):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError(f"{label}: 需要有限数值")
    return value


def evaluate_additive_rate_changes(plan, base, readings):
    """只读本轮已取得的 base 与 TF 状态；各边都从同一个参考背景计算。"""
    if plan.get("combination_rule") != "additive_rate_changes":
        raise ValueError("需要 additive_rate_changes 组合规则")
    if not plan.get("source"):
        raise ValueError("加和规则缺少来源")
    reference_id = plan.get("base_reference_id")
    if not reference_id or base.get("base_reference_id") != reference_id:
        raise ValueError("GeneBase 与加和公式的参考定义不一致")
    if base.get("unit") != RATE_UNIT or not base.get("source"):
        raise ValueError("GeneBase 缺少起始率单位或来源")
    base_value = _number(base.get("value"), "GeneBase")
    if base_value < 0:
        raise ValueError("GeneBase 不能为负")

    terms = plan.get("terms")
    if not isinstance(terms, list) or len(terms) < 2:
        raise ValueError("多 B 加和需要至少两条直接作用边")

    steps = []
    edges = set()
    for term in terms:
        edge = term.get("edge_id")
        if not isinstance(edge, str) or not edge.strip() or edge in edges:
            raise ValueError(f"直接作用边编号缺失或重复：{edge!r}")
        edges.add(edge)

        state = term.get("state_id")
        if not isinstance(state, str) or not state or state not in readings:
            raise ValueError(f"{edge}: 缺少本轮状态 {state!r}")
        if term.get("base_reference_id") != reference_id:
            raise ValueError(f"{edge}: 局部系数与 GeneBase 的参考定义不一致")
        if not term.get("source"):
            raise ValueError(f"{edge}: 局部系数缺少来源")

        reading = readings[state]
        input_unit = term.get("input_unit")
        if not input_unit or reading.get("unit") != input_unit:
            raise ValueError(f"{edge}: {state} 的输入单位不匹配")
        # 分子、分母分别保存，避免把倍数斜率当成起始率斜率。
        if (term.get("slope_output_unit") != RATE_UNIT
                or term.get("slope_input_unit") != input_unit):
            raise ValueError(f"{edge}: 斜率必须是起始率变化除以该输入单位")

        x = _number(reading.get("value"), state)
        ref = _number(term.get("reference"), f"{edge}.reference")
        low = _number(term.get("valid_min"), f"{edge}.valid_min")
        high = _number(term.get("valid_max"), f"{edge}.valid_max")
        slope = _number(term.get("slope"), f"{edge}.slope")
        if not low < high or not (low <= ref <= high and low <= x <= high):
            raise ValueError(f"{edge}: 参考值或本轮输入超出局部标定范围")

        delta = _number(slope * (x - ref), f"{edge}.delta_rate")
        steps.append({
            "edge_id": edge, "state_id": state, "value": x, "reference": ref,
            "input_unit": input_unit, "slope": slope,
            "slope_output_unit": RATE_UNIT, "slope_input_unit": input_unit,
            "delta_rate": delta, "source": term["source"],
        })

    try:
        value = fsum([base_value] + [step["delta_rate"] for step in steps])
    except OverflowError as exc:
        raise ValueError("多 B 合算超出数值范围") from exc
    if not isfinite(value) or value < 0:
        raise ValueError("多 B 合算得到无效起始率，请核对公式适用范围")

    return {
        "combination_rule": plan["combination_rule"],
        "combination_source": plan["source"],
        "base_reference_id": reference_id,
        "base": dict(base), "steps": steps, "value": value, "unit": RATE_UNIT,
    }
