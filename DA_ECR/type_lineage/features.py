"""从已完成的一个 tick 提取 lineage 判据需要的读数。"""

from math import isfinite


BEHAVIOR_FIELDS = {
    "behavior_request": "requested_initiations",
    "behavior_tuned_request": "tuned_initiations",
    "behavior_actual": "actual_initiations",
}


def _text(spec, key):
    value = spec.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{spec.get('id', '?')}: {key} 需要非空文本")
    return value


def read_tick_feature(spec, tick, cell):
    """spec 声明一个读数；返回 available 或带原因的 missing。"""
    feature_id = _text(spec, "id")
    source = _text(spec, "source")
    expected_unit = _text(spec, "unit")
    result = {
        "feature_id": feature_id,
        "source": source,
        "tick": tick["tick"],
        "unit": expected_unit,
    }

    def missing(reason, **details):
        return {**result, "status": "missing", "reason": reason, **details}

    if source == "end_state":
        state_id = _text(spec, "state_id")
        result.update(
            state_id=state_id,
            time_kind="point",
            time_s=tick["end_s"],
            trace_field="end_state",
        )
        states = tick["end_state"]
        if state_id not in states:
            return missing("state_missing_at_tick")
        definition = cell["initial_states"].get(state_id)
        if definition is None or not definition.get("unit"):
            return missing("state_unit_unknown")
        actual_unit = definition["unit"]
        value = states[state_id]

    elif source in BEHAVIOR_FIELDS:
        behavior_id = _text(spec, "behavior_id")
        field = BEHAVIOR_FIELDS[source]
        result.update(
            behavior_id=behavior_id,
            time_kind="interval",
            start_s=tick["start_s"],
            end_s=tick["end_s"],
            trace_field=field,
        )
        if "behavior" not in tick:
            return missing("behavior_stage_missing")
        matches = [
            step for step in tick["behavior"]["steps"]
            if step["behavior_id"] == behavior_id
        ]
        if not matches:
            return missing("behavior_missing")
        if len(matches) > 1:
            return missing("ambiguous_behavior")
        step = matches[0]
        if field not in step:
            return missing("behavior_field_missing")
        actual_unit = step.get("unit")
        value = step[field]

    else:
        raise ValueError(f"{feature_id}: 未接入的读数来源 {source!r}")

    if actual_unit != expected_unit:
        return missing("unit_mismatch", trace_unit=actual_unit)
    if value is None:
        return missing("value_missing")
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError(f"{feature_id}: tick {tick['tick']} 的 {source} 读数无效")
    return {**result, "status": "available", "value": value}
