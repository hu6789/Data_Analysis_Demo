"""将区间内的转录起始量观测，与完整覆盖该窗口的 Behavior 轨迹核对。"""

from math import fsum, isclose, isfinite

from .forward import convert_time


def _same_time(a, b):
    return isclose(a, b, rel_tol=0, abs_tol=1e-9)


def compare_initiation_interval(observation, trace):
    """对指定 Behavior 的实际起始量求和；时间以模拟起点为零。"""
    behavior_id = observation["behavior_id"]
    result = {
        "observation_id": observation["observation_id"],
        "graph_id": trace["graph_id"],
        "cell_id": trace["cell_id"],
        "behavior_id": behavior_id,
        "quantity": observation["quantity"],
        "unit": observation["unit"],
        "observed": observation["value"],
        "start": observation["start"],
        "end": observation["end"],
        "time_unit": observation["time_unit"],
    }

    def gap(reason, **details):
        return {**result, "status": "gap", "reason": reason, **details}

    if observation["quantity"] != "initiations_during_interval":
        return gap("quantity_mismatch")
    if observation["unit"] != "initiations":
        return gap("unit_mismatch", model_unit="initiations")

    for name in ("start", "end", "value"):
        value = observation[name]
        if type(value) not in (int, float) or not isfinite(value):
            raise ValueError(f"{observation['observation_id']}: {name} 需要是有限数值")
    if observation["value"] < 0:
        raise ValueError(f"{observation['observation_id']}: 实际起始量观测不能为负数")

    start = convert_time(observation["start"], observation["time_unit"], "s")
    end = convert_time(observation["end"], observation["time_unit"], "s")
    if end <= start:
        raise ValueError(f"{observation['observation_id']}: 窗口终点必须晚于起点")
    result.update(start_s=start, end_s=end)

    ticks = trace["ticks"]
    if not ticks:
        return gap("empty_trace")

    def boundary_index(target, field):
        return [i for i, tick in enumerate(ticks) if _same_time(tick[field], target)]

    starts = boundary_index(start, "start_s")
    ends = boundary_index(end, "end_s")
    if len(starts) > 1 or len(ends) > 1:
        return gap("ambiguous_boundary")
    if not starts or not ends:
        lo, hi = ticks[0]["start_s"], ticks[-1]["end_s"]
        outside = (start < lo and not _same_time(start, lo)) or (
            end > hi and not _same_time(end, hi)
        )
        return gap("outside_trace" if outside else "partial_tick",
                   trace_start_s=lo, trace_end_s=hi)

    selected = ticks[starts[0]:ends[0] + 1]
    cursor = start
    contributions = []
    for tick in selected:
        if not _same_time(tick["start_s"], cursor) or tick["end_s"] <= tick["start_s"]:
            return gap("discontinuous_trace", tick=tick["tick"])
        cursor = tick["end_s"]

        steps = tick.get("behavior", {}).get("steps", [])
        matches = [step for step in steps if step["behavior_id"] == behavior_id]
        if len(matches) != 1:
            reason = "behavior_missing" if not matches else "ambiguous_behavior"
            return gap(reason, tick=tick["tick"])

        step = matches[0]
        actual = step["actual_initiations"]
        if type(actual) not in (int, float) or not isfinite(actual) or actual < 0:
            raise ValueError(f"tick {tick['tick']}: actual_initiations 无效")
        contributions.append({
            "tick": tick["tick"],
            "start_s": tick["start_s"],
            "end_s": tick["end_s"],
            "actual_initiations": actual,
            "gene_formula_evidence_id": step.get("gene_formula_evidence_id"),
        })

    if not contributions or not _same_time(cursor, end):
        return gap("discontinuous_trace")

    predicted = fsum(item["actual_initiations"] for item in contributions)
    return {
        **result,
        "status": "matched",
        "contributions": contributions,
        "predicted": predicted,
        "residual": observation["value"] - predicted,
    }
