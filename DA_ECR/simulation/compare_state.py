"""将一个时点的状态存量观测，与同一次模拟的初态或轮末值核对。"""

from math import isclose, isfinite

from .forward import convert_time


def compare_state_observation(observation, trace, cell):
    """返回核对结果或具体缺口；时间以模拟起点为零。"""
    if (trace["graph_id"], trace["cell_id"]) != (cell["graph_id"], cell["cell_id"]):
        raise ValueError("轨迹与 cell 快照的 graph_id 或 cell_id 不一致")

    state_id = observation["state_id"]
    result = {
        "observation_id": observation["observation_id"],
        "graph_id": trace["graph_id"],
        "cell_id": trace["cell_id"],
        "state_id": state_id,
        "unit": observation["unit"],
        "observed": observation["value"],
        "time": observation["time"],
        "time_unit": observation["time_unit"],
    }

    def gap(reason, **details):
        return {**result, "status": "gap", "reason": reason, **details}

    if observation["quantity"] != "state_amount":
        return gap("quantity_mismatch")

    definition = cell["initial_states"].get(state_id)
    if definition is None:
        return gap("unknown_state")
    if definition.get("unit") != observation["unit"]:
        return gap("unit_mismatch", model_unit=definition.get("unit"))

    for key in ("time", "value"):
        value = observation[key]
        if type(value) not in (int, float) or not isfinite(value):
            raise ValueError(f"{observation['observation_id']}: {key} 需要是有限数值")

    time_s = convert_time(observation["time"], observation["time_unit"], "s")
    result["time_s"] = time_s
    points = [(0.0, "initial", None, trace["initial_state"])]
    points.extend(
        (tick["end_s"], "end_state", tick["tick"], tick["end_state"])
        for tick in trace["ticks"]
    )

    # 容差只用于吸收单位换算的浮点误差。
    matches = [p for p in points if isclose(p[0], time_s, rel_tol=0, abs_tol=1e-9)]
    if len(matches) > 1:
        return gap("ambiguous_time")
    if not matches:
        left = max((p[0] for p in points if p[0] < time_s), default=None)
        right = min((p[0] for p in points if p[0] > time_s), default=None)
        reason = "outside_trace" if left is None or right is None else "between_ticks"
        return gap(reason, left_s=left, right_s=right)

    matched_s, phase, tick_id, states = matches[0]
    if state_id not in states:
        return gap("state_missing_at_time", matched_s=matched_s)
    predicted = states[state_id]
    return {
        **result,
        "status": "matched",
        "matched_s": matched_s,
        "phase": phase,
        "tick": tick_id,
        "predicted": predicted,
        "residual": observation["value"] - predicted,
    }
