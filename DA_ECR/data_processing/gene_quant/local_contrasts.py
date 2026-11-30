"""比较两个条件的修饰净变化率，保留所有指定的 TF 输入。"""

from math import isfinite


def _number(value, label):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError(f"{label} 需要是有限数值")
    return value


def _rate(condition):
    elapsed = _number(condition["duration_min"], "duration_min")
    if elapsed <= 0:
        raise ValueError("duration_min 必须大于零")
    start = _number(condition["mark_start"], "mark_start")
    end = _number(condition["mark_end"], "mark_end")
    return (end - start) / elapsed


def compare_mark_rates(left, right, *, tf_units):
    """计算预先指定的条件对比。TF 输入为窗口平均值，时间统一为 min。"""
    if not tf_units or any(not unit for unit in tf_units.values()):
        raise ValueError("请明确各 TF 的输入和单位")

    result = {
        "conditions": [left["id"], right["id"]],
        "sources": [list(left["sources"]), list(right["sources"])],
        "quantity": "mark_net_change_rate",
        "inputs": {},
    }
    # comparison_context 应由选材者明确指定，包含刺激、其他背景及配对依据。
    # 两个条件允许在所列 TF 输入上不同。
    required = ("comparison_context", "site", "mark", "mark_unit")
    conflicts = [
        key for key in required
        if not left.get(key) or left[key] != right.get(key)
    ]
    if conflicts:
        return dict(result, status="context_gap", fields=conflicts)

    rates = [_rate(left), _rate(right)]
    rate_unit = left["mark_unit"] + "/min"
    result.update(rates=rates, rate_unit=rate_unit, delta_rate=rates[1] - rates[0])
    if left["mark_start"] != right["mark_start"]:
        return dict(result, status="initial_mark_differs")
    if left["duration_min"] != right["duration_min"]:
        return dict(result, status="window_duration_differs")

    missing = []
    changed = []
    for name, unit in tf_units.items():
        values = [condition["mean_tf"].get(name) for condition in (left, right)]
        result["inputs"][name] = {"values": values, "unit": unit}
        if any(value is None for value in values):
            missing.append(name)
            continue
        a, b = [_number(value, name) for value in values]
        delta = b - a
        result["inputs"][name]["delta"] = delta
        if delta != 0:
            changed.append(name)

    result["changed_inputs"] = changed
    if missing:
        return dict(result, status="missing_tf_input", missing=missing)
    if not changed:
        return dict(result, status="no_input_contrast")
    if len(changed) > 1:
        return dict(result, status="joint_contrast")

    name, = changed
    delta = result["inputs"][name]["delta"]
    return dict(
        result, status="single_input_contrast", input_id=name,
        local_slope=result["delta_rate"] / delta,
        slope_unit=f"({rate_unit})/({tf_units[name]})",
    )
