"""在明确的参考条件下，比较修饰水平与每拷贝转录起始率。"""

from math import isfinite


def _number(value):
    return type(value) in (int, float) and isfinite(value)


def compare_mark_capacity(left, right, *, reference):
    """两条条件汇总须采用同一窗口定义；保留每个受控输入的状态与单位。"""
    controls = reference["controls"]
    if not isinstance(controls, dict):
        raise ValueError("reference.controls 需要给出本次控制的输入")
    for name, spec in controls.items():
        if not spec.get("unit") or not _number(spec.get("value")):
            raise ValueError(f"{name}: 请给出参考值和单位")
    if not _number(reference.get("mark_value")) or not reference.get("resource_condition"):
        raise ValueError("请指定参考修饰值和参考转录资源条件")

    result = {
        "conditions": [left["id"], right["id"]],
        "sources": [list(left["sources"]), list(right["sources"])],
        "mark_values": [left.get("mark_value"), right.get("mark_value")],
        "output_values": [left.get("output_value"), right.get("output_value")],
        "output_quantities": [left.get("output_quantity"), right.get("output_quantity")],
        "output_units": [left.get("output_unit"), right.get("output_unit")],
        "reference": reference,
        "control_values": {},
        "issues": [],
    }
    issues = result["issues"]
    for key in ("gene", "site", "mark", "mark_unit", "comparison_context", "window"):
        if not left.get(key) or left.get(key) != right.get(key):
            issues.append({"field": key, "reason": "missing_or_different"})
    if left.get("mark_unit") != reference.get("mark_unit"):
        issues.append({"field": "mark_unit", "reason": "reference_unit_mismatch"})

    # 上游负责把实测起始量按拷贝数和窗口时长标定，并保留依据。
    for side in (left, right):
        if (side.get("output_quantity") != "initiation_rate_per_copy"
                or side.get("output_unit") != "initiations/(copy*min)"):
            issues.append({"condition": side["id"], "reason": "requires_per_copy_initiation_rate"})
        for key in ("mark_value", "output_value"):
            value = side.get(key)
            if not _number(value):
                issues.append({"condition": side["id"], "field": key, "reason": "invalid_value"})
            elif key == "output_value" and value < 0:
                issues.append({"condition": side["id"], "field": key, "reason": "negative_rate"})

    resources = [side.get("resource_condition") for side in (left, right)]
    result["resource_conditions"] = resources
    if not all(resources) or resources[0] != resources[1]:
        issues.append({"field": "resource_condition", "reason": "missing_or_different"})

    off_reference = []
    declared = set(controls)
    measured = set(left["controls"]) | set(right["controls"])
    for extra in sorted(measured - declared):
        issues.append({"field": extra, "reason": "input_missing_from_reference_design"})

    for name, spec in controls.items():
        pair = [side["controls"].get(name) for side in (left, right)]
        result["control_values"][name] = pair
        if any(not isinstance(p, dict) or not _number(p.get("value")) for p in pair):
            issues.append({"field": name, "reason": "missing_control_value"})
        elif any(p.get("unit") != spec["unit"] for p in pair):
            issues.append({"field": name, "reason": "control_unit_mismatch"})
        elif pair[0]["value"] != pair[1]["value"]:
            issues.append({"field": name, "reason": "control_also_changed"})
        elif pair[0]["value"] != spec["value"]:
            off_reference.append(name)

    if issues:
        return dict(result, status="evidence_gap")

    m0, m1 = result["mark_values"]
    y0, y1 = result["output_values"]
    if m1 == m0:
        return dict(result, status="no_mark_contrast")

    slope = (y1 - y0) / (m1 - m0)
    if resources[0] != reference["resource_condition"]:
        off_reference.append("resource_condition")
    result.update(
        local_slope=slope,
        slope_unit=f"({left['output_unit']})/({left['mark_unit']})",
        mark_interval=[min(m0, m1), max(m0, m1)],
        off_reference=off_reference,
    )
    if off_reference:
        return dict(result, status="conditional_rate_contrast")

    result["status"] = "local_GeneBase_contrast"
    for side in (left, right):
        if side["mark_value"] == reference["mark_value"]:
            result["G0_anchor"] = {
                "value": side["output_value"], "unit": side["output_unit"],
                "condition": side["id"], "sources": list(side["sources"]),
            }
    return result
