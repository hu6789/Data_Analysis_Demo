"""在指定修饰与其他 TF 背景下，估计目标位点占位的局部即时效应。"""

from math import isfinite


RATE_UNIT = "initiations/(copy*min)"


def _finite(value):
    return type(value) in (int, float) and isfinite(value)


def compare_direct_tf(left, right, *, target_tf, other_units, base_anchor=None):
    """方向按 right - left。输入占位与起始率须事先对齐到同一窗口。"""
    if not target_tf or target_tf in other_units:
        raise ValueError("目标 TF 与需要固定的其他 TF 请分别声明")
    if any(not name or not unit for name, unit in other_units.items()):
        raise ValueError("其他 TF 需要名称和单位")

    out = {
        "target_tf": target_tf,
        "conditions": [left, right],
        "issues": [],
    }
    issues = out["issues"]
    shared = ("gene", "site", "target_state", "mark_state", "comparison_context",
              "window", "resource_condition", "base_reference_id")
    for key in shared:
        if not left.get(key) or left.get(key) != right.get(key):
            issues.append({"field": key, "reason": "missing_or_different"})

    for row in (left, right):
        name = row["id"]
        if row.get("target_tf") != target_tf:
            issues.append({"condition": name, "reason": "target_tf_mismatch"})
        occupancy = row.get("mean_occupancy")
        if (row.get("occupancy_unit") != "occupancy_fraction"
                or not _finite(occupancy) or not 0 <= occupancy <= 1):
            issues.append({"condition": name, "reason": "requires_site_occupancy_fraction"})
        rate = row.get("output_value")
        if (row.get("output_quantity") != "initiation_rate_per_copy"
                or row.get("output_unit") != RATE_UNIT
                or not _finite(rate) or rate < 0):
            issues.append({"condition": name, "reason": "requires_per_copy_initiation_rate"})
        if not row.get("sources"):
            issues.append({"condition": name, "reason": "missing_sources"})

    # 显式修饰标尺必须覆盖所声明的状态，并在两个 B 条件间一致。
    if "mark_units" in left or "mark_units" in right:
        for side in (left, right):
            units = side.get("mark_units")
            marks = side.get("mark_state")
            if (not isinstance(units, dict) or not isinstance(marks, dict)
                    or set(units) != set(marks)
                    or any(not isinstance(u, str) or not u.strip()
                           for u in units.values())):
                issues.append({"condition": side["id"], "reason": "incomplete_mark_units"})
        if left.get("mark_units") != right.get("mark_units"):
            issues.append({"field": "mark_units", "reason": "mark_units_differ"})

    controls = [row.get("other_tf", {}) for row in (left, right)]
    for extra in sorted((set(controls[0]) | set(controls[1])) - set(other_units)):
        issues.append({"field": extra, "reason": "undeclared_other_tf"})
    for name, unit in other_units.items():
        pair = [c.get(name) for c in controls]
        if any(not isinstance(p, dict) or not _finite(p.get("value")) for p in pair):
            issues.append({"field": name, "reason": "other_tf_unmeasured"})
        elif any(p.get("unit") != unit for p in pair):
            issues.append({"field": name, "reason": "other_tf_unit_mismatch"})
        elif pair[0]["value"] != pair[1]["value"]:
            issues.append({"field": name, "reason": "other_tf_also_changed"})

    if issues:
        return dict(out, status="evidence_gap")

    delta_o = right["mean_occupancy"] - left["mean_occupancy"]
    if delta_o == 0:
        return dict(out, status="no_occupancy_contrast")

    slope = (right["output_value"] - left["output_value"]) / delta_o
    out.update(
        status="conditional_rate_contrast",
        occupancy_interval=sorted([left["mean_occupancy"], right["mean_occupancy"]]),
        rate_slope=slope,
        rate_slope_unit=RATE_UNIT + "/occupancy_fraction",
        rate_change_per_10pp=0.1 * slope,
    )
    if base_anchor is None:
        return dict(out, fold_status="missing_GeneBase_anchor")

    # 锚点可来自不同的即时 TF 参考条件，但必须属于同一 GeneBase 定义。
    anchor_keys = ("gene", "site", "mark_state", "comparison_context",
                   "resource_condition", "base_reference_id")
    conflicts = [key for key in anchor_keys if base_anchor.get(key) != left[key]]
    # 新版实测锚点带窗口和修饰单位，使用时与本次 B 对比重新核对。
    measured = base_anchor.get("method") == "measured_reference_endpoint"
    if measured or "window" in base_anchor:
        if not base_anchor.get("window") or base_anchor["window"] != left["window"]:
            conflicts.append("window")
    if measured or "mark_units" in base_anchor or "mark_units" in left:
        units = left.get("mark_units")
        if not units or base_anchor.get("mark_units") != units:
            conflicts.append("mark_units")
    base = base_anchor.get("value")
    if (base_anchor.get("quantity") != "GeneBase" or base_anchor.get("unit") != RATE_UNIT
            or not _finite(base) or base <= 0 or not base_anchor.get("sources")
            or conflicts):
        return dict(out, fold_status="inapplicable_GeneBase_anchor",
                    anchor_conflicts=conflicts, base_anchor=base_anchor)

    return dict(out, fold_status="scaled_by_GeneBase", base_anchor=base_anchor,
                fold_slope=slope / base, fold_slope_unit="1/occupancy_fraction",
                fold_change_per_10pp=0.1 * slope / base)
