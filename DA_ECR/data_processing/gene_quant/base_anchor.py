"""从修饰对比中的实测参考条件生成当前 GeneBase 锚点。"""

from copy import deepcopy

from .mark_capacity import compare_mark_capacity


def measured_base_anchor(left, right, *, reference, target):
    """按目标修饰状态选择实测端点，并携带端点来源和参考定义。"""
    contrast = compare_mark_capacity(left, right, reference=reference)
    result = {
        "contrast_status": contrast["status"],
        "condition_ids": [left["id"], right["id"]],
        "contrast_sources": contrast["sources"],
    }
    if contrast["status"] != "local_GeneBase_contrast":
        return dict(result, status="gap", reason="requires_reference_controls",
                    contrast=contrast)

    # 参考定义必须在 A 侧两条观测和 B 侧任务中有相同的明确标识。
    shared = ("gene", "site", "comparison_context", "resource_condition",
              "window", "base_reference_id")
    different = [
        key for key in shared
        if not target.get(key) or any(row.get(key) != target[key] for row in (left, right))
    ]
    if different:
        return dict(result, status="gap", reason="target_context_mismatch",
                    fields=different)

    # 两端分别携带可与 B 侧比较的完整修饰状态。
    # 当前变化的修饰值必须与 mark_capacity 使用的数值吻合。
    mark = left["mark"]
    states = [row.get("mark_state") for row in (left, right)]
    if any(not isinstance(state, dict) or state.get(mark) != row["mark_value"]
           for state, row in zip(states, (left, right))):
        return dict(result, status="gap", reason="mark_state_value_mismatch")

    # 如有其他修饰，须在两端相同，且单位和值都已列入参考控制。
    other_marks = (set(states[0]) | set(states[1])) - {mark}
    for name in sorted(other_marks):
        control = reference["controls"].get(name)
        if (not control or name not in states[0] or name not in states[1]
                or states[0][name] != control["value"]
                or states[1][name] != control["value"]):
            return dict(result, status="gap", reason="other_mark_not_controlled",
                        field=name)

    if target.get("mark_units", {}).get(mark) != left["mark_unit"]:
        return dict(result, status="gap", reason="target_mark_unit_mismatch", field=mark)
    for name in sorted(other_marks):
        if target["mark_units"].get(name) != reference["controls"][name]["unit"]:
            return dict(result, status="gap", reason="target_mark_unit_mismatch", field=name)

    for row in (left, right):
        if row["mark_state"] != target.get("mark_state"):
            continue
        if not row.get("sources"):
            return dict(result, status="gap", reason="missing_endpoint_sources")
        anchor = {key: deepcopy(row[key]) for key in shared}
        anchor.update(
            quantity="GeneBase", value=row["output_value"], unit=row["output_unit"],
            mark_state=deepcopy(row["mark_state"]), mark_units=dict(target["mark_units"]),
            sources=list(row["sources"]), condition_id=row["id"],
            reference=deepcopy(reference), method="measured_reference_endpoint",
        )
        return dict(result, status="selected", anchor=anchor)

    return dict(result, status="gap", reason="no_measured_mark_state",
                measured_states=deepcopy(states))
