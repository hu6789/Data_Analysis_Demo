"""从已配对的历史观测估计直接 TF 的条件斜率，按 gene 登记候选。"""

from data_processing.gene_quant.direct_tf_effect import compare_direct_tf
from .update import read_evidence, save_evidence, link_evidence


def register_direct_tf_parameter(task, *, history_dir):
    gene = task["gene"]
    target = task["target_tf"]
    controls = task["other_tf_units"]
    marks = task["mark_units"]
    conditions = task["conditions"]
    if len(conditions) != 2 or conditions[0]["id"] == conditions[1]["id"]:
        raise ValueError("需要两个不同的条件")
    if not marks:
        raise ValueError("本入口需要明确当前修饰及单位")

    def measured(eid, condition_id, expected):
        record = read_evidence(eid, history_dir=history_dir)
        fields = record.get("fields", {})
        criteria = {
            "object_id": gene, "context_id": task["context_id"],
            "condition_id": condition_id, "window": task["window"],
            "resource_condition": task["resource_condition"], **expected,
        }
        if record.get("kind") != "observation":
            raise ValueError(f"{eid}: 需要原始观测")
        for key, value in criteria.items():
            if fields.get(key) != value:
                raise ValueError(f"{eid}: {key} 需要 {value!r}，实际为 {fields.get(key)!r}")
        return record.get("value")

    cases = []
    for item in conditions:
        cid = item["id"]
        ids = item["observations"]
        if set(ids["other_tf"]) != set(controls) or set(ids["marks"]) != set(marks):
            raise ValueError(f"{cid}: 其他 TF 或修饰观测名单与任务不一致")
        occupancy = measured(ids["target"], cid, {
            "quantity": "window_mean_site_occupancy", "state_id": task["target_state"],
            "site": task["site"], "tf_id": target, "unit": "occupancy_fraction",
        })
        rate = measured(ids["rate"], cid, {
            "quantity": "initiation_rate_per_copy", "unit": "initiations/(copy*min)",
        })
        other = {}
        for name, unit in controls.items():
            value = measured(ids["other_tf"][name], cid, {
                "quantity": "window_mean_site_occupancy", "state_id": name,
                "site": task["site"], "unit": unit,
            })
            other[name] = {"value": value, "unit": unit}
        mark_state = {}
        for name, unit in marks.items():
            value = measured(ids["marks"][name], cid, {
                "quantity": "window_mark_level", "state_id": name,
                "site": task["site"], "unit": unit,
            })
            from math import isfinite
            if type(value) not in (float, int) or not isfinite(value):
                raise ValueError(f"{cid}/{name}: 修饰值缺测或无效")
            mark_state[name] = value
        sources = sorted({ids["target"], ids["rate"], *ids["other_tf"].values(),
                          *ids["marks"].values()})
        cases.append({
            "id": cid, "gene": gene, "site": task["site"], "target_tf": target,
            "target_state": task["target_state"], "mean_occupancy": occupancy,
            "occupancy_unit": "occupancy_fraction", "other_tf": other,
            "mark_state": mark_state, "mark_units": marks,
            "comparison_context": task["context_id"], "window": task["window"],
            "resource_condition": task["resource_condition"],
            "base_reference_id": task["base_reference_id"],
            "output_quantity": "initiation_rate_per_copy",
            "output_unit": "initiations/(copy*min)", "output_value": rate,
            "sources": sources,
        })

    contrast = compare_direct_tf(*cases, target_tf=target, other_units=controls)
    if contrast["status"] != "conditional_rate_contrast":
        return {"status": contrast["status"], "contrast": contrast}

    record = {
        "kind": "candidate_parameter",
        "fields": {"object_id": gene, "context_id": task["context_id"],
                   "quantity": "conditional_rate_slope_per_site_occupancy",
                   "tf_id": target, "site": task["site"], "state_id": task["target_state"]},
        "value": contrast["rate_slope"], "unit": contrast["rate_slope_unit"],
        "design": task, "contrast": contrast,
        "sources": sorted(set(cases[0]["sources"] + cases[1]["sources"])),
    }
    eid, created = save_evidence(record, history_dir=history_dir)
    link_evidence(eid, object_kind="gene", object_id=gene, history_dir=history_dir)
    return {"status": "registered", "evidence_id": eid, "created": created}
