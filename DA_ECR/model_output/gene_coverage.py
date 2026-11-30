"""检查同一个 gene 需求中，各计算步骤由哪些已选公式负责。"""


def _ids(values, label):
    if not isinstance(values, list):
        raise ValueError(f"{label} 需要是列表")
    if any(not isinstance(x, str) or not x.strip() for x in values):
        raise ValueError(f"{label} 中存在无效编号")
    if len(values) != len(set(values)):
        raise ValueError(f"{label} 中存在重复编号")
    return values


def check_gene_coverage(gene_id, requirement_id, required_steps, selected):
    """检查一套选用方案；各个备选方案分别调用本函数。"""
    required = _ids(required_steps, "required_steps")
    owners = {step_id: [] for step_id in required}
    seen = set()
    issues = []

    for item in selected:
        binding_id = item["binding_id"]
        evidence_id = item["formula_evidence_id"]
        if not all(isinstance(s, str) and s.strip() for s in (binding_id, evidence_id)):
            raise ValueError("公式绑定和历史证据均需有效编号")
        if binding_id in seen:
            raise ValueError(f"同一方案中公式绑定重复：{binding_id}")
        seen.add(binding_id)

        ref = {"binding_id": binding_id, "formula_evidence_id": evidence_id}
        if (item["gene_id"], item["requirement_id"]) != (gene_id, requirement_id):
            issues.append({"reason": "wrong_gene_requirement", **ref})
            continue

        computes = _ids(item["computes"], f"{binding_id}.computes")
        if not computes:
            issues.append({"reason": "missing_step_declaration", **ref})
        for step_id in computes:
            if step_id not in owners:
                issues.append({"reason": "unknown_step", "step_id": step_id, **ref})
            else:
                owners[step_id].append(ref)

    for step_id, bindings in owners.items():
        bindings.sort(key=lambda b: b["binding_id"])
        if not bindings:
            issues.append({"reason": "uncovered_step", "step_id": step_id})
        elif len(bindings) > 1:
            issues.append({"reason": "overlapping_formulas", "step_id": step_id,
                           "bindings": list(bindings)})

    return {
        "gene_id": gene_id,
        "requirement_id": requirement_id,
        "status": "coverage_gap" if issues else "covered",
        "owners": owners,
        "issues": issues,
    }
