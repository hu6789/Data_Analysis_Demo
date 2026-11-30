"""整理 node-gene 候选提名所用的证据，保留每份材料的用途和背景。"""


def collect_edge_evidence(records, *, gene_id, context_id, mark_state_id):
    """records 为 (历史编号, 记录) 的可迭代对象；不需要预先指定候选 TF。"""
    from math import isfinite

    if not all(isinstance(x, str) and x.strip() for x in (gene_id, context_id, mark_state_id)):
        raise ValueError("需要明确目标 gene、实验背景和目标修饰状态")

    candidates = {}
    issues = []
    seen = set()

    for evidence_id, record in records:
        if evidence_id in seen:
            continue
        seen.add(evidence_id)
        fields = record["fields"]
        kind = record["kind"]

        if kind == "relation" and fields.get("target_object") == gene_id:
            if fields.get("edge_class") != "node-gene":
                continue
            relation = fields.get("relation")
            if relation == "binds":
                role = "site_binding"
                required = ("source_object", "target_site")
            elif relation == "shares_pathway":
                role = "pathway_reference"
                required = ("source_object", "pathway")
            else:
                continue
            source = fields.get("source_object")

        elif (kind == "observation" and fields.get("object_id") == gene_id
              and fields.get("quantity") == "site_mark_perturbation_contrast"
              and fields.get("mark_state_id") == mark_state_id):
            role = "mark_contrast"
            required = (
                "perturbed_node", "perturbation", "comparator", "contrast_definition",
                "target_site", "unit",
            )
            source = fields.get("perturbed_node")
        else:
            continue

        missing = [
            key for key in required
            if not isinstance(fields.get(key), str) or not fields[key].strip()
        ]
        if missing:
            issues.append({"evidence_id": evidence_id, "reason": "missing_fields",
                           "missing_fields": missing})
            continue

        if role == "mark_contrast":
            if fields["contrast_definition"] != "perturbed_minus_control":
                issues.append({"evidence_id": evidence_id, "reason": "unsupported_contrast"})
                continue
            value = record.get("value")
            if type(value) not in (int, float) or not isfinite(value):
                issues.append({"evidence_id": evidence_id, "reason": "missing_or_invalid_value"})
                continue

        background = fields.get("context_id")
        if not background:
            scope = "unspecified_context"
        elif background == context_id:
            scope = "same_context"
        else:
            scope = "other_context"

        item = {
            "evidence_id": evidence_id,
            "role": role,
            "context_id": background,
            "context_scope": scope,
            "source_file": record.get("source_file"),
            "source_line": record.get("source_line"),
        }
        for key in (
            "target_site", "source_state", "pathway", "perturbation", "comparator",
            "contrast_definition", "mark_state_id", "unit", "scale_id", "time", "time_unit",
        ):
            if key in fields:
                item[key] = fields[key]
        if role == "mark_contrast":
            item["value"] = value

        candidates.setdefault(source, []).append(item)

    return {
        "gene_id": gene_id,
        "context_id": context_id,
        "mark_state_id": mark_state_id,
        "by_source_node": candidates,
        "issues": issues,
    }
