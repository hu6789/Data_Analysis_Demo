"""把 graph 的动态需求与当前 Gene 执行器实际读取的公式段对齐。"""

from .gene_coverage import check_gene_coverage


def review_gene_plan(gene_id, requirement, selected, *, cell=None):
    edge_ids = requirement["input_edges"]
    requirement_id = requirement["id"]
    declared_b = requirement.get("tf_effect_edges")
    if declared_b is not None:
        if (not isinstance(declared_b, list)
                or any(not isinstance(e, str) or e not in edge_ids for e in declared_b)
                or len(declared_b) != len(set(declared_b))):
            raise ValueError(f"{gene_id}/{requirement_id}: tf_effect_edges 需要列出无重复的本需求输入边")

    bindings = selected["bindings"] if selected is not None else []
    bound_b = [item["edge_id"] for item in bindings if item["role"] == "tf_effect"]
    b_edges = declared_b if declared_b is not None else bound_b
    problems = []
    state_units = {}
    if len(b_edges) > 1:
        rule = requirement.get("combination_rule")
        if rule != "additive_rate_changes":
            problems.append({
                "reason": "unsupported_multi_B_rule" if rule else "missing_multi_B_combination_rule",
                "edge_ids": list(b_edges),
                "combination_rule": rule,
            })
        elif selected is not None:
            effect = selected["plan"].get("additive_tf_effect", {})
            if effect.get("combination_rule") != rule:
                problems.append({"reason": "selected_formula_rule_mismatch",
                                 "required_rule": rule,
                                 "formula_rule": effect.get("combination_rule")})

    coverage = None
    if selected is not None:
        plan = selected["plan"]
        if declared_b is not None and set(bound_b) != set(declared_b):
            problems.append({"reason": "B_role_mismatch", "declared": declared_b,
                             "bound": bound_b})

        # graph 给出必须覆盖的输入；每个动态 GeneValue 需要一个基础值。
        # 公式提供了哪个具体基础值分支，由执行器支持的段名决定。
        required = ["base"] + ["edge/" + e for e in edge_ids]
        evidence = selected["evidence_id"]
        pieces = []

        def add_piece(name, steps):
            pieces.append({
                "binding_id": name, "formula_evidence_id": evidence,
                "gene_id": gene_id, "requirement_id": requirement_id,
                "computes": steps,
            })

        for name in ("fixed_base", "base_mapping"):
            if name in plan:
                add_piece(name, ["base"])

        for role, state_field in (("mark_write", "occupancy_state_id"),
                                  ("tf_effect", "tf_state_id")):
            matches = [b for b in bindings if b["role"] == role]
            if role not in plan:
                continue
            section = plan[role]
            if (not isinstance(section, dict) or len(matches) != 1
                    or not section.get(state_field)
                    or section[state_field] != matches[0].get("state_id")):
                problems.append({"reason": "formula_section_binding_mismatch",
                                 "section": role,
                                 "edge_ids": [b["edge_id"] for b in matches]})
                continue
            add_piece(role, ["edge/" + matches[0]["edge_id"]])

        if "additive_tf_effect" in plan:
            states = (cell or {}).get("initial_states", {})
            for term in plan["additive_tf_effect"]["terms"]:
                edge = term["edge_id"]
                state_id = term["state_id"]
                add_piece("additive_tf_effect/" + edge, ["edge/" + edge])
                actual = states.get(state_id)
                if actual is None:
                    problems.append({"reason": "missing_tf_initial_state",
                                     "edge_id": edge, "state_id": state_id})
                    continue
                unit = actual.get("unit")
                if not unit or unit != term["input_unit"]:
                    problems.append({"reason": "tf_state_unit_mismatch",
                                     "edge_id": edge, "state_id": state_id,
                                     "cell_unit": unit, "formula_unit": term["input_unit"]})
                    continue
                state_units[state_id] = unit

        coverage = check_gene_coverage(gene_id, requirement_id, required, pieces)
        problems.extend(coverage["issues"])

    return {"coverage": coverage, "issues": problems, "state_units": state_units}
