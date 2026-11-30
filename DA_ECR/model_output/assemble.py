"""根据 graph 的 gene 需求和 cell 的背景，组装 gene 部分。"""

from .select_gene import select_gene_candidates


def _index_by_id(items, label):
    """按 ID 建索引，并指出重名定义。"""
    index = {}
    for item in items:
        item_id = item["id"]
        if not isinstance(item_id, str) or not item_id.strip():
            raise ValueError(f"{label} 的 id 不能为空")
        if item_id in index:
            raise ValueError(f"{label} 的 id 重复：{item_id}")
        index[item_id] = item
    return index


def assemble_gene_section(graph, cell, *, history_dir, challenge_input=None):
    """为各项 gene 需求选取历史候选，并保留选用依据或缺口。"""
    from .select_dynamic_gene import select_dynamic_gene_candidates

    graph_id = graph["graph_id"]
    if cell["graph_id"] != graph_id:
        raise ValueError(f"cell 指定 {cell['graph_id']!r}，传入的是 {graph_id!r}")

    nodes = _index_by_id(graph["nodes"], "node")
    edges = _index_by_id(graph["edges"], "edge")
    genes = _index_by_id(graph["genes"], "gene")
    entries = []

    for gene_id, gene in genes.items():
        requirements = _index_by_id(gene["requirements"], f"{gene_id} 的需求")
        for requirement_id, req in requirements.items():
            edge_ids = req["input_edges"]
            if not isinstance(edge_ids, list) or len(edge_ids) != len(set(edge_ids)):
                raise ValueError(f"{gene_id}/{requirement_id}: input_edges 需要无重复的列表")

            tfs = []
            for edge_id in edge_ids:
                if edge_id not in edges:
                    raise ValueError(f"{gene_id}/{requirement_id}: 找不到 edge {edge_id}")
                edge = edges[edge_id]
                if edge["kind"] != "node-gene" or edge["target"] != gene_id:
                    raise ValueError(f"{edge_id}: 需要一条指向 {gene_id} 的 node-gene 边")
                if edge["source"] not in nodes:
                    raise ValueError(f"{edge_id}: 找不到源 node {edge['source']}")
                tfs.append(edge["source"])

            # 目前接通的是已实现的“双 TF 固定扰动读数”选择器。
            entry = {
                "gene_id": gene_id,
                "requirement_id": requirement_id,
                "purpose": req["purpose"],
                "input_edges": list(edge_ids),
                "input_nodes": tfs,
            }
            if req["purpose"] == "dynamic_transcription":
                candidate_edge = None
                if (challenge_input is not None
                        and challenge_input["requirement_id"] == requirement_id
                        and challenge_input["edge"]["target"] == gene_id
                        and challenge_input["edge"]["id"] in edge_ids):
                    candidate_edge = challenge_input["edge"]
                match = select_dynamic_gene_candidates(
                    entry, context_id=cell["context_id"], history_dir=history_dir,
                    candidate_edge=candidate_edge,
                )
                entry["criteria"] = {"context_id": cell["context_id"]}
                entry["related_readout_ids"] = match["related_readout_ids"]
                entry["reason"] = match["reason"]
                if match["status"] == "matched":
                    entry.update(status="selected", selected=match["candidates"][0])
                else:
                    entry.update(status=match["status"], candidates=match["candidates"])
            elif req["purpose"] != "perturbation_readout":
                entry.update(status="unsupported_purpose",
                             reason="此用途尚未接入 gene 组装器")
            elif len(set(tfs)) != 2 or len(tfs) != 2:
                entry.update(status="input_mismatch",
                             reason="双 TF 固定扰动读数需要两个不同的输入 TF")
            else:
                match = select_gene_candidates(
                    gene_id, tfs, purpose=req["purpose"],
                    context_id=cell["context_id"],
                    comparison_id=req["comparison_id"],
                    quantity=req["quantity"], scale_id=req["scale_id"],
                    unit=req["unit"], history_dir=history_dir,
                )
                entry["criteria"] = {
                    "context_id": cell["context_id"],
                    "comparison_id": req["comparison_id"],
                    "quantity": req["quantity"],
                    "scale_id": req["scale_id"],
                    "unit": req["unit"],
                }
                candidates = match["candidates"]
                if len(candidates) == 1:
                    entry.update(status="selected", selected=candidates[0])
                elif candidates:
                    entry.update(status="multiple_candidates", candidates=candidates)
                else:
                    entry.update(status="no_match", reason=match["reason"])
            entries.append(entry)

    return {"graph_id": graph_id, "cell_id": cell["cell_id"], "gene_section": entries}


def _build_behavior_plan(graph, cell, gene_plan):
    """将转录行为绑定到本次选中的 Gene 输出和 cell 状态。"""
    from copy import deepcopy
    from math import isfinite

    behaviors = _index_by_id(graph.get("behaviors", []), "behavior")
    edges = _index_by_id(graph.get("edges", []), "edge")
    genes = _index_by_id(graph.get("genes", []), "gene")
    ready_genes = {item["gene_id"] for item in gene_plan["plans"]}
    states = cell.get("initial_states", {})
    settings = cell.get("behavior_settings", {})
    plans = []
    gaps = []

    for behavior_id, declaration in behaviors.items():
        def gap(reason):
            gaps.append({"behavior_id": behavior_id, "reason": reason})

        if declaration.get("kind") != "transcription_initiation":
            gap(f"尚未接入行为种类 {declaration.get('kind')!r}")
            continue

        edge_id = declaration.get("input_edge")
        edge = edges.get(edge_id)
        if edge is None:
            gap(f"找不到输入边 {edge_id!r}")
            continue
        if edge["kind"] != "gene-behavior" or edge["target"] != behavior_id:
            gap(f"{edge_id}: 需要一条指向 {behavior_id} 的 gene-behavior 边")
            continue
        gene_id = edge["source"]
        if gene_id not in genes or gene_id not in ready_genes:
            gap(f"{edge_id}: 源 gene {gene_id} 缺少可执行的动态 Gene 计划")
            continue

        config = settings.get(behavior_id, {})
        copies = config.get("gene_copies")
        if type(copies) is not int or copies < 0:
            gap("cell 需要提供非负整数 gene_copies")
            continue

        tuning = config.get("tuning")
        if tuning is not None:
            if not isinstance(tuning, dict):
                gap("tuning 需要提供 factor 和 source")
                continue
            factor = tuning.get("factor")
            if (type(factor) not in (int, float) or not isfinite(factor)
                    or factor < 0 or not isinstance(tuning.get("source"), str)
                    or not tuning["source"].strip()):
                gap("tuning 需要有限非负 factor 和非空 source")
                continue

        effects = declaration.get("effects")
        if not isinstance(effects, list) or not effects:
            gap("缺少每实际起始一次对应的 Node 变化 effects")
            continue

        seen = set()
        issue_count = len(gaps)
        for effect in effects:
            if not isinstance(effect, dict):
                gap("effects 中每项都需要是对象")
                continue
            state_id = effect.get("state_id")
            if not isinstance(state_id, str) or not state_id.strip():
                gap("effect 缺少 state_id")
                continue
            if state_id in seen:
                gap(f"{state_id}: 同一行为重复声明了状态变化")
            seen.add(state_id)
            initial = states.get(state_id)
            if not isinstance(initial, dict) or "value" not in initial:
                gap(f"{state_id}: cell 缺少状态初值")
            elif not effect.get("unit") or initial.get("unit") != effect["unit"]:
                gap(f"{state_id}: cell 状态单位与行为变化单位不一致")
            coefficient = effect.get("coefficient")
            if (type(coefficient) not in (int, float) or not isfinite(coefficient)
                    or coefficient == 0):
                gap(f"{state_id}: coefficient 需要是有限非零数")

        if len(gaps) == issue_count:
            entry = {
                "id": behavior_id, "kind": declaration["kind"],
                "input_edge": edge_id, "gene_id": gene_id,
                "gene_copies": copies, "effects": deepcopy(effects),
            }
            if tuning is not None:
                entry["tuning"] = deepcopy(tuning)
            plans.append(entry)

    return {"plans": plans, "gaps": gaps}


def assemble_model(graph, cell, *, history_dir, challenge_input=None):
    """组装 graph 声明的 gene 需求与反应，保留成功项和逐项缺口。"""
    from .assemble_reaction import assemble_reaction
    from .execution_plan import build_node_plan
    from .gene_plan_coverage import review_gene_plan
    from .passive import build_passive_plan

    # 已有的 gene 组装器也负责核对 cell 指定的 graph_id。
    model = assemble_gene_section(
        graph, cell, history_dir=history_dir, challenge_input=challenge_input,
    )
    reactions = _index_by_id(graph.get("reactions", []), "reaction")

    reaction_section = []
    issues = []

    gene_plan = {"plans": [], "gaps": []}
    dynamic_requirements = {}
    graph_requirements = {
        (gene["id"], req["id"]): req
        for gene in graph["genes"] for req in gene["requirements"]
    }
    for entry in model["gene_section"]:
        if entry["purpose"] == "dynamic_transcription":
            gene_id = entry["gene_id"]
            requirement_id = entry["requirement_id"]
            if gene_id in dynamic_requirements:
                previous = dynamic_requirements[gene_id]
                raise ValueError(
                    f"{gene_id}: {previous} 和 {requirement_id} 都要求输出本轮 GeneValue，"
                    "请在一项动态需求里声明该 gene 的组合公式"
                )
            dynamic_requirements[gene_id] = requirement_id
            selected = entry["selected"] if entry["status"] == "selected" else None
            review = review_gene_plan(
                gene_id, graph_requirements[(gene_id, requirement_id)], selected, cell=cell
            )
            if review["issues"]:
                gap = {
                    "gene_id": gene_id,
                    "requirement_id": requirement_id,
                    "status": "plan_gap",
                    "reason": "；".join(item["reason"] for item in review["issues"]),
                    "coverage_issues": review["issues"],
                    "selection_status": entry["status"],
                    "related_readout_ids": entry.get("related_readout_ids", []),
                    "candidate_ids": ([selected["evidence_id"]] if selected is not None else
                                      [c["evidence_id"] for c in entry.get("candidates", [])]),
                }
                if review["coverage"] is not None:
                    gap["coverage"] = review["coverage"]
                gene_plan["gaps"].append(gap)
                issues.append({"section": "gene", **gap})
                continue
            if selected is not None:
                gene_plan["plans"].append({
                    **selected["plan"],
                    "coverage": review["coverage"],
                    "requirement_id": requirement_id,
                    "formula_evidence_id": selected["evidence_id"],
                    "bindings": selected["bindings"],
                })
                if "additive_tf_effect" in selected["plan"]:
                    gene_plan["plans"][-1]["state_units"] = review["state_units"]
                if "rebind" in selected:
                    gene_plan["plans"][-1]["rebind"] = dict(selected["rebind"])
            else:
                gene_plan["gaps"].append({
                    "gene_id": gene_id,
                    "requirement_id": requirement_id,
                    "status": entry["status"],
                    "reason": entry["reason"],
                    "related_readout_ids": entry["related_readout_ids"],
                    "candidate_ids": [c["evidence_id"] for c in entry["candidates"]],
                })

        if entry["status"] != "selected":
            issues.append({
                "section": "gene",
                "gene_id": entry["gene_id"],
                "requirement_id": entry["requirement_id"],
                "status": entry["status"],
                "reason": entry.get("reason", "存在多份匹配候选，尚待选取"),
            })

    for reaction in reactions.values():
        entry = assemble_reaction(reaction, cell, history_dir=history_dir)
        reaction_section.append(entry)
        if entry["gaps"]:
            issues.append({
                "section": "reaction",
                "reaction_id": entry["reaction_id"],
                "status": entry["status"],
                "gaps": entry["gaps"],
            })

    model["context_id"] = cell["context_id"]
    model["reaction_section"] = reaction_section
    passive_plan = build_passive_plan(
        graph.get("passive", []),
        cell.get("selected_half_lives", {}),
    )
    behavior_plan = _build_behavior_plan(graph, cell, gene_plan)
    for gap in behavior_plan["gaps"]:
        issues.append({"section": "behavior", **gap})

    model["execution_plan"] = {
        "node": build_node_plan(graph, model),
        "passive": passive_plan,
        "gene": gene_plan,
        "behavior": behavior_plan,
    }
    for gap in passive_plan["gaps"]:
        issues.append({"section": "passive", **gap})

    model["assembly_issues"] = issues
    if issues:
        model["assembly_status"] = "has_gaps"
    elif model["gene_section"] or reaction_section or passive_plan["processes"]:
        model["assembly_status"] = "assembled"
    else:
        model["assembly_status"] = "empty"
    return model
