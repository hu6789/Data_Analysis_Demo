"""组装 edge challenge 的两侧模型，核对目标需求与新增边的实际绑定。"""

from model_output.assemble import assemble_model

from .candidate_graph import build_candidate_graph


def _target_plan(model, gene_id, requirement_id):
    section = model["execution_plan"]["gene"]
    matches = [
        plan for plan in section["plans"]
        if (plan["gene_id"], plan["requirement_id"]) == (gene_id, requirement_id)
    ]
    if len(matches) > 1:
        raise ValueError(f"{gene_id}/{requirement_id}: 同一需求出现多份执行计划")
    return matches[0] if matches else None


def _target_gaps(model, gene_id, requirement_id):
    return [
        gap for gap in model["execution_plan"]["gene"]["gaps"]
        if (gap["gene_id"], gap["requirement_id"]) == (gene_id, requirement_id)
    ]


def prepare_gene_pair(graph, cell, proposal, *, history_dir):
    """用同一 cell 和历史组装两边，并检查新增 node-gene 边的绑定。"""
    return _prepare_gene_pair(graph, cell, proposal, history_dir=history_dir)


def _prepare_gene_pair(graph, cell, proposal, *, history_dir, frozen_model=None):
    built = build_candidate_graph(graph, proposal)
    report = {
        "proposal_id": built["proposal_id"],
        "graph_id": built["graph_id"],
        "changes": built["changes"],
        "status": built["status"],
    }
    if built["status"] != "ready":
        report["matching_edge_ids"] = built["matching_edge_ids"]
        report["unresolved_edge_ids"] = built["unresolved_edge_ids"]
        return report

    candidate_graph = built["candidate_graph"]
    baseline = frozen_model
    if baseline is None:
        baseline = assemble_model(graph, cell, history_dir=history_dir)
    candidate = assemble_model(
        candidate_graph, cell, history_dir=history_dir,
        challenge_input={"edge": proposal["edge"], "requirement_id": proposal["requirement_id"]},
    )
    edge = proposal["edge"]
    gene_id = edge["target"]
    requirement_id = proposal["requirement_id"]

    report.update(
        candidate_graph=candidate_graph,
        baseline_model=baseline,
        candidate_model=candidate,
        gene_id=gene_id,
        requirement_id=requirement_id,
        edge_id=edge["id"],
    )
    plans = {}
    gaps = {}
    for side, model in (("baseline", baseline), ("candidate", candidate)):
        plan = _target_plan(model, gene_id, requirement_id)
        if plan is None:
            gaps[side] = _target_gaps(model, gene_id, requirement_id)
        else:
            plans[side] = plan

    report["formula_evidence_ids"] = {
        side: plan["formula_evidence_id"] for side, plan in plans.items()
    }
    if gaps:
        report.update(status="assembly_gap", target_gaps=gaps)
        return report

    chosen = plans["candidate"]
    bindings = [b for b in chosen["bindings"] if b["edge_id"] == edge["id"]]
    if len(bindings) != 1:
        report.update(status="binding_mismatch", mismatches=[{
            "field": "binding_count", "expected": 1, "actual": len(bindings),
        }])
        return report

    binding = bindings[0]
    role = built["binding_role"]
    checks = [
        ("node_id", edge["source"], binding.get("node_id")),
        ("role", role, binding.get("role")),
        ("state_id", edge["source_state"], binding.get("state_id")),
    ]
    step = chosen.get(role, {})
    if role == "mark_write":
        checks.extend([
            ("occupancy_state_id", edge["source_state"], step.get("occupancy_state_id")),
            ("mark_state_id", edge["mark_state_id"], step.get("mark_state_id")),
        ])
    elif role == "tf_effect":
        checks.append(("tf_state_id", edge["source_state"], step.get("tf_state_id")))

    # 有些历史记录尚未单独标注位点；保留“未核验”，不把它写成已匹配。
    site = binding.get("target_site")
    report["target_site_status"] = "unverified" if site is None else "recorded"
    if site is not None:
        checks.append(("target_site", edge["target_site"], site))

    mismatches = [
        {"field": name, "expected": expected, "actual": actual}
        for name, expected, actual in checks if expected != actual
    ]
    report["mismatches"] = mismatches
    report["status"] = "binding_mismatch" if mismatches else "ready_to_compare"
    return report


def run_mark_gene_pair(prepared, cell, *, n_ticks, duration, time_unit):
    """运行 B 与 A+B 的教学对照；A 通过持久修饰影响 GeneBase。"""
    return _run_mark_gene_pair(
        prepared, cell, n_ticks=n_ticks, duration=duration, time_unit=time_unit
    )


def _run_mark_gene_pair(prepared, cell, *, n_ticks, duration, time_unit,
                        replayed_baseline=None):
    import json
    from pathlib import Path
    from tempfile import TemporaryDirectory

    from simulation.forward import run_node_ticks

    if prepared["status"] != "ready_to_compare":
        raise ValueError(f"提案尚不能成对运行：{prepared['status']}")

    gene_id = prepared["gene_id"]
    requirement_id = prepared["requirement_id"]
    baseline = prepared["baseline_model"]
    candidate = prepared["candidate_model"]
    left = _target_plan(baseline, gene_id, requirement_id)
    right = _target_plan(candidate, gene_id, requirement_id)
    differences = []

    if "fixed_base" not in left or "tf_effect" not in left or "mark_write" in left:
        raise ValueError("此路线需要原图使用固定基础值和 B 类即时公式")
    if not all(key in right for key in ("mark_write", "base_mapping", "tf_effect")):
        raise ValueError("此路线需要候选图使用 A 写入、修饰映射和 B 类即时公式")

    if left["tf_effect"] != right["tf_effect"]:
        differences.append("shared_tf_effect")

    # 保留旧边的绑定也要一致，比较时忽略列表排列顺序。
    old_bindings = {b["edge_id"]: b for b in left["bindings"]}
    retained = {
        b["edge_id"]: b for b in right["bindings"]
        if b["edge_id"] != prepared["edge_id"]
    }
    if old_bindings != retained:
        differences.append("shared_bindings")

    fixed = left["fixed_base"]
    mapping = right["base_mapping"]
    writer = right["mark_write"]
    if (fixed["value"], fixed["gene_value_unit"]) != (
        mapping["base_at_reference"], mapping["gene_value_unit"]
    ):
        differences.append("reference_base_or_unit")
    if writer["mark_state_id"] != mapping["mark_state_id"]:
        differences.append("written_mark_vs_mapped_mark")

    # 除目标 gene 计划外，两边实际要执行的其他计划也要一致。
    def other_plans(model):
        execution = model["execution_plan"]
        return {
            "reaction_section": model["reaction_section"],
            "stages": {k: v for k, v in execution.items() if k != "gene"},
            "other_genes": [
                p for p in execution["gene"]["plans"]
                if (p["gene_id"], p["requirement_id"]) != (gene_id, requirement_id)
            ],
        }

    if other_plans(baseline) != other_plans(candidate):
        differences.append("other_execution_plans")

    result = {
        "proposal_id": prepared["proposal_id"],
        "gene_id": gene_id,
        "edge_id": prepared["edge_id"],
        "formula_evidence_ids": prepared["formula_evidence_ids"],
        "target_site_status": prepared["target_site_status"],
        "differences": differences,
    }
    if differences:
        return {**result, "status": "comparison_confounded"}

    traces = {}
    with TemporaryDirectory() as tmp:
        for side, model in (("baseline", baseline), ("candidate", candidate)):
            if side == "baseline" and replayed_baseline is not None:
                traces[side] = replayed_baseline
                continue
            folder = Path(tmp) / side
            folder.mkdir()
            for filename, document in (("cell.json", cell), ("assembled.json", model)):
                (folder / filename).write_text(
                    json.dumps(document, allow_nan=False), encoding="utf-8"
                )
            traces[side] = run_node_ticks(
                folder, n_ticks=n_ticks, duration=duration, time_unit=time_unit
            )

    return {**result, "status": "ran", "traces": traces}


def load_replayable_baseline(model_dir, trace_path):
    """读取原运行材料，核验身份与完整轨迹，并记录本次读取的文件指纹。"""
    import hashlib
    import json
    from math import isfinite
    from pathlib import Path
    from tempfile import TemporaryDirectory

    from simulation.forward import run_node_ticks

    model_dir = Path(model_dir)
    paths = {
        "graph": model_dir / "graph.json",
        "cell": model_dir / "cell.json",
        "assembled": model_dir / "assembled.json",
        "trace": Path(trace_path),
    }
    documents = {}
    raw_files = {}
    artifacts = {}
    for name, path in paths.items():
        raw = path.read_bytes()
        documents[name] = json.loads(raw.decode("utf-8-sig"))
        raw_files[name] = raw
        artifacts[name] = {
            "path": str(path.resolve()),
            "sha256": hashlib.sha256(raw).hexdigest(),
        }

    graph = documents["graph"]
    cell = documents["cell"]
    assembled = documents["assembled"]
    trace = documents["trace"]
    graph_id = graph["graph_id"]
    cell_id = cell["cell_id"]
    if any(doc["graph_id"] != graph_id for doc in (cell, assembled, trace)):
        raise ValueError("冻结 graph、cell、组装模型与轨迹的 graph_id 不一致")
    if any(doc["cell_id"] != cell_id for doc in (assembled, trace)):
        raise ValueError("冻结 cell、组装模型与轨迹的 cell_id 不一致")

    seconds = trace["tick_seconds"]
    if type(seconds) not in (int, float) or not isfinite(seconds) or seconds <= 0:
        raise ValueError("原轨迹的 tick_seconds 需要是有限正数")
    if not isinstance(trace["ticks"], list) or not trace["ticks"]:
        raise ValueError("原轨迹需要包含至少一轮")

    # 用刚才计算指纹的那份字节回放，避免再次读取路径时文件内容已变。
    with TemporaryDirectory() as tmp:
        replay_dir = Path(tmp)
        for name in ("cell", "assembled"):
            (replay_dir / f"{name}.json").write_bytes(raw_files[name])
        replay = run_node_ticks(
            replay_dir, n_ticks=len(trace["ticks"]), duration=seconds, time_unit="s"
        )

    for index, (saved, actual) in enumerate(zip(trace["ticks"], replay["ticks"]), 1):
        if saved != actual:
            raise ValueError(f"冻结基线回放不一致：第 {index} 轮的轨迹不同")
    # simulate 可以给磁盘轨迹附加顶层信息；逐一核验运行器产生的全部字段。
    for key, value in replay.items():
        if key not in trace or trace[key] != value:
            raise ValueError(f"冻结基线回放不一致：字段 {key} 不同或缺失")

    return {
        "status": "replayed",
        "graph": graph,
        "cell": cell,
        "model": assembled,
        "trace": trace,
        "artifacts": artifacts,
        "run_settings": {"n_ticks": len(trace["ticks"]), "tick_seconds": seconds},
    }


def run_frozen_mark_challenge(model_dir, trace_path, proposal, *, history_dir):
    """以已核验的旧运行为基线，仅从当前历史组装候选图。"""
    frozen = load_replayable_baseline(model_dir, trace_path)
    settings = frozen["run_settings"]
    prepared = _prepare_gene_pair(
        frozen["graph"], frozen["cell"], proposal,
        history_dir=history_dir, frozen_model=frozen["model"],
    )
    report = {
        "baseline_artifacts": frozen["artifacts"],
        "run_settings": settings,
        "preparation": prepared,
        "status": prepared["status"],
    }
    if prepared["status"] != "ready_to_compare":
        return report

    run = _run_mark_gene_pair(
        prepared, frozen["cell"], n_ticks=settings["n_ticks"],
        duration=settings["tick_seconds"], time_unit="s",
        replayed_baseline=frozen["trace"],
    )
    report["status"] = run["status"]
    report["run"] = run
    return report
