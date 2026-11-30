"""DA_ECR 的命令行入口。"""

import argparse
import os
from tempfile import NamedTemporaryFile
import json
from pathlib import Path

from data_processing.dispatch import process_table
from model_output.export import export_model
from simulation.forward import run_node_ticks
from local_prediction.gene import (
    collect_tf_groups, compare_tf_effects, predict_additive_pair,
)
from data_processing.gene_quant.mrna_candidates import find_intervals
from data_processing.gene_quant.mrna_review import review_interval
from data_processing.gene_quant.mrna_history import infer_from_history
from history_update.update import (
    link_evidence, list_evidence_ids, read_evidence, save_evidence,
)


PROJECT_DIR = Path(__file__).resolve().parent


MRNA_QUANTITIES = {"mature_mrna_abundance", "mature_mrna_half_life"}


def update_mrna_estimates(affected, history_dir):
    """只处理本次导入涉及的基因和实验背景。"""
    created_count = 0
    existing_count = 0

    for gene, contexts in sorted(affected.items()):
        for evidence_id in list_evidence_ids(
            object_kind="gene", object_id=gene, history_dir=history_dir
        ):
            record = read_evidence(evidence_id, history_dir=history_dir)
            fields = record["fields"]
            if (record["kind"] != "observation"
                    or fields.get("quantity") != "mature_mrna_half_life"
                    or fields.get("object_id") != gene
                    or fields.get("context_id") not in contexts):
                continue

            found = find_intervals(evidence_id, history_dir=history_dir)
            for issue in found["issues"]:
                print(f"选材提示 {gene}：{issue}")

            for interval in found["intervals"]:
                try:
                    result = infer_from_history(**interval, history_dir=history_dir)
                except ValueError as error:
                    print(f"推断提示 {gene}：{interval}，{error}")
                    continue

                result_id, created = save_evidence(result, history_dir=history_dir)
                link_evidence(
                    result_id, object_kind="gene", object_id=gene,
                    history_dir=history_dir,
                )
                if created:
                    created_count += 1
                else:
                    existing_count += 1

    print(f"新增推断 {created_count}，已有推断 {existing_count}")


def ingest(table_path, spec_path, history_dir):
    """按说明处理一张表，登记证据并建立对象引用。"""
    with spec_path.open(encoding="utf-8-sig") as stream:
        spec = json.load(stream)

    object_links = spec.get("objects", [])
    for item in object_links:
        if item["kind"] not in ("node", "passive", "gene", "behavior", "edge"):
            raise ValueError(f"{spec_path}: 未知对象类别 {item['kind']!r}")

    affected = {}
    new_records = 0
    existing_records = 0
    new_links = 0

    for record in process_table(
        table_path.resolve(),
        kind=spec["kind"],
        columns=spec["columns"],
        metadata=spec.get("metadata"),
    ):
        # 先检查这行指定的所有对象，再登记这一行。
        targets = []
        for item in object_links:
            field = item["field"]
            object_id = record["fields"].get(field)
            if not isinstance(object_id, str) or not object_id.strip() or object_id in (".", ".."):
                raise ValueError(
                    f"{record['source_file']}:{record['source_line']}: "
                    f"对象关联字段 {field!r} 缺失或无效"
                )
            targets.append((item["kind"], object_id))

        fields = record["fields"]
        if record["kind"] == "observation" and fields.get("quantity") in MRNA_QUANTITIES:
            gene = fields["object_id"]
            gene_target = ("gene", gene)
            if gene_target not in targets:
                targets.append(gene_target)
            context = fields.get("context_id")
            if isinstance(context, str) and context.strip():
                affected.setdefault(gene, set()).add(context)
            else:
                print(f"选材提示 {gene}：缺少 context_id，本行仅登记观测。")

        evidence_id, created = save_evidence(record, history_dir=history_dir)
        if created:
            new_records += 1
        else:
            existing_records += 1

        # 已有证据也检查关联，因此补充对象说明后可以重跑。
        for object_kind, object_id in targets:
            if link_evidence(
                evidence_id,
                object_kind=object_kind,
                object_id=object_id,
                history_dir=history_dir,
            ):
                new_links += 1

    print(f"新增证据 {new_records}，已有证据 {existing_records}，新增对象引用 {new_links}")
    if affected:
        update_mrna_estimates(affected, history_dir)


def show_history(object_kind, object_id, history_dir):
    """读取对象名下的记录，在展示时附上适用的选材复核结果。"""
    entries = []
    for evidence_id in list_evidence_ids(
        object_kind=object_kind, object_id=object_id, history_dir=history_dir
    ):
        record = read_evidence(evidence_id, history_dir=history_dir)
        entry = {"evidence_id": evidence_id, "record": record}
        if (
            record["kind"] == "inference"
            and record["fields"].get("quantity")
            == "mature_mrna_constant_production_rate_estimate"
        ):
            entry["review"] = review_interval(evidence_id, history_dir=history_dir)
        entries.append(entry)

    print(json.dumps({
        "object_kind": object_kind,
        "object_id": object_id,
        "count": len(entries),
        "entries": entries,
    }, ensure_ascii=False, indent=2))


def run_gene_pair(gene, tf_a, tf_b, task_path, history_dir):
    """从历史选取可比观测，将预测和后续核对分别登记。"""
    with task_path.open(encoding="utf-8-sig") as stream:
        criteria = json.load(stream)

    # 加和公式对 A、B 对称；交换命令参数仍应得到同一条预测。
    tf_a, tf_b = sorted((tf_a.strip(), tf_b.strip()))
    grouped = collect_tf_groups(gene, history_dir=history_dir, **criteria)
    comparison = compare_tf_effects(grouped, tf_a, tf_b)
    candidate = predict_additive_pair(comparison)

    report = {
        "status": candidate["status"],
        "missing_groups": candidate["missing_groups"],
        "selection_issues": candidate["selection_issues"],
        "prediction_id": None,
        "predicted_value": candidate["predicted_value"],
        "check_id": None,
        "check": candidate["observed_check"],
    }
    if candidate["status"] == "predicted":
        fields = {**candidate["selection"], "tf_a": tf_a, "tf_b": tf_b}
        prediction = {
            "kind": "candidate_prediction",
            "fields": fields,
            "formula": candidate["formula"],
            "assumption": candidate["assumption"],
            "value": candidate["predicted_value"],
            "sources": candidate["prediction_sources"],
        }
        prediction_id, _ = save_evidence(prediction, history_dir=history_dir)
        link_evidence(prediction_id, object_kind="gene", object_id=gene,
                      history_dir=history_dir)
        report["prediction_id"] = prediction_id

        check = candidate["observed_check"]
        if check is not None:
            check_record = {
                "kind": "prediction_check",
                "fields": fields,
                "prediction_id": prediction_id,
                **check,
            }
            check_id, _ = save_evidence(check_record, history_dir=history_dir)
            link_evidence(check_id, object_kind="gene", object_id=gene,
                          history_dir=history_dir)
            report["check_id"] = check_id

    print(json.dumps(report, ensure_ascii=False, indent=2))


def run_export(graph_path, cell_path, *, history_dir, run_dir):
    """读取指定的 graph 和 cell，导出快照，并显示本次组装摘要。"""
    with graph_path.open(encoding="utf-8-sig") as stream:
        graph = json.load(stream)
    with cell_path.open(encoding="utf-8-sig") as stream:
        cell = json.load(stream)

    saved = export_model(graph, cell, history_dir=history_dir, run_dir=run_dir)
    with (saved / "assembled.json").open(encoding="utf-8") as stream:
        assembled = json.load(stream)

    print(json.dumps({
        "model_dir": str(saved.resolve()),
        "graph_id": assembled["graph_id"],
        "cell_id": assembled["cell_id"],
        "assembly_status": assembled["assembly_status"],
        "assembly_issues": assembled["assembly_issues"],
    }, ensure_ascii=False, indent=2))


def run_simulate(run_dir, *, n_ticks, duration, time_unit, output=None):
    """运行冻结模型的 Node 阶段，保存完整轨迹并打印摘要。"""
    model_dir = (run_dir / "model").resolve()
    destination = output if output is not None else run_dir / "results" / "node_trace.json"
    if destination.exists():
        raise FileExistsError(f"轨迹已存在，请用 --output 指定新的文件名：{destination}")

    trace = run_node_ticks(model_dir, n_ticks=n_ticks, duration=duration, time_unit=time_unit)
    trace["model_dir"] = str(model_dir)
    destination.parent.mkdir(parents=True, exist_ok=True)

    # 写完完整 JSON 后再发布；两个进程选中同一文件名时也不会互相覆盖。
    with NamedTemporaryFile(dir=destination.parent, delete=False) as stream:
        temporary = Path(stream.name)
    try:
        with temporary.open("w", encoding="utf-8") as stream:
            json.dump(trace, stream, ensure_ascii=False, indent=2, allow_nan=False)
            stream.write("\n")
        os.link(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)

    print(json.dumps({
        "graph_id": trace["graph_id"],
        "cell_id": trace["cell_id"],
        "executed_stages": trace["executed_stages"],
        "ticks": len(trace["ticks"]),
        "tick_seconds": trace["tick_seconds"],
        "end_s": trace["ticks"][-1]["end_s"],
        "final_state": trace["final_state"],
        "unexecuted_gene_requirements": trace["unexecuted_gene_requirements"],
        "trace_file": str(destination.resolve()),
    }, ensure_ascii=False, indent=2))


def run_compare(observation_id, *, trace_path, cell_path, history_dir, target=None):
    """核对指定观测，并为原观测与核对记录建立对象引用。"""
    from history_update.comparison import save_observation_comparison

    observation = read_evidence(observation_id, history_dir=history_dir)
    fields = observation["fields"]
    behavior_id = fields.get("behavior_id")
    if fields.get("quantity") == "initiations_during_interval" and behavior_id:
        expected = ("behavior", behavior_id)
        if target is not None and tuple(target) != expected:
            raise ValueError(f"这条观测指定的归档对象为 behavior {behavior_id}")
        target = expected

    if target is not None:
        kind, object_id = target
        if kind not in ("node", "passive", "gene", "behavior", "edge"):
            raise ValueError(f"未知对象类别 {kind!r}")
        if (not isinstance(object_id, str) or not object_id.strip()
                or object_id in (".", "..") or "/" in object_id or chr(92) in object_id):
            raise ValueError(f"无效对象编号 {object_id!r}")

    comparison_id, created = save_observation_comparison(
        observation_id, trace_path=trace_path, cell_path=cell_path, history_dir=history_dir
    )
    if target is not None:
        for evidence_id in (observation_id, comparison_id):
            link_evidence(
                evidence_id, object_kind=target[0], object_id=target[1],
                history_dir=history_dir,
            )

    record = read_evidence(comparison_id, history_dir=history_dir)
    summary = {
        "comparison_id": comparison_id,
        "observation_id": observation_id,
        "created": created,
        "object": list(target) if target is not None else None,
        "status": record["fields"]["status"],
    }
    result = record["result"]
    for key in ("observed", "predicted", "residual", "reason"):
        if key in result:
            summary[key] = result[key]
    print(json.dumps(summary, ensure_ascii=False, indent=2))


def run_initiation_bounds(comparison_id, *, history_dir):
    """从核对记录反推起始量下界，并显示本次登记结果。"""
    from history_update.cross_layer_inference import save_initiation_bounds

    inference_id, created = save_initiation_bounds(
        comparison_id, history_dir=history_dir
    )
    record = read_evidence(inference_id, history_dir=history_dir)
    result = record["result"]
    summary = {
        "inference_id": inference_id,
        "created": created,
        "comparison_id": record["comparison_id"],
        "observation_id": record["observation_id"],
        "behavior_id": record["fields"]["behavior_id"],
        "status": result["status"],
    }
    for key in (
        "start_s", "end_s", "observed", "predicted", "residual", "unit",
        "request_scope", "request_bound", "resource_scope", "resource_bounds",
        "reason",
    ):
        if key in result:
            summary[key] = result[key]
    print(json.dumps(summary, ensure_ascii=False, indent=2))


def evaluate_and_register(folder, selection_path, *, history_dir, filename):
    from challenge.evaluation import save_challenge_evaluation
    from history_update.challenge import register_challenge_evaluation

    selection = json.loads(selection_path.read_text(encoding="utf-8-sig"))
    if not isinstance(selection, list):
        raise ValueError("观测清单需要是 JSON 列表，每项提供 observation_id 和 role")

    saved = save_challenge_evaluation(
        folder, selection, history_dir=history_dir, filename=filename
    )
    evidence_id, created = register_challenge_evaluation(
        folder, history_dir=history_dir, filename=filename
    )
    report = saved["report"]
    return {
        "proposal_id": report["proposal_id"],
        "run_status": report["run_status"],
        "challenge_dir": str(folder),
        "evaluation_path": saved["path"],
        "observation_count": len(report["observations"]),
        "evaluation_evidence_id": evidence_id,
        "history_created": created,
    }


def run_edge_challenge(args):
    from challenge.artifacts import save_frozen_mark_challenge

    proposal = json.loads(args.proposal.read_text(encoding="utf-8-sig"))
    save_frozen_mark_challenge(
        args.model_dir, args.trace, proposal,
        history_dir=args.history_dir, output_dir=args.output_dir,
    )
    summary = evaluate_and_register(
        args.output_dir, args.observations,
        history_dir=args.history_dir, filename="evaluation.json",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


def run_edge_nomination(args):
    """从目标 gene 的对象历史整理材料，提名持久修饰写入候选。"""
    from local_prediction.edge_evidence import collect_edge_evidence
    from local_prediction.edge_nomination import nominate_mark_edges

    graph = json.loads(args.graph.read_text(encoding="utf-8-sig"))
    task = json.loads(args.task.read_text(encoding="utf-8-sig"))
    gene_id = task["gene_id"]
    requirements = [
        req for gene in graph["genes"] if gene["id"] == gene_id
        for req in gene["requirements"] if req["id"] == task["requirement_id"]
    ]
    if len(requirements) != 1 or requirements[0]["purpose"] != "dynamic_transcription":
        raise ValueError(f"{gene_id}: 需要指定图中唯一的一项动态转录需求")

    states = {}
    for item in task.get("occupancy_states", []):
        key = (item["node_id"], gene_id, item["target_site"])
        if key in states:
            raise ValueError(f"占位状态映射重复：{key}")
        states[key] = item["state_id"]

    ids = sorted(list_evidence_ids(
        object_kind="gene", object_id=gene_id, history_dir=args.history_dir
    ))
    records = ((eid, read_evidence(eid, history_dir=args.history_dir)) for eid in ids)
    evidence = collect_edge_evidence(
        records, gene_id=gene_id, context_id=task["context_id"],
        mark_state_id=task["mark_state_id"],
    )
    result = nominate_mark_edges(
        graph, evidence, requirement_id=task["requirement_id"], occupancy_states=states
    )
    result["requirement_id"] = task["requirement_id"]
    result["history_record_count"] = len(ids)
    print(json.dumps(result, ensure_ascii=False, indent=2))


def _save_lineage_report(output, report):
    """完整写入一份新的 lineage 报告。"""
    payload = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=output.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(payload.encode("utf-8"))
            stream.flush()
            try:
                os.link(temporary, output)
            except FileExistsError:
                raise FileExistsError(f"回放结果已存在，请指定新的输出路径：{output}") from None
        finally:
            temporary.unlink(missing_ok=True)


def run_lineage_replay(args):
    """从已知阶段回放一份模拟轨迹，保存逐轮 lineage 判定。"""
    from type_lineage.definition import load_lineage
    from type_lineage.replay import replay_lineage

    definition = load_lineage(args.lineage)
    trace = json.loads(args.trace.read_text(encoding="utf-8-sig"))
    cell = json.loads(args.cell.read_text(encoding="utf-8-sig"))
    report = replay_lineage(definition, trace, cell, start_stage=args.start_stage)

    output = args.output
    _save_lineage_report(output, report)

    summary = {
        "cell_id": report["cell_id"],
        "lineage_version": report["lineage_version"],
        "status": report["status"],
        "last_assessed_tick": report["last_assessed_tick"],
        "current_type": report["state"]["type_id"],
        "current_stages": [p["stage_id"] for p in report["state"]["paths"]],
        "continuation": report["continuation"],
        "output": str(output),
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))


def run_lineage_online(args):
    """根据 lineage 的逐轮判定选择冻结模型，连续运行同一个 cell。"""
    from type_lineage.definition import load_lineage
    from type_lineage.runtime import run_lineage_ticks

    definition = load_lineage(args.lineage)
    mapping = json.loads(args.models.read_text(encoding="utf-8-sig"))
    if not isinstance(mapping, dict) or not mapping:
        raise ValueError("模型清单需要是非空的 graph_id → 模型目录对象")

    model_dirs = {}
    for graph_id, directory in mapping.items():
        if not isinstance(directory, str) or not directory.strip():
            raise ValueError(f"{graph_id}: 模型目录需要是非空路径")
        model_dirs[graph_id] = (args.models.parent / directory).resolve()

    report = run_lineage_ticks(
        definition, model_dirs, start_stage=args.start_stage, n_ticks=args.ticks,
        duration=args.duration, time_unit=args.time_unit,
    )
    _save_lineage_report(args.output, report)
    state = report["lineage_state"]
    print(json.dumps({
        "cell_id": report["cell_id"],
        "lineage_version": report["lineage_version"],
        "last_tick": state["last_tick"],
        "end_s": report["rounds"][-1]["simulation"]["end_s"],
        "current_type": state["type_id"],
        "current_stages": [p["stage_id"] for p in state["paths"]],
        "last_executed_graph": report["rounds"][-1]["graph_id"],
        "pending_type_change": state["pending_type_change"],
        "output": str(args.output),
    }, ensure_ascii=False, indent=2))


def main():
    parser = argparse.ArgumentParser(description="DA_ECR 项目入口")
    commands = parser.add_subparsers(dest="command", required=True)
    importer = commands.add_parser("ingest", help="把一张表登记进历史")
    importer.add_argument("table", type=Path, help="输入 CSV 或 TSV")
    importer.add_argument("--spec", type=Path, required=True, help="这张表的 JSON 说明")
    importer.add_argument("--history-dir", type=Path, default=PROJECT_DIR / "history")
    viewer = commands.add_parser("history", help="查看一个对象的证据、推断和复核结果")
    viewer.add_argument("object_kind", choices=["node", "passive", "gene", "behavior", "edge"])
    viewer.add_argument("object_id", help="例如 EGR1")
    viewer.add_argument("--history-dir", type=Path, default=PROJECT_DIR / "history")
    pair = commands.add_parser("gene-pair", help="从 gene 历史预测双 TF 扰动读数")
    pair.add_argument("gene")
    pair.add_argument("tf_a")
    pair.add_argument("tf_b")
    pair.add_argument("--task", required=True, type=Path, help="用于选材的实验条件 JSON")
    pair.add_argument("--history-dir", type=Path, default=PROJECT_DIR / "history")
    exporter = commands.add_parser("export", help="组装 graph 和 cell，冻结本次模型")
    exporter.add_argument("graph", type=Path, help="graph JSON 文件")
    exporter.add_argument("cell", type=Path, help="cell JSON 文件")
    exporter.add_argument("--run-dir", required=True, type=Path, help="本次运行目录")
    exporter.add_argument("--history-dir", type=Path, default=PROJECT_DIR / "history")
    sim = commands.add_parser("simulate", help="从冻结快照运行 Node 阶段并保存轨迹")
    sim.add_argument("run_dir", type=Path, help="包含 model 子目录的运行目录")
    sim.add_argument("--ticks", required=True, type=int, help="运行轮数")
    sim.add_argument("--duration", required=True, type=float, help="每一轮的时长")
    sim.add_argument("--time-unit", required=True, choices=["s", "min", "h", "d"])
    sim.add_argument("--output", type=Path, help="可选的轨迹文件路径")
    compare = commands.add_parser("compare", help="用指定运行的轨迹核对一条历史观测")
    compare.add_argument("observation_id")
    compare.add_argument("--trace", required=True, type=Path, help="指定运行的轨迹 JSON")
    compare.add_argument("--cell", required=True, type=Path, help="该运行冻结的 cell.json")
    compare.add_argument("--history-dir", type=Path, default=PROJECT_DIR / "history")
    compare.add_argument("--object", nargs=2, metavar=("KIND", "ID"),
                         help="明确指定对象索引，例如 --object node TF")
    bounds = commands.add_parser(
        "infer-initiation-bounds", help="根据区间核对记录推导转录起始量的必要下界"
    )
    bounds.add_argument("comparison_id", help="compare 生成的核对记录编号")
    bounds.add_argument("--history-dir", type=Path, default=PROJECT_DIR / "history")
    challenge = commands.add_parser(
        "challenge", help="以冻结原运行为基线，运行并评价一条 A 类候选 edge"
    )
    challenge.add_argument("--model-dir", required=True, type=Path, help="原运行的 model 目录")
    challenge.add_argument("--trace", required=True, type=Path, help="原运行的轨迹 JSON")
    challenge.add_argument("--proposal", required=True, type=Path, help="候选 edge 提案 JSON")
    challenge.add_argument("--observations", required=True, type=Path, help="观测编号及用途清单")
    challenge.add_argument("--output-dir", required=True, type=Path, help="新 challenge 目录")
    challenge.add_argument("--history-dir", type=Path, default=PROJECT_DIR / "history")

    followup = commands.add_parser(
        "challenge-evaluate", help="用指定观测清单评价已有 challenge 并登记历史"
    )
    followup.add_argument("challenge_dir", type=Path)
    followup.add_argument("--observations", required=True, type=Path)
    followup.add_argument("--filename", default="evaluation.json")
    followup.add_argument("--history-dir", type=Path, default=PROJECT_DIR / "history")
    nominate = commands.add_parser(
        "nominate-edge", help="从目标 gene 的历史提名 A 类修饰写入候选边"
    )
    nominate.add_argument("graph", type=Path)
    nominate.add_argument("--task", required=True, type=Path,
                          help="目标 gene、背景、动态需求、修饰及占位状态映射")
    nominate.add_argument("--history-dir", type=Path, default=PROJECT_DIR / "history")
    lineage = commands.add_parser("lineage-replay", help="回放单份模拟轨迹的阶段与 type 变化")
    lineage.add_argument("lineage", type=Path, help="lineage 定义 JSON")
    lineage.add_argument("--trace", required=True, type=Path, help="模拟轨迹 JSON")
    lineage.add_argument("--cell", required=True, type=Path, help="该运行冻结的 cell JSON")
    lineage.add_argument("--start-stage", required=True, help="回放起点的已知阶段")
    lineage.add_argument("--output", required=True, type=Path, help="新的 lineage_trace.json 路径")
    online = commands.add_parser("lineage-run", help="按 type 在线选图并连续模拟一个 cell")
    online.add_argument("lineage", type=Path, help="lineage 定义 JSON")
    online.add_argument("--models", required=True, type=Path, help="graph_id 到冻结模型目录的 JSON")
    online.add_argument("--start-stage", required=True)
    online.add_argument("--ticks", required=True, type=int)
    online.add_argument("--duration", required=True, type=float)
    online.add_argument("--time-unit", required=True, choices=["s", "min", "h", "d"])
    online.add_argument("--output", required=True, type=Path)
    # compare-response: read-only history query
    response = commands.add_parser("compare-response", help="按时间窗核对独立实验的 RNA 响应")
    response.add_argument("--task", required=True, type=Path)
    response.add_argument("--history-dir", type=Path, default=PROJECT_DIR / "history")
    joint = commands.add_parser("fit-multi-tf", help="按匹配对照拟合两个 TF 的条件斜率")
    joint.add_argument("--graph", required=True, type=Path)
    joint.add_argument("--task", required=True, type=Path)
    joint.add_argument("--history-dir", required=True, type=Path)
    state_pair = commands.add_parser(
        "summarize-state-pair", help="汇总双状态轨迹联合计数"
    )
    state_pair.add_argument("--task", type=Path, required=True)
    state_pair.add_argument("--history-dir", type=Path, required=True)

    contrasts = commands.add_parser(
        "perturbation-contrasts",
        help="核对多个对象的匹配实验观测"
    )
    contrasts.add_argument("--task", type=Path, required=True)
    contrasts.add_argument("--history-dir", type=Path, required=True)

    diagnosis = commands.add_parser(
        "diagnose-perturbation",
        help="逐层核对已有模型预测与观测"
    )
    diagnosis.add_argument("--task", type=Path, required=True)

    register_m3 = commands.add_parser(
        "register-m3-report",
        help="登记已有 M3 报告及原始证据"
    )
    register_m3.add_argument(
        "--report", type=Path, required=True
    )
    register_m3.add_argument(
        "--kind",
        choices=["contrasts", "diagnosis"],
        required=True
    )
    register_m3.add_argument(
        "--history-dir", type=Path, required=True
    )

    args = parser.parse_args()

    if args.command == "register-m3-report":
        from history_update.m3_reports import cli
        cli(args.report, args.kind, args.history_dir)
        return

    if args.command == "diagnose-perturbation":
        from model_output.perturbation_diagnosis import cli
        cli(args.task)
        return

    if args.command == "perturbation-contrasts":
        from data_processing.perturbation_contrasts import cli
        cli(args.task, args.history_dir)
        return
    if args.command == "summarize-state-pair":
        from data_processing.gene_quant.state_pair import cli
        cli(args.task, args.history_dir)
        return
    if args.command == "fit-multi-tf":
        from data_processing.gene_quant.multi_tf import cli
        cli(args.graph, args.task, args.history_dir)
        return
    if args.command == "compare-response":
        from data_processing.compare_response import run_compare_response
        run_compare_response(args.task, args.history_dir)
        return

    if args.command == "lineage-run":
        run_lineage_online(args)
    elif args.command == "lineage-replay":
        run_lineage_replay(args)
    elif args.command == "nominate-edge":
        run_edge_nomination(args)
    elif args.command == "challenge":
        run_edge_challenge(args)
    elif args.command == "challenge-evaluate":
        summary = evaluate_and_register(
            args.challenge_dir, args.observations,
            history_dir=args.history_dir, filename=args.filename,
        )
        print(json.dumps(summary, ensure_ascii=False, indent=2))
    elif args.command == "infer-initiation-bounds":
        run_initiation_bounds(args.comparison_id, history_dir=args.history_dir)
    elif args.command == "compare":
        run_compare(args.observation_id, trace_path=args.trace, cell_path=args.cell,
                    history_dir=args.history_dir, target=args.object)
    elif args.command == "ingest":
        ingest(args.table, args.spec, args.history_dir)
    elif args.command == "history":
        show_history(args.object_kind, args.object_id, args.history_dir)
    elif args.command == "gene-pair":
        run_gene_pair(args.gene, args.tf_a, args.tf_b, args.task, args.history_dir)
    elif args.command == "export":
        run_export(args.graph, args.cell, history_dir=args.history_dir, run_dir=args.run_dir)
    elif args.command == "simulate":
        run_simulate(args.run_dir, n_ticks=args.ticks, duration=args.duration,
                     time_unit=args.time_unit, output=args.output)


if __name__ == "__main__":
    main()
