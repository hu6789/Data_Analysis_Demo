"""从冻结模型快照运行指定轮数的 Node 阶段。"""

import json
from pathlib import Path

from data_processing.time import convert_time
from .node import run_node_batch
from .state import SimulationState


def run_node_ticks(model_dir, *, n_ticks, duration, time_unit):
    """从冻结 cell 初值开始，运行指定轮数。"""
    return _run_ticks(
        model_dir, n_ticks=n_ticks, duration=duration, time_unit=time_unit,
        existing_state=None, start_s=0,
    )


def run_model_tick(model_dir, state, *, start_s, duration, time_unit):
    """用指定模型在已有状态上推进一轮，返回该轮 trace。"""
    from math import isfinite

    if type(start_s) not in (int, float) or not isfinite(start_s) or start_s < 0:
        raise ValueError("start_s 需要是有限非负数")
    result = _run_ticks(
        model_dir, n_ticks=1, duration=duration, time_unit=time_unit,
        existing_state=state, start_s=start_s,
    )
    return result["ticks"][0]


def _run_ticks(model_dir, *, n_ticks, duration, time_unit, existing_state, start_s):
    """从 cell 初态出发，返回逐轮轨迹与终态。时间轴统一用秒。"""
    if type(n_ticks) is not int or n_ticks < 1:
        raise ValueError("n_ticks 需要是正整数")
    tick_seconds = convert_time(duration, time_unit, "s")
    if tick_seconds <= 0:
        raise ValueError("tick 时长必须大于零")

    model_dir = Path(model_dir)
    with (model_dir / "assembled.json").open(encoding="utf-8") as stream:
        model = json.load(stream)
    with (model_dir / "cell.json").open(encoding="utf-8") as stream:
        cell = json.load(stream)

    if (cell["cell_id"], cell["graph_id"]) != (model["cell_id"], model["graph_id"]):
        raise ValueError("快照中的 cell 与组装模型不匹配")
    plan = model.get("execution_plan", {}).get("node")
    if plan is None:
        raise ValueError("快照缺少 Node 执行计划，请用当前 export 重新导出")
    if plan["graph_id"] != model["graph_id"]:
        raise ValueError("Node 执行计划与组装模型的 graph_id 不一致")

    from .passive import run_half_life_batch
    from .gene_stage import run_gene_stage
    from .behavior import request_transcription
    from .transcription import tune_transcription
    from .behavior_execution import run_transcription_batch

    passive_plan = model["execution_plan"].get("passive", {"processes": [], "gaps": []})
    if passive_plan["gaps"]:
        detail = "；".join(
            f"{gap['id']} ({gap['state_id']}): {gap['reason']}"
            for gap in passive_plan["gaps"]
        )
        raise ValueError(f"Passive 输入尚未配齐：{detail}")
    passive_processes = passive_plan["processes"]

    gene_plan = model["execution_plan"].get("gene", {"plans": [], "gaps": []})
    if gene_plan["gaps"]:
        detail = "；".join(
            f"{gap['gene_id']}: {gap['reason']}" for gap in gene_plan["gaps"]
        )
        raise ValueError(f"Gene 执行计划输入尚未配齐：{detail}")
    gene_plans = gene_plan["plans"]
    selection_by_gene = {plan["gene_id"]: plan for plan in gene_plans}
    executed_gene_requirements = set()

    behavior_plan = model["execution_plan"].get("behavior", {"plans": [], "gaps": []})
    if behavior_plan["gaps"]:
        detail = "；".join(
            f"{gap['behavior_id']}: {gap['reason']}" for gap in behavior_plan["gaps"]
        )
        raise ValueError(f"Behavior 执行计划输入尚未配齐：{detail}")

    behaviors = behavior_plan["plans"]
    effects_by_behavior = {}
    for behavior in behaviors:
        behavior_id = behavior["id"]
        if behavior_id in effects_by_behavior:
            raise ValueError(f"重复的 Behavior 执行计划：{behavior_id}")
        if behavior["gene_id"] not in selection_by_gene:
            raise ValueError(f"{behavior_id}: 缺少 {behavior['gene_id']} 的本轮 Gene 执行计划")
        effects_by_behavior[behavior_id] = behavior["effects"]

    executed_stages = ["node"]
    if passive_processes:
        executed_stages.append("passive")
    if gene_plans:
        executed_stages.append("gene")
    if behaviors:
        executed_stages.append("behavior")

    reactions = {r["reaction_id"]: r for r in model["reaction_section"]}
    for batch in plan["batches"]:
        for step in batch["steps"]:
            if step["binding_status"] != "inputs_bound":
                detail = "；".join(step["gaps"])
                raise ValueError(f"{step['step_id']}: Node 输入尚未配齐：{detail}")

    initial = {
        state_id: item["value"]
        for state_id, item in cell["initial_states"].items()
    }
    for process in passive_processes:
        if process["state_id"] not in initial:
            raise ValueError(
                f"{process['id']}: cell 缺少 Passive 状态 {process['state_id']} 的初值"
            )

    state_units = {
        state_id: item.get("unit") for state_id, item in cell["initial_states"].items()
    }
    state = SimulationState(initial) if existing_state is None else existing_state
    ticks = []
    for index in range(n_ticks):
        state.begin_tick()
        batches = []
        for batch in plan["batches"]:
            batches.append(run_node_batch(
                batch, reactions, state, duration=tick_seconds, time_unit="s"
            ))
        tick_trace = {
            "tick": state.tick,
            "start_s": start_s + index * tick_seconds,
            "end_s": start_s + (index + 1) * tick_seconds,
            "batches": batches,
        }
        if passive_processes:
            tick_trace["passive"] = run_half_life_batch(
                passive_processes, state, duration=tick_seconds, time_unit="s"
            )
        if gene_plans:
            gene_trace = run_gene_stage(gene_plans, state, tick_seconds=tick_seconds)
            for detail in gene_trace["genes"]:
                gene_id = detail["gene_id"]
                chosen = selection_by_gene[gene_id]
                if "requirement_id" in chosen:
                    requirement_id = chosen["requirement_id"]
                    detail["requirement_id"] = requirement_id
                    executed_gene_requirements.add((gene_id, requirement_id))
                if "formula_evidence_id" in chosen:
                    detail["formula_evidence_id"] = chosen["formula_evidence_id"]
            tick_trace["gene"] = gene_trace
        if behaviors:
            requests = []
            for behavior in behaviors:
                request = request_transcription(
                    behavior, tick_trace["gene"], tick_seconds=tick_seconds
                )
                requests.append(tune_transcription(request, behavior.get("tuning")))
            tick_trace["behavior"] = run_transcription_batch(
                requests, effects_by_behavior, state, state_units=state_units
            )
        tick_trace["end_state"] = state.end_tick()
        ticks.append(tick_trace)

    return {
        "graph_id": model["graph_id"],
        "cell_id": model["cell_id"],
        "executed_stages": executed_stages,
        "unexecuted_gene_requirements": [
            {"gene_id": entry["gene_id"], "requirement_id": entry["requirement_id"]}
            for entry in model["gene_section"]
            if (entry["gene_id"], entry["requirement_id"]) not in executed_gene_requirements
        ],
        "tick_seconds": tick_seconds,
        "initial_state": initial,
        "ticks": ticks,
        "final_state": ticks[-1]["end_state"].copy(),
    }
