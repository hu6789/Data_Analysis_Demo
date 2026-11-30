"""在同一个分子状态上逐轮运行模型，由 lineage 决定下一轮使用的 graph。"""

import json
from pathlib import Path

from simulation.forward import SimulationState, run_model_tick
from .handoff import prepare_handoff
from .progression import advance_lineage, start_lineage
from .transition import commit_type_change


def _load_cell(model_dirs, graph_id):
    if graph_id not in model_dirs:
        raise ValueError(f"缺少 graph {graph_id} 对应的冻结模型目录")
    folder = Path(model_dirs[graph_id])
    cell = json.loads((folder / "cell.json").read_text(encoding="utf-8-sig"))
    if cell["graph_id"] != graph_id:
        raise ValueError(f"{folder}: cell 指定的 graph 与 {graph_id} 不一致")
    return folder, cell


def run_lineage_ticks(definition, model_dirs, *, start_stage, n_ticks, duration, time_unit):
    """从起始模型创建一次 cell；每轮用实际生效的模型运行并判定 lineage。"""
    if type(n_ticks) is not int or n_ticks < 1:
        raise ValueError("n_ticks 需要是正整数")

    graph_id = definition.graph_for_stage(start_stage)
    folder, cell = _load_cell(model_dirs, graph_id)
    initial = {name: item["value"] for name, item in cell["initial_states"].items()}
    molecules = SimulationState(initial.copy())
    progress = start_lineage(definition, cell["cell_id"], start_stage)
    start_s = 0
    rounds = []
    retained = {}

    for tick_id in range(1, n_ticks + 1):
        commit = None
        handoff = None
        pending = progress["pending_type_change"]
        if pending is not None:
            target_id = definition.graph_for_stage(pending["to_stage"])
            if target_id != graph_id:
                target_folder, target_cell = _load_cell(model_dirs, target_id)
                handoff = prepare_handoff(
                    cell, target_cell,
                    end_state=rounds[-1]["simulation"]["end_state"],
                    retained=retained,
                )
            change = commit_type_change(definition, progress, next_tick=tick_id)
            if handoff is not None:
                molecules.install_handoff(handoff["active"])
                retained = handoff["retained"]
                folder, cell = target_folder, target_cell
            progress = change["state"]
            graph_id = change["graph_id"]
            commit = change["trace"]

        tick = run_model_tick(
            folder, molecules, start_s=start_s, duration=duration, time_unit=time_unit
        )
        advanced = advance_lineage(definition, progress, tick, cell)
        rounds.append({
            "tick": tick["tick"],
            "graph_id": graph_id,
            "type_id": progress["type_id"],
            "commit_before_tick": commit,
            "handoff_before_tick": None if handoff is None else {
                "from_graph": rounds[-1]["graph_id"],
                "to_graph": graph_id,
                "steps": handoff["steps"],
            },
            "simulation": tick,
            "lineage": advanced["trace"],
            "stages_after_tick": [p["stage_id"] for p in advanced["state"]["paths"]],
            "pending_after_tick": advanced["state"]["pending_type_change"],
        })
        progress = advanced["state"]
        start_s = tick["end_s"]

    return {
        "cell_id": cell["cell_id"],
        "lineage_version": definition.version,
        "initial_state": initial,
        "rounds": rounds,
        "final_state": rounds[-1]["simulation"]["end_state"].copy(),
        "lineage_state": progress,
        "retained_states": retained,
    }
