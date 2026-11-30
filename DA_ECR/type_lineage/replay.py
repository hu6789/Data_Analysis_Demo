"""沿一份已有的单 graph 模拟轨迹回放 lineage，记录有效边界。"""

from .progression import advance_lineage, start_lineage
from .transition import commit_type_change


def replay_lineage(definition, trace, cell, *, start_stage):
    """从给定阶段逐轮判定；下一轮需要另一 graph 时返回续算位置。"""
    cell_id = cell["cell_id"]
    graph_id = trace["graph_id"]
    if trace["cell_id"] != cell_id or cell["graph_id"] != graph_id:
        raise ValueError("回放轨迹与冻结 cell 的 cell_id 或 graph_id 不一致")
    if definition.graph_for_stage(start_stage) != graph_id:
        raise ValueError(f"起始阶段 {start_stage} 所需 graph 与输入轨迹不一致")

    state = start_lineage(definition, cell_id, start_stage)
    rounds = []
    commits = []
    continuation = None

    for tick in trace["ticks"]:
        tick_id = tick["tick"]
        pending = state["pending_type_change"]
        if pending is not None:
            committed = commit_type_change(definition, state, next_tick=tick_id)
            state = committed["state"]
            commits.append(committed["trace"])
            if committed["graph_id"] != graph_id:
                continuation = {
                    "from_tick": tick_id,
                    "required_graph_id": committed["graph_id"],
                    "source_graph_id": graph_id,
                    "reason": "graph_changed",
                }
                break

        advanced = advance_lineage(definition, state, tick, cell)
        state = advanced["state"]
        rounds.append({
            **advanced["trace"],
            "type_id": state["type_id"],
            "stages": [path["stage_id"] for path in state["paths"]],
            "pending_type_change": state["pending_type_change"],
        })

    # 若最后一轮刚提出切换，轨迹到这里恰好结束。
    # 保存待提交请求，供下一轮开始前处理。
    pending = state["pending_type_change"]
    if continuation is None and pending is not None:
        continuation = {
            "from_tick": pending["effective_tick"],
            "required_graph_id": definition.graph_for_stage(pending["to_stage"]),
            "source_graph_id": graph_id,
            "reason": "transition_at_trace_end",
        }

    return {
        "lineage_version": definition.version,
        "cell_id": cell_id,
        "source_graph_id": graph_id,
        "status": "requires_new_graph" if (
            continuation is not None and continuation["reason"] == "graph_changed"
        ) else "trace_consumed",
        "last_assessed_tick": state["last_tick"],
        "rounds": rounds,
        "commits": commits,
        "state": state,
        "continuation": continuation,
    }
