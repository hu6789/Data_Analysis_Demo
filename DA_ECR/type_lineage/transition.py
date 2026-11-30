"""在下一 tick 开始前提交已确认的 type 转移，保留每条路径的来历。"""

from copy import deepcopy


def commit_type_change(definition, previous, *, next_tick):
    """返回提交后的 lineage 进度、本轮 graph_id 和切换记录。"""
    if previous["lineage_version"] != definition.version:
        raise ValueError("进度与路线定义版本不一致")

    pending = previous["pending_type_change"]
    if pending is None:
        raise ValueError("当前没有待提交的 type 切换请求")

    last_tick = previous["last_tick"]
    if (type(next_tick) is not int or next_tick != last_tick + 1
            or pending["requested_at_tick"] != last_tick
            or pending["effective_tick"] != next_tick):
        raise ValueError(f"type 切换需要在 tick {pending['effective_tick']} 开始前提交")

    source_type = previous["type_id"]
    target_type = pending["to_type"]
    target_stage = pending["to_stage"]
    if pending["from_type"] != source_type or target_type == source_type:
        raise ValueError("待提交请求的源 type 与当前切换不符")
    target = definition.stages.get(target_stage)
    if target is None or target["type_id"] != target_type:
        raise ValueError(f"目标阶段 {target_stage} 与目标 type {target_type} 不符")

    paths = previous["paths"]
    new_paths = []
    covered = set()
    seen_routes = set()
    for route in pending["routes"]:
        index = route["path_index"]
        if type(index) is not int or not 0 <= index < len(paths):
            raise ValueError(f"无效的候选路径索引：{index}")

        path = paths[index]
        step = route["step"]
        transition_id = step["transition_id"]
        transition = definition.transitions.get(transition_id)
        if transition is None:
            raise ValueError(f"未知阶段转移：{transition_id}")

        if (path["stage_id"] != step["from_stage"]
                or definition.stages[path["stage_id"]]["type_id"] != source_type
                or transition["from_stage"] != path["stage_id"]
                or transition["to_stage"] != target_stage
                or step["to_stage"] != target_stage
                or route["to_type"] != target_type
                or step["tick"] != last_tick):
            raise ValueError(f"{transition_id}: 请求与原路径、目标阶段或判定轮次不符")

        required = transition["all_of"]
        if any(step["criteria"].get(key, {}).get("outcome") != "met" for key in required):
            raise ValueError(f"{transition_id}: 缺少已满足的进入判据")

        route_key = (index, transition_id)
        if route_key in seen_routes:
            raise ValueError(f"{transition_id}: 同一路径的提交请求重复")
        seen_routes.add(route_key)
        covered.add(index)
        new_paths.append({
            "stage_id": target_stage,
            "event_memory": deepcopy(path.get("event_memory", {})),
            "steps": deepcopy(path["steps"]) + [deepcopy(step)],
        })

    if not new_paths or covered != set(range(len(paths))):
        raise ValueError("仍有候选路径未确认进入目标 type")

    state = {
        **previous,
        "type_id": target_type,
        "paths": new_paths,
        "pending_type_change": None,
    }
    graph_id = definition.graph_for_stage(target_stage)
    return {
        "state": state,
        "graph_id": graph_id,
        "trace": {
            "cell_id": previous["cell_id"],
            "from_type": source_type,
            "to_type": target_type,
            "to_stage": target_stage,
            "requested_at_tick": last_tick,
            "effective_tick": next_tick,
            "graph_id": graph_id,
            "routes": deepcopy(pending["routes"]),
        },
    }
