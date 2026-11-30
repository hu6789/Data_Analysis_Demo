"""根据一轮已提交的 trace，核对当前阶段所有直接下游的数值条件。"""

from math import isfinite
from operator import eq, ge, gt, le, lt

from .features import read_tick_feature


COMPARISONS = {">=": ge, ">": gt, "<=": le, "<": lt, "==": eq}


def evaluate_threshold(criterion, tick, cell):
    """保留实际取值、单位、时间和阈值，给出 met / unmet / unknown。"""
    criterion_id = criterion["id"]
    op = criterion.get("op")
    if not isinstance(op, str) or op not in COMPARISONS:
        raise ValueError(f"{criterion_id}: 未支持的阈值比较符 {op!r}")

    threshold = criterion.get("threshold")
    if type(threshold) not in (int, float) or not isfinite(threshold):
        raise ValueError(f"{criterion_id}: threshold 需要是有限数值")

    reading = read_tick_feature(criterion, tick, cell)
    if reading["status"] == "missing":
        outcome = "unknown"
    elif COMPARISONS[op](reading["value"], threshold):
        outcome = "met"
    else:
        outcome = "unmet"

    return {
        "criterion_id": criterion_id,
        "outcome": outcome,
        "op": op,
        "threshold": threshold,
        "reading": reading,
    }


def _evaluate_criterion(definition, criterion_id, tick, cell, path_steps, event_memory):
    spec = definition.criteria[criterion_id]
    kind = spec.get("kind", "threshold")
    if kind == "threshold":
        return evaluate_threshold(spec, tick, cell)
    if kind != "observed_before":
        raise ValueError(f"{criterion_id}: 未支持的判据种类 {kind!r}")

    earlier = spec.get("earlier")
    later = spec.get("later")
    if earlier == later:
        raise ValueError(f"{criterion_id}: 先后判据需要两个不同的特征")
    for ref in (earlier, later):
        if not isinstance(ref, str) or ref not in definition.criteria:
            raise ValueError(f"{criterion_id}: 未知特征判据 {ref!r}")
        feature = definition.criteria[ref]
        if feature.get("kind", "threshold") != "threshold" or feature.get("source") != "end_state":
            raise ValueError(f"{criterion_id}: {ref} 需要是轮末状态的阈值判据")

    current = evaluate_threshold(definition.criteria[later], tick, cell)
    previous_hit = None
    for step in reversed(path_steps):
        prior = step["criteria"].get(earlier)
        if prior is None or prior["outcome"] != "met":
            continue
        reading = prior["reading"]
        if step["tick"] < tick["tick"] and reading["time_s"] < tick["end_s"]:
            previous_hit = {
                "transition_id": step["transition_id"],
                "tick": step["tick"],
                "reading": dict(reading),
            }
            break

    watched = event_memory.get(earlier)
    if (watched is not None and watched["tick"] < tick["tick"]
            and watched["reading"]["time_s"] < tick["end_s"]
            and (previous_hit is None or watched["tick"] > previous_hit["tick"])):
        previous_hit = dict(watched)

    if current["outcome"] == "unmet":
        outcome, reason = "unmet", "later_threshold_unmet"
    elif current["outcome"] == "unknown":
        outcome, reason = "unknown", "later_reading_missing"
    elif previous_hit is None:
        outcome, reason = "unknown", "earlier_observation_unconfirmed"
    else:
        outcome, reason = "met", "ordered_observations"

    return {
        "criterion_id": criterion_id,
        "kind": kind,
        "outcome": outcome,
        "reason": reason,
        "earlier_id": earlier,
        "earlier_evidence": previous_hit,
        "later_id": later,
        "later_evaluation": current,
    }


def assess_downstream(definition, stage_id, tick, cell, *, path_steps=(), event_memory=None):
    """从 stage_id 查一步；返回每条转移的依据，供路径更新使用。"""
    routes = definition.outgoing(stage_id)
    evaluations = {}
    checked = []

    for route in routes:
        outcomes = []
        for criterion_id in route["all_of"]:
            if criterion_id not in evaluations:
                evaluations[criterion_id] = _evaluate_criterion(
                    definition, criterion_id, tick, cell, path_steps, event_memory or {}
                )
            outcomes.append(evaluations[criterion_id]["outcome"])

        # all_of：有一项明确未满足，就足以判断这条转移本轮未满足。
        if "unmet" in outcomes:
            outcome = "unmet"
        elif "unknown" in outcomes:
            outcome = "unknown"
        else:
            outcome = "met"

        checked.append({**route, "outcome": outcome})

    return {
        "lineage_version": definition.version,
        "tick": tick["tick"],
        "from_stage": stage_id,
        "criteria": evaluations,
        "routes": checked,
    }


def start_lineage(definition, cell_id, stage_id):
    """从一个已知阶段开始，保存 cell 身份、当前 type 和路径来历。"""
    if stage_id not in definition.stages:
        raise ValueError(f"未知起始阶段：{stage_id}")
    if not isinstance(cell_id, str) or not cell_id.strip():
        raise ValueError("cell_id 需要是非空文本")
    return {
        "lineage_version": definition.version,
        "cell_id": cell_id,
        "type_id": definition.stages[stage_id]["type_id"],
        "start_stage": stage_id,
        "last_tick": None,
        "paths": [{"stage_id": stage_id, "steps": [], "event_memory": {}}],
        "pending_type_change": None,
    }


def advance_lineage(definition, previous, tick, cell):
    """按上一轮各路径的直接下游核对一次；跨 type 请求留给提交端。"""
    from copy import deepcopy

    if previous["lineage_version"] != definition.version:
        raise ValueError("进度与路线定义版本不一致")
    if previous["cell_id"] != cell["cell_id"]:
        raise ValueError("进度与输入 cell 的身份不一致")
    if previous["pending_type_change"] is not None:
        raise ValueError("上一轮的 type 切换请求仍待处理")

    tick_id = tick["tick"]
    if type(tick_id) is not int:
        raise ValueError("tick 编号需要是整数")
    last_tick = previous["last_tick"]
    if last_tick is not None and tick_id != last_tick + 1:
        raise ValueError(f"进度已到 tick {last_tick}，下一轮应为 {last_tick + 1}")

    paths = []
    decisions = []
    crossings = []

    for path_index, path in enumerate(previous["paths"]):
        stage_id = path["stage_id"]
        if definition.stages[stage_id]["type_id"] != previous["type_id"]:
            raise ValueError(f"阶段 {stage_id} 与当前 type 不一致")

        assessment = assess_downstream(
            definition, stage_id, tick, cell, path_steps=path["steps"],
            event_memory=path.get("event_memory", {}),
        )
        # 本轮观察在先后判定完成后写入，供下一轮使用。
        memory = deepcopy(path.get("event_memory", {}))
        watched_now = {}
        for key in definition.stages[stage_id].get("watch", []):
            check = assessment["criteria"].get(key)
            if check is None:
                check = evaluate_threshold(definition.criteria[key], tick, cell)
            watched_now[key] = check
            if check["outcome"] == "met":
                memory[key] = {
                    "origin": "stage_watch",
                    "stage_id": stage_id,
                    "tick": tick_id,
                    "reading": deepcopy(check["reading"]),
                }
        assessment["watched"] = watched_now
        path = {**path, "event_memory": memory}
        met = [r for r in assessment["routes"] if r["outcome"] == "met"]
        unknown = [r for r in assessment["routes"] if r["outcome"] == "unknown"]
        decisions.append({"path_index": path_index, "assessment": assessment})

        if unknown or not met:
            paths.append(deepcopy(path))
            continue

        # 跨 type 的路径保留在源阶段，直到外层明确提交。
        stayed_for_crossing = False
        for route in met:
            step = {
                "tick": tick_id,
                "transition_id": route["transition_id"],
                "from_stage": stage_id,
                "to_stage": route["to_stage"],
                "criteria": {
                    key: deepcopy(assessment["criteria"][key]) for key in route["all_of"]
                },
            }
            if route["requires_type_change"]:
                crossings.append({
                    "path_index": path_index,
                    "to_type": route["to_type"],
                    "step": step,
                })
                if not stayed_for_crossing:
                    paths.append(deepcopy(path))
                    stayed_for_crossing = True
            else:
                paths.append({
                    "stage_id": route["to_stage"],
                    "event_memory": deepcopy(memory),
                    "steps": deepcopy(path["steps"]) + [step],
                })

    # 只有所有仍可行的路径都指向同一目标身份和阶段，
    # 且没有可走的同 type 分支时，才向提交端发出唯一请求。
    targets = {(item["to_type"], item["step"]["to_stage"]) for item in crossings}
    crossing_paths = {item["path_index"] for item in crossings}
    local_move = any(p["steps"] and p["steps"][-1]["tick"] == tick_id for p in paths)
    pending = None
    if (len(targets) == 1 and len(crossing_paths) == len(previous["paths"])
            and not local_move):
        to_type, to_stage = next(iter(targets))
        pending = {
            "from_type": previous["type_id"],
            "to_type": to_type,
            "to_stage": to_stage,
            "requested_at_tick": tick_id,
            "effective_tick": tick_id + 1,
            "routes": crossings,
        }

    state = {
        **previous,
        "last_tick": tick_id,
        "paths": paths,
        "pending_type_change": pending,
    }
    return {
        "state": state,
        "trace": {
            "tick": tick_id,
            "decisions": decisions,
            "crossing_candidates": crossings,
        },
    }
