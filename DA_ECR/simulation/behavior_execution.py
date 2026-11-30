"""按本轮可用资源结算转录起始，并将实际 Node 变化整批提交。"""

from math import isfinite

from .node import settle_node_requests


def run_transcription_batch(requests, effects_by_behavior, state, *, state_units):
    """每项 effect 的 coefficient 表示每次起始引起的有符号状态变化。"""
    proposals = []
    with state.batch() as committed:
        for request in requests:
            behavior_id = request["behavior_id"]
            if request["tick"] != state.tick:
                raise ValueError(f"{behavior_id}: 请求属于另一 tick")
            if request["unit"] != "initiations":
                raise ValueError(f"{behavior_id}: 请求单位必须是 initiations")

            amount = request["tuned_initiations"]
            if type(amount) not in (int, float) or not isfinite(amount) or amount < 0:
                raise ValueError(f"{behavior_id}: 调参后的起始量必须是有限非负数")

            effects = effects_by_behavior.get(behavior_id)
            if not effects:
                raise ValueError(f"{behavior_id}: 缺少每次起始对应的 Node 变化")

            writes = []
            seen = set()
            for effect in effects:
                state_id = effect["state_id"]
                if state_id in seen:
                    raise ValueError(f"{behavior_id}: 同一状态 {state_id} 重复声明")
                seen.add(state_id)

                unit = effect["unit"]
                if state_id not in state_units or state_units[state_id] != unit:
                    raise ValueError(f"{behavior_id}: {state_id} 的状态或单位不匹配")
                # 产物也需要已有初值；零是有效初值。
                state.read(state_id, read_from="batch_start")

                coefficient = effect["coefficient"]
                if (type(coefficient) not in (int, float)
                        or not isfinite(coefficient) or coefficient == 0):
                    raise ValueError(f"{behavior_id}: {state_id} 的每次变化量必须有限且非零")
                writes.append({
                    "state_id": state_id,
                    "unit": unit,
                    "coefficient": coefficient,
                    "delta": coefficient * amount,
                })

            proposals.append({
                **request,
                "step_id": f"behavior/{behavior_id}",
                "requests": writes,
            })

        settled = settle_node_requests(proposals, state)
        for state_id, delta in settled["deltas"].items():
            state.add_delta(state_id, delta)

    allocations = {item["step_id"]: item for item in settled["steps"]}
    traces = []
    for proposal in proposals:
        allocation = allocations[proposal["step_id"]]
        traces.append({
            **proposal,
            "allocation_fraction": allocation["fraction"],
            "actual_initiations": proposal["tuned_initiations"] * allocation["fraction"],
            "changes": allocation["changes"],
        })

    return {
        "tick": state.tick,
        "stage": "behavior",
        "policy": settled["policy"],
        "pools": settled["pools"],
        "steps": traces,
        "committed": committed,
    }
