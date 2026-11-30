"""在当前 tick 的 Node 阶段之后，执行状态池的一阶衰减。"""

from data_processing.time import convert_time, retention_fraction


def run_half_life_batch(processes, state, *, duration, time_unit):
    """各过程读取 Passive 批起点，所有衰减量统一提交。"""
    hours = convert_time(duration, time_unit, "h")
    if hours <= 0:
        raise ValueError("Passive 步长必须大于零")

    traces = []
    seen_ids = set()
    seen_states = set()

    with state.batch() as committed:
        for process in processes:
            process_id = process["id"]
            state_id = process["state_id"]
            if process_id in seen_ids:
                raise ValueError(f"重复的 Passive 过程 ID：{process_id}")
            if state_id in seen_states:
                raise ValueError(f"{state_id}: 同一状态配置了多个半衰期过程")
            seen_ids.add(process_id)
            seen_states.add(state_id)

            half_life = process["half_life"]
            if not half_life.get("source"):
                raise ValueError(f"{process_id}: 半衰期缺少来源说明")

            amount = state.read(state_id, read_from="batch_start")
            if amount < 0:
                raise ValueError(f"{process_id}: 衰减起点不能为负数")

            retained = retention_fraction(
                half_life["value"], half_life["unit"],
                elapsed=duration, elapsed_unit=time_unit,
            )
            remaining = amount * retained
            delta = remaining - amount
            state.add_delta(state_id, delta)

            traces.append({
                "step_id": f"passive/{process_id}",
                "state_id": state_id,
                "read_from": "batch_start",
                "formula": "remaining = amount * 2 ** (-elapsed / half_life)",
                "amount": amount,
                "state_unit": process["state_unit"],
                "half_life": dict(half_life),
                "elapsed": duration,
                "elapsed_unit": time_unit,
                "retained_fraction": retained,
                "delta": delta,
            })

    return {
        "tick": state.tick,
        "stage": "passive",
        "steps": traces,
        "committed": committed,
    }
