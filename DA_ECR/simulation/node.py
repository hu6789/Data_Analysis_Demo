"""计算一条 Node 反应在当前时间步请求的状态变化。"""

from math import isfinite

from data_processing.time import convert_time
from .formulas import evaluate_formula


def propose_reaction(step, reaction, state, *, duration, time_unit):
    """读取本批状态并计算变化请求；状态提交由批次调用方负责。"""
    step_id = step["step_id"]
    if (step["reaction_id"] != reaction["reaction_id"]
            or step["formula_evidence_id"] != reaction["formula_evidence_id"]):
        raise ValueError(f"{step_id}: 执行步骤与冻结反应不匹配")
    if step["binding_status"] != "inputs_bound" or reaction["status"] != "inputs_bound":
        raise ValueError(f"{step_id}: 反应输入尚未配齐")
    if step["output_kind"] != "rate" or step["output_unit"] != reaction["rate_unit"]:
        raise ValueError(f"{step_id}: 计划与反应的通量定义不一致")

    # 例：nM/s 配 nM 状态，molecule/min 配 molecule 状态。
    amount_unit, sep, rate_time_unit = reaction["rate_unit"].rpartition("/")
    if not sep or not amount_unit:
        raise ValueError(f"{step_id}: 通量单位需要写明数量单位和时间单位")
    elapsed = convert_time(duration, time_unit, rate_time_unit)
    if elapsed <= 0:
        raise ValueError(f"{step_id}: 模拟步长必须大于零")

    inputs = {name: item["value"] for name, item in reaction["parameters"].items()}
    for symbol, read in step["reads"].items():
        inputs[symbol] = state.read(read["state_id"], read_from=read["read_from"])

    evaluation = evaluate_formula(reaction["rate_expression"], inputs)
    extent = evaluation["value"] * elapsed
    if not isfinite(extent):
        raise ValueError(f"{step_id}: 本步净反应量超出数值范围")

    requests = []
    for write in step["writes"]:
        symbol = write["symbol"]
        binding = reaction["states"][symbol]
        if binding["state_id"] != write["state_id"]:
            raise ValueError(f"{step_id}: {symbol} 的写入目标不一致")
        if binding["initial"]["unit"] != amount_unit:
            raise ValueError(f"{step_id}: {symbol} 的状态单位与通量数量单位不一致")
        delta = write["coefficient"] * extent
        if not isfinite(delta):
            raise ValueError(f"{step_id}: {symbol} 的请求变化超出数值范围")
        requests.append({**write, "delta": delta, "unit": amount_unit})

    return {
        "tick": state.tick,
        "step_id": step_id,
        "formula_evidence_id": step["formula_evidence_id"],
        "reads": step["reads"],
        "evaluation": evaluation,
        "rate_unit": reaction["rate_unit"],
        "elapsed": elapsed,
        "elapsed_unit": rate_time_unit,
        "extent": extent,
        "extent_unit": amount_unit,
        "requests": requests,
    }


def settle_node_requests(proposals, state):
    """按批起点的可用底物同比例限流，返回实际变化；调用方统一提交。"""
    from math import fsum

    proposals = list(proposals)
    demands = {}
    seen_steps = set()

    for proposal in proposals:
        step_id = proposal["step_id"]
        if step_id in seen_steps:
            raise ValueError(f"同一批出现重复步骤：{step_id}")
        seen_steps.add(step_id)

        for request in proposal["requests"]:
            delta = request["delta"]
            if not isfinite(delta):
                raise ValueError(f"{step_id}: 请求变化必须是有限数值")
            if delta < 0:
                state_id = request["state_id"]
                demands.setdefault(state_id, []).append(-delta)

    pools = {}
    for state_id, amounts in demands.items():
        available = state.read(state_id, read_from="batch_start")
        if available < 0:
            raise ValueError(f"{state_id}: 批起点的可用底物为负数")
        requested = fsum(amounts)
        pools[state_id] = {
            "available": available,
            "requested": requested,
            "fraction": available / requested if requested > available else 1.0,
        }

    steps = []
    contributions = {}
    for proposal in proposals:
        consumed = {
            item["state_id"] for item in proposal["requests"] if item["delta"] < 0
        }
        fraction = min((pools[name]["fraction"] for name in consumed), default=1.0)

        changes = []
        for item in proposal["requests"]:
            state_id = item["state_id"]
            actual = item["delta"] * fraction
            changes.append({
                "state_id": state_id,
                "unit": item["unit"],
                "requested_delta": item["delta"],
                "actual_delta": actual,
            })
            contributions.setdefault(state_id, []).append(actual)

        steps.append({
            "step_id": proposal["step_id"],
            "fraction": fraction,
            "changes": changes,
        })

    return {
        "policy": "proportional_to_requested_consumption",
        "pools": pools,
        "steps": steps,
        "deltas": {name: fsum(values) for name, values in contributions.items()},
    }


def run_node_batch(batch, reactions_by_id, state, *, duration, time_unit):
    """按冻结计划执行一个 Node 批次，返回逐反应 trace 和整批提交结果。"""
    if batch["commit"] != "after_batch":
        raise ValueError(f"Node 第 {batch['batch']} 批：未知提交方式 {batch['commit']!r}")

    with state.batch() as committed:
        proposals = []
        for step in batch["steps"]:
            reaction_id = step["reaction_id"]
            if reaction_id not in reactions_by_id:
                raise ValueError(f"{step['step_id']}: 快照缺少反应 {reaction_id}")

            reaction = reactions_by_id[reaction_id]
            proposal = propose_reaction(
                step, reaction, state, duration=duration, time_unit=time_unit
            )
            proposals.append(proposal)

        settled = settle_node_requests(proposals, state)
        for state_id, delta in settled["deltas"].items():
            state.add_delta(state_id, delta)

    # 到这里整批已经成功提交。按 step_id 把公式计算和实际结算对应起来。
    allocations = {item["step_id"]: item for item in settled["steps"]}
    trace = []
    for proposal in proposals:
        allocation = allocations[proposal["step_id"]]
        trace.append({
            **proposal,
            "allocation_fraction": allocation["fraction"],
            "actual_extent": proposal["extent"] * allocation["fraction"],
            "changes": allocation["changes"],
        })

    return {
        "tick": state.tick,
        "stage": "node",
        "batch": batch["batch"],
        "policy": settled["policy"],
        "pools": settled["pools"],
        "steps": trace,
        "committed": committed,
    }
