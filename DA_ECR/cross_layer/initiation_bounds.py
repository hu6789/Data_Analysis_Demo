"""根据区间起始量观测，推导当前执行规则下的必要下界。"""

from math import fsum, isclose, isfinite

from simulation.compare_interval import compare_initiation_interval
from .behavior_limits import explain_behavior_limit


def _bound(simulated, minimum):
    reached = simulated >= minimum or isclose(simulated, minimum, rel_tol=1e-10)
    return {
        "simulated": simulated,
        "minimum_required": minimum,
        "meets_minimum": reached,
        "shortfall": 0.0 if reached else minimum - simulated,
    }


def infer_initiation_bounds(comparison, trace):
    """comparison 接收核对记录的 result；trace 使用该次运行的轨迹。"""
    result = {
        "observation_id": comparison["observation_id"],
        "graph_id": trace["graph_id"],
        "cell_id": trace["cell_id"],
    }

    def gap(reason):
        return {**result, "status": "gap", "reason": reason}

    if (comparison["graph_id"], comparison["cell_id"]) != (
        trace["graph_id"], trace["cell_id"]
    ):
        raise ValueError("核对结果与轨迹的 graph 或 cell 不一致")
    if comparison.get("quantity") != "initiations_during_interval":
        return gap("requires_initiation_interval")
    if comparison["status"] != "matched":
        return gap(comparison.get("reason", "comparison_not_matched"))

    behavior_id = comparison["behavior_id"]
    observed = comparison["observed"]
    result.update(behavior_id=behavior_id, observed=observed, unit="initiations")

    # 复查窗口与逐轮贡献，避免将一条核对结果接到另一条数值不同的轨迹上。
    observation = {
        "observation_id": comparison["observation_id"],
        "quantity": comparison["quantity"],
        "behavior_id": behavior_id,
        "unit": comparison["unit"],
        "value": observed,
        "start": comparison["start"],
        "end": comparison["end"],
        "time_unit": comparison["time_unit"],
    }
    checked = compare_initiation_interval(observation, trace)
    if (checked["status"] != "matched"
            or checked["contributions"] != comparison["contributions"]
            or checked["predicted"] != comparison["predicted"]):
        raise ValueError("核对结果的区间贡献与本次轨迹不一致")

    ticks_by_id = {tick["tick"]: tick for tick in trace["ticks"]}
    selected = [ticks_by_id[item["tick"]] for item in checked["contributions"]]
    explanations = [explain_behavior_limit(tick, behavior_id) for tick in selected]
    request_sum = fsum(item["tuned_initiations"] for item in explanations)

    result.update(
        status="inferred",
        start_s=checked["start_s"],
        end_s=checked["end_s"],
        predicted=checked["predicted"],
        residual=checked["residual"],
        request_bound=_bound(request_sum, observed),
        request_scope="sum_of_tuned_requests_in_window",
        tick_explanations=explanations,
        resource_bounds=[],
    )
    if len(selected) != 1:
        result["resource_scope"] = "per_tick_allocation_unresolved"
        return result

    tick = selected[0]
    batch = tick["behavior"]
    step, = [s for s in batch["steps"] if s["behavior_id"] == behavior_id]
    result["resource_scope"] = "behavior_batch_start"
    for write in step["requests"]:
        coefficient = write["coefficient"]
        if coefficient >= 0:
            continue

        state_id = write["state_id"]
        cost = -coefficient
        minimum = observed * cost
        if not isfinite(minimum):
            raise ValueError(f"{state_id}: 资源下界超出数值范围")

        # 请求为零时，分配器可能没有为这个状态生成 pool 条目。
        # 此时缺少批起点读数，仍可保留由执行系数推出的必要下界。
        pool = batch["pools"].get(state_id)
        bound = {
            "state_id": state_id,
            "unit": write["unit"],
            "cost_per_initiation": cost,
            "minimum_required": minimum,
            "tick": tick["tick"],
        }
        if pool is not None:
            bound.update(_bound(pool["available"], minimum))
        else:
            bound.update(simulated=None, meets_minimum=None, shortfall=None)

        bound["other_consumers_in_trace"] = [
            other["behavior_id"] for other in batch["steps"]
            if other["behavior_id"] != behavior_id and any(
                change["state_id"] == state_id and change["requested_delta"] < 0
                for change in other["changes"]
            )
        ]
        result["resource_bounds"].append(bound)

    return result
