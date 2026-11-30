"""从一个 tick 的 Behavior 轨迹解释实际执行量及其资源限制。"""

from math import isclose


def _close(a, b):
    return isclose(a, b, rel_tol=1e-10, abs_tol=0.0)


def explain_behavior_limit(tick, behavior_id):
    """读取指定行为自己的消耗请求，以及它参与竞争的各资源池。"""
    batch = tick.get("behavior")
    if batch is None:
        return {"status": "gap", "reason": "behavior_stage_missing",
                "tick": tick["tick"], "behavior_id": behavior_id}

    matches = [step for step in batch["steps"] if step["behavior_id"] == behavior_id]
    if len(matches) != 1:
        reason = "behavior_missing" if not matches else "ambiguous_behavior"
        return {"status": "gap", "reason": reason,
                "tick": tick["tick"], "behavior_id": behavior_id}

    step = matches[0]
    tuned = step["tuned_initiations"]
    actual = step["actual_initiations"]
    fraction = step["allocation_fraction"]
    resources = []
    for change in step["changes"]:
        if change["requested_delta"] >= 0:
            continue
        state_id = change["state_id"]
        pool = batch["pools"][state_id]
        resources.append({
            "state_id": state_id,
            "unit": change["unit"],
            "behavior_demand": -change["requested_delta"],
            "batch_demand": pool["requested"],
            "available": pool["available"],
            "pool_fraction": pool["fraction"],
            "actual_consumption": -change["actual_delta"],
        })

    # 现行分配器取所有被消耗资源中的最小比例，同一行为的产物也按它缩放。
    expected_fraction = min((r["pool_fraction"] for r in resources), default=1.0)
    if not _close(fraction, expected_fraction) or not _close(actual, tuned * fraction):
        raise ValueError(f"tick {tick['tick']} / {behavior_id}: 轨迹中的分配量不一致")

    limiting = []
    if tuned == 0:
        limit = "zero_request"
    elif fraction < 1:
        limit = "resource_limited"
        limiting = [r["state_id"] for r in resources
                    if _close(r["pool_fraction"], fraction)]
    else:
        limiting = [r["state_id"] for r in resources
                    if _close(r["available"], r["batch_demand"])]
        limit = "joint_boundary" if limiting else "request_limited"

    return {
        "status": "explained",
        "tick": tick["tick"],
        "start_s": tick["start_s"],
        "end_s": tick["end_s"],
        "behavior_id": behavior_id,
        "step_id": step["step_id"],
        "gene_id": step["gene_id"],
        "gene_formula_evidence_id": step.get("gene_formula_evidence_id"),
        "requested_initiations": step["requested_initiations"],
        "transcription_factor": step["transcription_factor"],
        "tuned_initiations": tuned,
        "allocation_fraction": fraction,
        "actual_initiations": actual,
        "policy": batch["policy"],
        "limit": limit,
        "limiting_states": limiting,
        "resources": resources,
    }
