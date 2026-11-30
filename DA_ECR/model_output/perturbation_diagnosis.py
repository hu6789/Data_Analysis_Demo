"""对已提供的预测与观测进行分层数值核对。"""

import json
from math import isfinite
from pathlib import Path


def finite(value):
    return type(value) in (int, float) and isfinite(value)


def compare_reading(observation, prediction):
    result = {
        "observation_id": observation["id"],
        "layer": observation["layer"],
        "observation": observation,
        "prediction": prediction,
        "residual": None,
    }

    if prediction is None:
        result["status"] = "unobserved"
        result["reason"] = "missing_prediction"
        return result

    for key in ("context_id", "quantity", "unit", "window_s"):
        left = observation.get(key)
        right = prediction.get(key)

        if left is None or left != right:
            result["status"] = "incompatible"
            result["reason"] = key + "_mismatch"
            return result

    observed = observation.get("value")
    predicted = prediction.get("value")

    if not finite(observed) or not finite(predicted):
        result["status"] = "unobserved"
        result["reason"] = "missing_numeric_value"
        return result

    tolerance = observation["absolute_tolerance"]

    if not finite(tolerance) or tolerance < 0:
        raise ValueError("absolute_tolerance 必须为有限非负数")

    residual = observed - predicted

    result.update({
        "residual": residual,
        "absolute_error": abs(residual),
        "absolute_tolerance": tolerance,
        "status": (
            "consistent"
            if abs(residual) <= tolerance
            else "discrepancy"
        ),
    })

    return result


def diagnose(task):
    observations = task["observations"]
    if "trace_candidates" in task:
        from .trace_readings import prepare_trace_candidate

        candidates = [
            prepare_trace_candidate(candidate, observations)
            for candidate in task["trace_candidates"]
        ]
    else:
        candidates = task["candidates"]

    if len({o["id"] for o in observations}) != len(observations):
        raise ValueError("观测 ID 重复")

    if len({c["id"] for c in candidates}) != len(candidates):
        raise ValueError("候选 ID 重复")

    reports = []

    for candidate in candidates:
        readings = candidate["readings"]

        checks = [
            compare_reading(o, readings.get(o["id"]))
            for o in observations
        ]

        mismatches = [
            row["observation_id"]
            for row in checks
            if row["status"] == "discrepancy"
        ]

        gaps = [
            row["observation_id"]
            for row in checks
            if row["status"] in ("unobserved", "incompatible")
        ]

        if mismatches:
            status = "discrepancy"
        elif gaps or not checks:
            status = "underdetermined"
        else:
            status = "consistent"

        reports.append({
            "candidate_id": candidate["id"],
            "model_version": candidate["model_version"],
            "artifacts": candidate.get("artifacts", {}),
            "status": status,
            "mismatches": mismatches,
            "gaps": gaps,
            "checks": checks,
        })

    viable = [
        row["candidate_id"]
        for row in reports
        if row["status"] != "discrepancy"
    ]

    if not viable:
        status = "no_compatible_candidate"
    elif len(viable) > 1:
        status = "underdetermined"
    elif any(
        row["status"] == "consistent"
        for row in reports
        if row["candidate_id"] == viable[0]
    ):
        status = "distinguished_among_candidates"
    else:
        status = "underdetermined"

    return {
        "task_id": task["task_id"],
        "status": status,
        "viable_candidates": viable,
        "candidates": reports,
    }


def cli(task_path):
    task = json.loads(
        Path(task_path).read_text(encoding="utf-8")
    )

    print(json.dumps(
        diagnose(task),
        ensure_ascii=False,
        indent=2,
        allow_nan=False,
    ))
