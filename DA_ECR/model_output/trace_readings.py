"""读取已经保存的运行轨迹，用于数值核对。"""

import hashlib
import json
from pathlib import Path


def load_artifact(path):
    path = Path(path).resolve()
    content = path.read_bytes()

    return json.loads(content), {
        "path": str(path),
        "sha256": hashlib.sha256(content).hexdigest(),
    }


def read_trace_value(trace, cell, selector):
    ticks = [
        tick for tick in trace["ticks"]
        if tick["tick"] == selector["tick"]
    ]

    if len(ticks) != 1:
        return None

    tick = ticks[0]
    phase = selector["phase"]

    if phase == "end_state":
        state_id = selector["state_id"]
        state = cell["initial_states"].get(state_id)

        if state is None:
            return None

        if state_id not in tick["end_state"]:
            return None

        return {
            "value": tick["end_state"][state_id],
            "unit": state["unit"],
            "quantity": "state_amount",
            "window_s": [tick["end_s"], tick["end_s"]],
        }

    if phase == "gene_output":
        gene = tick.get("gene", {}).get(
            "outputs", {}
        ).get(selector["gene_id"])

        if gene is None:
            return None

        return {
            "value": gene["value"],
            "unit": gene["unit"],
            "quantity": "gene_output",
            "window_s": [tick["start_s"], tick["end_s"]],
        }

    if phase == "behavior_total":
        field = selector["field"]

        if field not in (
            "requested_initiations",
            "actual_initiations",
        ):
            raise ValueError("未知 Behavior 读数类型")

        steps = tick.get("behavior", {}).get("steps")

        if not steps or any(field not in s for s in steps):
            return None

        return {
            "value": sum(s[field] for s in steps),
            "unit": "initiations",
            "quantity": field,
            "window_s": [tick["start_s"], tick["end_s"]],
        }

    raise ValueError(f"未知轨迹阶段：{phase}")


def prepare_trace_candidate(candidate, observations):
    model_dir = Path(candidate["model_dir"])

    model, model_ref = load_artifact(
        model_dir / "assembled.json"
    )
    cell, cell_ref = load_artifact(
        model_dir / "cell.json"
    )
    trace, trace_ref = load_artifact(
        candidate["trace_path"]
    )

    for key in ("graph_id", "cell_id"):
        if not (
            model[key] == cell[key] == trace[key]
        ):
            raise ValueError(f"{key}: 模型与轨迹身份不一致")

    if model.get("context_id") != cell.get("context_id"):
        raise ValueError("模型与 cell 背景不一致")

    readings = {}

    for observation in observations:
        selector = observation["selector"]
        result = read_trace_value(trace, cell, selector)

        if result is None:
            continue

        result.update({
            "context_id": cell["context_id"],
            "selector": selector,
            "trace_sha256": trace_ref["sha256"],
        })

        readings[observation["id"]] = result

    return {
        "id": candidate["id"],
        "model_version": model_ref["sha256"],
        "readings": readings,
        "artifacts": {
            "model": model_ref,
            "cell": cell_ref,
            "trace": trace_ref,
        },
    }
