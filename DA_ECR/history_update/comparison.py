"""将历史观测与指定轨迹核对，并登记带来源的核对记录。"""

import hashlib
import json
from pathlib import Path

from simulation.compare_observation import compare_history_observation
from .update import read_evidence, save_evidence


def _read_json_artifact(path):
    """同一份字节既用于计算指纹，也用于解析，保证两者对应。"""
    path = Path(path).resolve()
    raw = path.read_bytes()
    document = json.loads(raw.decode("utf-8-sig"))
    reference = {
        "path": str(path),
        "sha256": hashlib.sha256(raw).hexdigest(),
    }
    return document, reference


def save_observation_comparison(observation_id, *, trace_path, cell_path, history_dir):
    """读回一条观测，登记 matched 或 gap 结果；返回记录编号及是否新增。"""
    observation = read_evidence(observation_id, history_dir=history_dir)
    trace, trace_ref = _read_json_artifact(trace_path)
    cell, cell_ref = _read_json_artifact(cell_path)

    result = compare_history_observation(observation_id, observation, trace, cell)
    record = {
        "kind": "observation_comparison",
        "fields": {
            "observation_id": observation_id,
            "graph_id": trace["graph_id"],
            "cell_id": trace["cell_id"],
            "quantity": result["quantity"],
            "status": result["status"],
        },
        "sources": [observation_id],
        "artifacts": {"trace": trace_ref, "cell": cell_ref},
        "result": result,
    }
    return save_evidence(record, history_dir=history_dir)
