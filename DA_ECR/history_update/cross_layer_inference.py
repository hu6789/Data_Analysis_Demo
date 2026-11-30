"""根据已登记的区间核对记录，反推起始量下界并写入对象历史。"""

import hashlib
import json
from pathlib import Path

from cross_layer.initiation_bounds import infer_initiation_bounds
from .update import link_evidence, read_evidence, save_evidence


def save_initiation_bounds(comparison_id, *, history_dir):
    """核验轨迹，登记下界或缺口，返回记录编号及是否新增。"""
    comparison = read_evidence(comparison_id, history_dir=history_dir)
    if comparison["kind"] != "observation_comparison":
        raise ValueError(f"{comparison_id}: 需要一条观测核对记录")

    result = comparison["result"]
    if result.get("quantity") != "initiations_during_interval":
        raise ValueError(f"{comparison_id}: 起始量反推需要区间起始量观测")

    observation_id = result["observation_id"]
    observation = read_evidence(observation_id, history_dir=history_dir)
    if observation["kind"] != "observation":
        raise ValueError(f"{observation_id}: 核对记录引用的来源应为观测")
    behavior_id = observation["fields"].get("behavior_id")
    if not isinstance(behavior_id, str) or not behavior_id.strip():
        raise ValueError(f"{observation_id}: 原观测缺少 behavior_id，无法归档")
    if behavior_id in (".", "..") or "/" in behavior_id or "\\" in behavior_id:
        raise ValueError(f"{observation_id}: 无效的 behavior_id")
    if "behavior_id" in result and result["behavior_id"] != behavior_id:
        raise ValueError(f"{comparison_id}: 核对记录与原观测指定的 Behavior 不一致")

    trace_ref = comparison["artifacts"]["trace"]
    path = Path(trace_ref["path"])
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != trace_ref["sha256"]:
        raise ValueError(f"{comparison_id}: 轨迹指纹不一致，请核对文件 {path}")
    trace = json.loads(raw.decode("utf-8-sig"))

    bounds = infer_initiation_bounds(result, trace)
    record = {
        "kind": "cross_layer_inference",
        "fields": {
            "method": "initiation_bounds",
            "status": bounds["status"],
            "behavior_id": behavior_id,
            "context_id": observation["fields"].get("context_id"),
            "graph_id": result["graph_id"],
            "cell_id": result["cell_id"],
        },
        "comparison_id": comparison_id,
        "observation_id": observation_id,
        "sources": [comparison_id, observation_id],
        "trace": trace_ref,
        "assumptions": [
            "观测值作为指定窗口内该 Behavior 的目标起始量。",
            "沿用冻结轨迹中的每次起始资源变化系数与批次分配规则。",
        ],
        "result": bounds,
    }
    evidence_id, created = save_evidence(record, history_dir=history_dir)
    # 重试时也检查对象引用，可补齐之前尚未建立的关联。
    link_evidence(evidence_id, object_kind="behavior", object_id=behavior_id,
                  history_dir=history_dir)
    return evidence_id, created
