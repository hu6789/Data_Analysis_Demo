"""将一份已保存的 challenge 评价登记到目标 gene 和候选 edge 的历史。"""

import hashlib
import json
from pathlib import Path

from .update import link_evidence, read_evidence, save_evidence


def _read_artifact(path):
    raw = path.read_bytes()
    document = json.loads(raw.decode("utf-8-sig"))
    reference = {
        "path": str(path.resolve()),
        "sha256": hashlib.sha256(raw).hexdigest(),
    }
    return document, reference


def _object_id(value, label):
    if (not isinstance(value, str) or not value.strip()
            or value in (".", "..") or "/" in value or "\\" in value):
        raise ValueError(f"无效的 {label} 对象编号：{value!r}")
    return value


def register_challenge_evaluation(challenge_dir, *, history_dir, filename="evaluation.json"):
    """登记一份评价并补齐对象引用，返回历史编号及是否新增。"""
    folder = Path(challenge_dir)
    name = Path(filename)
    if (name.name != filename or name.suffix != ".json"
            or (name.stem != "evaluation" and not name.stem.startswith("evaluation_"))):
        raise ValueError("需要指定 challenge 目录中的 evaluation 报告")

    proposal, proposal_ref = _read_artifact(folder / "proposal.json")
    result, result_ref = _read_artifact(folder / "result.json")
    baseline, baseline_ref = _read_artifact(folder / "baseline.json")
    evaluation, evaluation_ref = _read_artifact(folder / filename)

    proposal_id = proposal["proposal_id"]
    graph_id = proposal["graph_id"]
    if any(doc["proposal_id"] != proposal_id or doc["graph_id"] != graph_id
           for doc in (result, evaluation)):
        raise ValueError("提案、运行结果和评价报告的 proposal_id 或 graph_id 不一致")
    if evaluation["run_status"] != result["status"]:
        raise ValueError("评价报告与运行结果的状态不一致")

    edge = proposal["edge"]
    if edge["kind"] != "node-gene":
        raise ValueError(f"当前登记入口尚未接入 {edge['kind']!r} challenge")
    edge_id = _object_id(edge["id"], "edge")
    gene_id = _object_id(edge["target"], "gene")
    if result.get("edge_id", edge_id) != edge_id or result.get("gene_id", gene_id) != gene_id:
        raise ValueError("运行结果与提案指定的候选 edge 或目标 gene 不一致")

    observation_ids = []
    for row in evaluation["observations"]:
        observation_id = row["observation_id"]
        observation = read_evidence(observation_id, history_dir=history_dir)
        if observation["kind"] != "observation":
            raise ValueError(f"{observation_id}: 评价行引用的来源需要是 observation")
        for side in ("baseline", "candidate"):
            side_result = row[side]
            # 候选尚未跑起来时，评价层只记录运行缺口。
            if side_result.get("observation_id", observation_id) != observation_id:
                raise ValueError(f"{observation_id}: {side} 核对引用了另一条观测")
        observation_ids.append(observation_id)

    proposal_sources = proposal.get("evidence_ids", [])
    sources = list(dict.fromkeys([*proposal_sources, *observation_ids]))
    for evidence_id in proposal_sources:
        read_evidence(evidence_id, history_dir=history_dir)

    record = {
        "kind": "challenge_evaluation",
        "fields": {
            "proposal_id": proposal_id,
            "graph_id": graph_id,
            "gene_id": gene_id,
            "edge_id": edge_id,
            "edge_subtype": edge["subtype"],
            "run_status": result["status"],
            "evaluation_file": filename,
        },
        "sources": sources,
        "proposal": proposal,
        "run_result": result,
        "baseline": baseline,
        "evaluation": evaluation,
        "artifacts": {
            "proposal": proposal_ref,
            "result": result_ref,
            "baseline": baseline_ref,
            "evaluation": evaluation_ref,
        },
    }
    evidence_id, created = save_evidence(record, history_dir=history_dir)
    for kind, object_id in (("gene", gene_id), ("edge", edge_id)):
        link_evidence(evidence_id, object_kind=kind, object_id=object_id,
                      history_dir=history_dir)
    return evidence_id, created
