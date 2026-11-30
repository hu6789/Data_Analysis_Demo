"""检查一条候选 node-gene 关系，返回供候选图组装使用的提案。"""

from copy import deepcopy


NODE_GENE_ROLES = {
    "persistent_mark_write": "mark_write",
    "instant_transcription_effect": "tf_effect",
}


def _text(item, key):
    value = item.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{key} 需要非空文本")
    return value


def _relation_match(existing, candidate):
    """比较生物学关系身份；旧边未记录的特征保留为未知。"""
    for key in ("kind", "source", "target"):
        if existing[key] != candidate[key]:
            return "different"

    unknown = False
    for key in ("subtype", "source_state", "target_site", "mark_state_id"):
        if key not in candidate:
            continue
        old_value = existing.get(key)
        if old_value is None or old_value == "":
            unknown = True
        elif old_value != candidate[key]:
            return "different"
    return "uncertain" if unknown else "same"


def assess_edge_proposal(graph, proposal):
    """核对提案与原 graph；不修改传入的 graph 或 proposal。"""
    proposal_id = _text(proposal, "proposal_id")
    if _text(proposal, "graph_id") != graph["graph_id"]:
        raise ValueError(f"{proposal_id}: 提案与原 graph_id 不一致")

    edge = proposal["edge"]
    for key in ("id", "kind", "subtype", "source", "target", "source_state", "target_site"):
        _text(edge, key)
    if edge["kind"] != "node-gene":
        raise ValueError(f"{proposal_id}: 当前提案处理器尚未接入 {edge['kind']!r}")
    role = NODE_GENE_ROLES.get(edge["subtype"])
    if role is None:
        raise ValueError(f"{proposal_id}: 未接入的 node-gene 二级标签 {edge['subtype']!r}")
    if role == "mark_write":
        _text(edge, "mark_state_id")

    if edge["source"] not in {node["id"] for node in graph["nodes"]}:
        raise ValueError(f"{proposal_id}: 原图缺少源 node {edge['source']}")
    gene = next((g for g in graph["genes"] if g["id"] == edge["target"]), None)
    if gene is None:
        raise ValueError(f"{proposal_id}: 原图缺少目标 gene {edge['target']}")

    requirement_id = _text(proposal, "requirement_id")
    requirement = next(
        (r for r in gene["requirements"] if r["id"] == requirement_id), None
    )
    if requirement is None or requirement["purpose"] != "dynamic_transcription":
        raise ValueError(f"{proposal_id}: 需要指定目标 gene 的一项动态转录需求")

    _text(proposal, "rationale")
    _text(proposal, "expected_change")
    evidence_ids = proposal["evidence_ids"]
    if not isinstance(evidence_ids, list) or any(
        not isinstance(item, str) or not item.strip() for item in evidence_ids
    ):
        raise ValueError(f"{proposal_id}: evidence_ids 需要是历史编号列表")

    same = []
    uncertain = []
    for existing in graph["edges"]:
        match = _relation_match(existing, edge)
        if existing["id"] == edge["id"] and match == "different":
            raise ValueError(f"{proposal_id}: 候选 edge ID {edge['id']} 已被另一条关系使用")
        if match == "same":
            same.append(existing["id"])
        elif match == "uncertain":
            uncertain.append(existing["id"])

    if same:
        status = "existing_relation"
    elif uncertain:
        status = "needs_review"
    else:
        status = "ready"

    return {
        "status": status,
        "proposal": deepcopy(proposal),
        "binding_role": role,
        "matching_edge_ids": same,
        "unresolved_edge_ids": uncertain,
    }
