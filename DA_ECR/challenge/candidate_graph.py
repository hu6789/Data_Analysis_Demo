"""根据单条 edge 提案构造候选 graph，并记录结构改动。"""

from copy import deepcopy

from .edge_proposal import assess_edge_proposal


def build_candidate_graph(graph, proposal):
    """对当前 graph 核验提案，仅为 ready 的关系构造候选图。"""
    assessment = assess_edge_proposal(graph, proposal)
    result = {
        "status": assessment["status"],
        "proposal_id": proposal["proposal_id"],
        "graph_id": graph["graph_id"],
        "binding_role": assessment["binding_role"],
        "matching_edge_ids": assessment["matching_edge_ids"],
        "unresolved_edge_ids": assessment["unresolved_edge_ids"],
        "changes": [],
    }
    if assessment["status"] != "ready":
        return result

    edge = assessment["proposal"]["edge"]
    candidate = deepcopy(graph)
    gene = next(item for item in candidate["genes"] if item["id"] == edge["target"])
    requirement = next(
        item for item in gene["requirements"] if item["id"] == proposal["requirement_id"]
    )
    inputs = requirement["input_edges"]
    if not isinstance(inputs, list) or not all(isinstance(item, str) for item in inputs):
        raise ValueError(f"{gene['id']}/{requirement['id']}: input_edges 需要是 edge ID 列表")
    if len(inputs) != len(set(inputs)):
        raise ValueError(f"{gene['id']}/{requirement['id']}: 原有输入边重复")
    if edge["id"] in inputs:
        raise ValueError(
            f"{gene['id']}/{requirement['id']}: 原需求已引用候选 ID {edge['id']}，"
            "但原图没有对应的完整边定义"
        )

    before = list(inputs)
    candidate["edges"].append(deepcopy(edge))
    inputs.append(edge["id"])
    result.update(
        candidate_graph=candidate,
        changes=[
            {"operation": "add_edge", "edge_id": edge["id"]},
            {
                "operation": "append_requirement_input",
                "gene_id": gene["id"],
                "requirement_id": requirement["id"],
                "before": before,
                "after": list(inputs),
            },
        ],
    )
    return result
