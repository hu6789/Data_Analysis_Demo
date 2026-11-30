"""按明确的机制信息，将历史 A 类输入绑定到候选图的新 edge ID。"""

from copy import deepcopy


def rebind_mark_input(record, *, candidate_edge, expected_inputs, context_id):
    """expected_inputs 是目标动态需求的 {edge_id: source_node}。

    返回 status、原因或已重绑的 bindings。record 始终保留历史原貌。
    """
    def gap(reason):
        return {"status": "no_match", "reason": reason}

    edge = candidate_edge
    if edge.get("kind") != "node-gene" or edge.get("subtype") != "persistent_mark_write":
        return gap("unsupported_edge_subtype")
    required = ("id", "source", "target", "source_state", "target_site", "mark_state_id")
    if any(not isinstance(edge.get(k), str) or not edge[k].strip() for k in required):
        return gap("incomplete_candidate_edge")
    if not context_id or expected_inputs.get(edge["id"]) != edge["source"]:
        return gap("candidate_not_in_requirement")

    fields = record.get("fields", {})
    if (record.get("kind") != "dynamic_gene_formula"
            or fields.get("purpose") != "dynamic_transcription"
            or fields.get("object_id") != edge["target"]
            or fields.get("context_id") != context_id):
        return gap("formula_scope_mismatch")

    plan = record["plan"]
    writer = plan.get("mark_write", {})
    if (plan.get("gene_id") != edge["target"]
            or writer.get("gene_id") != edge["target"]
            or writer.get("formula_id") != "first_order_mark_write"):
        return gap("writer_mismatch")
    if writer.get("occupancy_state_id") != edge["source_state"]:
        return gap("occupancy_state_mismatch")
    if writer.get("mark_state_id") != edge["mark_state_id"]:
        return gap("mark_state_mismatch")

    bindings = fields["bindings"]
    writers = [b for b in bindings if b.get("role") == "mark_write"]
    if len(writers) != 1:
        return gap("requires_one_writer_binding")
    old = writers[0]
    old_id = old.get("edge_id")
    if not isinstance(old_id, str) or not old_id.strip():
        return gap("missing_historical_edge_id")
    if old.get("node_id") != edge["source"] or old.get("state_id") != edge["source_state"]:
        return gap("writer_binding_mismatch")
    if not old.get("target_site"):
        return gap("historical_site_unspecified")
    if old["target_site"] != edge["target_site"]:
        return gap("target_site_mismatch")

    other_expected = {key: value for key, value in expected_inputs.items() if key != edge["id"]}
    others = [b for b in bindings if b is not old]
    other_actual = {b["edge_id"]: b["node_id"] for b in others}
    if (len(other_actual) != len(others) or other_actual != other_expected
            or old_id in other_actual):
        return gap("other_inputs_mismatch")

    if old_id == edge["id"]:
        return {"status": "exact", "bindings": deepcopy(bindings)}

    rebound = deepcopy(bindings)
    for binding in rebound:
        if binding["edge_id"] == old_id:
            binding["edge_id"] = edge["id"]
    return {
        "status": "rebound",
        "bindings": rebound,
        "rebind": {
            "historical_edge_id": old_id,
            "graph_edge_id": edge["id"],
            "role": "mark_write",
            "target_site": edge["target_site"],
        },
    }
