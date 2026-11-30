"""由同背景、同位点的占位与修饰差值，提名待检验的 node-gene 边。"""

import hashlib
import json

from challenge.edge_proposal import assess_edge_proposal


def _stable_id(prefix, parts):
    raw = json.dumps(parts, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    return prefix + "_" + hashlib.sha256(raw).hexdigest()[:20]


def nominate_mark_edges(graph, evidence, *, requirement_id, occupancy_states):
    """occupancy_states 按 (源 node, 目标 gene, 位点) 映射到 cell 的占位状态。"""
    gene_id = evidence["gene_id"]
    context = evidence["context_id"]
    mark = evidence["mark_state_id"]
    graph_nodes = {node["id"] for node in graph["nodes"]}
    rows = []

    def classify(node, site, status, items, **extra):
        rows.append({
            "source": node,
            "target": gene_id,
            "target_site": site,
            "status": status,
            "evidence_ids": sorted({item["evidence_id"] for item in items}),
            **extra,
        })

    for node, items in sorted(evidence["by_source_node"].items()):
        local = [item for item in items if item["context_scope"] == "same_context"]
        site_items = [item for item in local if item["role"] in ("site_binding", "mark_contrast")]
        sites = sorted({item["target_site"] for item in site_items})

        if not sites:
            classify(node, None, "reference_only", items)
            continue

        for site in sites:
            scoped = [item for item in site_items if item["target_site"] == site]
            bindings = [item for item in scoped if item["role"] == "site_binding"]
            contrasts = [
                item for item in scoped
                if item["role"] == "mark_contrast"
                and item["mark_state_id"] == mark
                and item["perturbation"] == "depletion"
                and item["contrast_definition"] == "perturbed_minus_control"
                and item["unit"] == "fraction"
            ]

            if not bindings:
                classify(node, site, "missing_site_binding", scoped)
                continue
            if not contrasts:
                classify(node, site, "binding_only", scoped)
                continue

            support = bindings + contrasts
            negative = any(item["value"] < 0 for item in contrasts)
            positive = any(item["value"] > 0 for item in contrasts)
            zero = any(item["value"] == 0 for item in contrasts)
            if negative and (positive or zero):
                classify(node, site, "mixed_responses", support)
                continue
            if not negative:
                classify(node, site, "no_decrease_observed", support)
                continue

            if node not in graph_nodes:
                classify(node, site, "source_missing_from_graph", support)
                continue
            state_id = occupancy_states.get((node, gene_id, site))
            if not isinstance(state_id, str) or not state_id.strip():
                classify(node, site, "missing_occupancy_state", support)
                continue

            edge_id = _stable_id("edge", [
                "node-gene", "persistent_mark_write", node, gene_id, site, state_id, mark,
            ])
            ids = sorted({item["evidence_id"] for item in support})
            proposal = {
                "proposal_id": _stable_id("proposal", [
                    graph["graph_id"], requirement_id, context, edge_id, ids,
                ]),
                "graph_id": graph["graph_id"],
                "requirement_id": requirement_id,
                "context_id": context,
                "edge": {
                    "id": edge_id, "kind": "node-gene",
                    "subtype": "persistent_mark_write",
                    "source": node, "source_state": state_id,
                    "target": gene_id, "target_site": site, "mark_state_id": mark,
                },
                "evidence_ids": ids,
                "evidence_roles": {
                    "site_binding": sorted({item["evidence_id"] for item in bindings}),
                    "mark_contrast": sorted({item["evidence_id"] for item in contrasts}),
                },
                "rationale": (
                    f"在 {context} 中观察到 {node} 占据 {site}；"
                    f"耗减 {node} 后，该位点的 {mark} 比对照低。"
                ),
                "expected_change": f"先核对 {site} 的 {mark} 动态，再评价下游读数。",
            }
            assessment = assess_edge_proposal(graph, proposal)
            classify(
                node, site, assessment["status"], support,
                proposal=proposal, binding_role=assessment["binding_role"],
                matching_edge_ids=assessment["matching_edge_ids"],
                unresolved_edge_ids=assessment["unresolved_edge_ids"],
            )

    return {
        "graph_id": graph["graph_id"],
        "gene_id": gene_id,
        "context_id": context,
        "mark_state_id": mark,
        "candidates": rows,
        "evidence_issues": list(evidence["issues"]),
    }
