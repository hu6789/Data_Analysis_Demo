"""根据已解析的 graph 输入和 cell 背景，选择可供逐轮运行的 Gene 公式。"""

from copy import deepcopy

from .select_gene import list_evidence_ids, read_evidence


def _input_signature(bindings):
    """每条边对应一个实际来源；边在文件里的排列顺序不影响匹配。"""
    pairs = {}
    for binding in bindings:
        edge = binding["edge_id"]
        node = binding["node_id"]
        if not all(isinstance(v, str) and v.strip() for v in (edge, node)):
            raise ValueError("动态 Gene 输入需要明确的 edge_id 和 node_id")
        if edge in pairs:
            raise ValueError(f"动态 Gene 输入重复声明 edge {edge}")
        pairs[edge] = node
    return pairs


def _check_additive_bindings(gene_id, bindings, plan):
    """按 edge ID 对齐多个直接 TF 的绑定、公式项和实际读取状态。"""
    from math import isfinite

    def required_text(value, label):
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"{label} 需要非空文本")
        return value

    effect = plan["additive_tf_effect"]
    if not isinstance(effect, dict) or effect.get("gene_id") != gene_id:
        raise ValueError("additive_tf_effect 缺少当前 gene 的定义")
    if "tf_effect" in plan:
        raise ValueError("同一计划同时声明了单 B 和多 B 公式")
    if effect.get("combination_rule") != "additive_rate_changes":
        raise ValueError("多 B 公式缺少可识别的 additive_rate_changes 规则")
    required_text(effect.get("source"), "多 B 加和规则来源")
    reference_id = required_text(effect.get("base_reference_id"), "多 B 的参考定义")
    base_name = "base_mapping" if "base_mapping" in plan else "fixed_base"
    base = plan[base_name]
    rate_unit = "initiations/(copy*min)"
    if base.get("base_reference_id") != reference_id:
        raise ValueError("多 B 规则与 GeneBase 的参考定义不一致")
    if base.get("gene_value_unit") != rate_unit:
        raise ValueError("多 B 规则需要每拷贝每分钟的 GeneBase")

    by_edge = {}
    for binding in bindings:
        if binding["role"] != "tf_effect":
            continue
        edge = required_text(binding.get("edge_id"), "B 绑定的 edge_id")
        if edge in by_edge:
            raise ValueError(f"{edge}: 重复的 B 输入边绑定")
        by_edge[edge] = required_text(binding.get("state_id"), f"{edge} 的状态")

    terms = effect.get("terms")
    if not isinstance(terms, list) or len(terms) < 2:
        raise ValueError("多 B 公式需要至少两个直接作用项")
    seen = set()
    for term in terms:
        if not isinstance(term, dict):
            raise ValueError("多 B 公式项需要是对象")
        edge = required_text(term.get("edge_id"), "多 B 公式项的 edge_id")
        if edge in seen:
            raise ValueError(f"{edge}: 多 B 公式项重复")
        seen.add(edge)
        if edge not in by_edge:
            raise ValueError(f"{edge}: 公式项缺少对应的 B 输入边绑定")
        if term.get("state_id") != by_edge[edge]:
            raise ValueError(
                f"{edge}: 边绑定读取 {by_edge[edge]!r}，"
                f"公式项实际读取 {term.get('state_id')!r}"
            )
        unit = required_text(term.get("input_unit"), f"{edge} 的输入单位")
        if term.get("slope_input_unit") != unit or term.get("slope_output_unit") != rate_unit:
            raise ValueError(f"{edge}: 局部斜率的输入或输出单位不匹配")
        if term.get("base_reference_id") != reference_id:
            raise ValueError(f"{edge}: 局部斜率与 GeneBase 的参考定义不一致")
        required_text(term.get("source"), f"{edge} 的系数来源")
        for key in ("slope", "reference", "valid_min", "valid_max"):
            value = term.get(key)
            if type(value) not in (int, float) or not isfinite(value):
                raise ValueError(f"{edge}: {key} 需要有限数值")
        if not (term["valid_min"] < term["valid_max"]
                and term["valid_min"] <= term["reference"] <= term["valid_max"]):
            raise ValueError(f"{edge}: 参考输入或局部标定范围无效")

    missing = sorted(set(by_edge) - seen)
    if missing:
        raise ValueError(f"以下 B 输入边缺少公式项：{missing}")


def _check_plan(gene_id, bindings, plan):
    if plan.get("gene_id") != gene_id:
        raise ValueError("公式计划与记录的 gene_id 不一致")
    if ("base_mapping" in plan) == ("fixed_base" in plan):
        raise ValueError("公式计划需要选定一个 GeneBase 来源")

    role_fields = {
        "mark_write": "occupancy_state_id",
        "tf_effect": "tf_state_id",
    }
    additive = "additive_tf_effect" in plan
    if additive:
        _check_additive_bindings(gene_id, bindings, plan)
    bound_roles = set()
    for binding in bindings:
        role = binding["role"]
        if additive and role == "tf_effect":
            continue
        if role not in role_fields or role not in plan:
            raise ValueError(f"输入边 {binding['edge_id']} 的角色 {role} 没有对应执行步骤")
        if role in bound_roles:
            raise ValueError(f"角色 {role} 有多个输入，当前执行器需要显式组合公式")
        bound_roles.add(role)
        state_id = binding["state_id"]
        if not isinstance(state_id, str) or not state_id.strip():
            raise ValueError(f"{role} 缺少读取状态")
        if plan[role][role_fields[role]] != state_id:
            raise ValueError(f"{role} 的绑定状态与公式实际读取状态不同")

    for role in role_fields:
        if role in plan and role not in bound_roles:
            raise ValueError(f"{role} 缺少 graph 输入边绑定")

    for name in ("mark_write", "base_mapping", "tf_effect"):
        if name in plan and plan[name].get("gene_id") != gene_id:
            raise ValueError(f"{name} 指向了另一 gene")


def select_dynamic_gene_candidates(entry, *, context_id, history_dir, candidate_edge=None):
    """entry 使用 assemble_gene_section 已解析的 gene、edge 和源 node。"""
    if entry["purpose"] != "dynamic_transcription":
        raise ValueError(f"动态公式选择器收到其他用途：{entry['purpose']}")
    if not isinstance(context_id, str) or not context_id.strip():
        raise ValueError("动态 Gene 公式需要明确的 cell 背景")

    gene_id = entry["gene_id"]
    edges = entry["input_edges"]
    nodes = entry["input_nodes"]
    if len(edges) != len(nodes):
        raise ValueError(f"{gene_id}: 输入边与源 node 数量不同")
    expected = _input_signature(
        {"edge_id": edge, "node_id": node} for edge, node in zip(edges, nodes)
    )

    candidates = []
    readout_ids = []
    for evidence_id in list_evidence_ids(
        object_kind="gene", object_id=gene_id, history_dir=history_dir
    ):
        record = read_evidence(evidence_id, history_dir=history_dir)
        fields = record.get("fields", {})
        if fields.get("object_id") != gene_id or fields.get("context_id") != context_id:
            continue

        if record["kind"] == "candidate_prediction":
            pair = [fields.get("tf_a"), fields.get("tf_b")]
            if len(nodes) == 2 and None not in pair and sorted(pair) == sorted(nodes):
                readout_ids.append(evidence_id)
            continue

        if record["kind"] != "dynamic_gene_formula":
            continue
        if fields.get("purpose") != "dynamic_transcription":
            continue

        try:
            bindings = fields["bindings"]
            rebind = None
            if _input_signature(bindings) != expected:
                if candidate_edge is None:
                    continue
                from .gene_binding import rebind_mark_input
                match = rebind_mark_input(
                    record, candidate_edge=candidate_edge,
                    expected_inputs=expected, context_id=context_id,
                )
                if match["status"] != "rebound":
                    continue
                bindings = match["bindings"]
                rebind = match["rebind"]
            plan = record["plan"]
            _check_plan(gene_id, bindings, plan)
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError(f"动态公式记录 {evidence_id}：{error}") from error

        selected = {
            "evidence_id": evidence_id,
            "bindings": deepcopy(bindings),
            "plan": deepcopy(plan),
        }
        if rebind is not None:
            selected["rebind"] = rebind
        candidates.append(selected)

    if len(candidates) > 1:
        status = "multiple_candidates"
        reason = "同一背景和输入边有多份动态公式，需选定后才能运行"
    elif candidates:
        status = "matched"
        reason = "动态公式与 gene、背景及 graph 输入边匹配"
    else:
        status = "no_match"
        reason = (
            "同背景和 TF 组合有固定扰动预测，仍缺逐轮公式"
            if readout_ids else "未找到匹配的逐轮 Gene 公式"
        )
    return {
        "status": status,
        "reason": reason,
        "candidates": candidates,
        "related_readout_ids": readout_ids,
    }
