"""执行一个 tick 的 Gene 阶段，返回可供 Behavior 读取的本轮值。"""

from .gene import _number, evaluate_linear_tf_effect
from .gene_additive import evaluate_additive_rate_changes
from .gene_base import evaluate_mark_gene_base
from .gene_mark import stage_mark_write


class _GeneReadView:
    def __init__(self, state):
        self.state = state
        self.updated_marks = {}

    def read(self, state_id, *, read_from):
        if read_from == "batch_start" and state_id in self.updated_marks:
            return self.updated_marks[state_id]
        return self.state.read(state_id, read_from=read_from)


def _validate_plans(plans):
    seen_genes = set()
    seen_marks = set()

    for plan in plans:
        gene_id = plan["gene_id"]
        if gene_id in seen_genes:
            raise ValueError(f"{gene_id}: 同一 gene 出现两份执行计划")
        seen_genes.add(gene_id)

        if ("base_mapping" in plan) == ("fixed_base" in plan):
            raise ValueError(f"{gene_id}: 需要选定一个基础值来源")

        if "additive_tf_effect" in plan and "tf_effect" in plan:
            raise ValueError(f"{gene_id}: 需要在单 B 和多 B 即时公式之间选择一套")

        for name in ("mark_write", "base_mapping", "tf_effect", "additive_tf_effect"):
            if name in plan and plan[name]["gene_id"] != gene_id:
                raise ValueError(f"{gene_id}: {name} 指向了另一 gene")

        if "mark_write" in plan:
            mark_id = plan["mark_write"]["mark_state_id"]
            if mark_id in seen_marks:
                raise ValueError(f"{mark_id}: 同轮重复写入同一修饰，需要组合公式")
            seen_marks.add(mark_id)


def _fixed_base(gene_id, definition):
    value = _number(definition["value"], "fixed_base.value")
    unit = definition["gene_value_unit"]
    source = definition["source"]
    if value < 0:
        raise ValueError(f"{gene_id}: 固定 GeneBase 不能为负数")
    if not isinstance(unit, str) or not unit.strip():
        raise ValueError(f"{gene_id}: 固定 GeneBase 缺少单位")
    if not isinstance(source, str) or not source.strip():
        raise ValueError(f"{gene_id}: 固定 GeneBase 缺少来源")
    return {
        "gene_id": gene_id,
        "formula_id": "fixed_base",
        "gene_base": value,
        "gene_value_unit": unit,
        "source": source,
        "evidence_id": definition.get("evidence_id"),
    }


def _evaluate_additive(plan, base, view):
    gene_id = plan["gene_id"]
    effect = plan["additive_tf_effect"]
    units = plan.get("state_units")
    if not isinstance(units, dict):
        raise ValueError(f"{gene_id}: 多 B 缺少从 cell 冻结的 state_units")

    definition = plan["base_mapping"] if "base_mapping" in plan else plan["fixed_base"]
    current_base = {
        "value": base["gene_base"],
        "unit": base["gene_value_unit"],
        "source": base["source"],
        "base_reference_id": definition.get("base_reference_id"),
    }
    readings = {}
    for term in effect["terms"]:
        state_id = term["state_id"]
        if state_id not in units:
            raise ValueError(f"{gene_id}/{term['edge_id']}: cell 缺少 {state_id} 的单位")
        if state_id not in readings:
            readings[state_id] = {
                "value": view.read(state_id, read_from="batch_start"),
                "unit": units[state_id],
            }
    return evaluate_additive_rate_changes(effect, current_base, readings)


def run_gene_stage(plans, state, *, tick_seconds):
    """所有 A 写入先按批起点计算，再用更新后的修饰计算各 gene 的输出。"""
    _validate_plans(plans)
    view = _GeneReadView(state)
    writes = []
    traces = []
    outputs = {}

    with state.batch() as committed:
        for plan in plans:
            if "mark_write" in plan:
                write = stage_mark_write(plan["mark_write"], state, tick_seconds=tick_seconds)
                view.updated_marks[write["mark_state_id"]] = write["mark_before"] + write["delta"]
                writes.append(write)

        for plan in plans:
            gene_id = plan["gene_id"]
            if "base_mapping" in plan:
                base = evaluate_mark_gene_base(plan["base_mapping"], view)
            else:
                base = _fixed_base(gene_id, plan["fixed_base"])

            unit = base["gene_value_unit"]
            value = base["gene_base"]
            trace = {"gene_id": gene_id, "base": base}

            if "tf_effect" in plan:
                effect = plan["tf_effect"]
                if effect["gene_value_unit"] != unit:
                    raise ValueError(f"{gene_id}: GeneBase 与 B 类公式的输出单位不一致")
                current = evaluate_linear_tf_effect(effect, view, gene_base=value)
                value = current["gene_value"]
                trace["tf_effect"] = current
            elif "additive_tf_effect" in plan:
                current = _evaluate_additive(plan, base, view)
                value = current["value"]
                trace["additive_tf_effect"] = current

            outputs[gene_id] = {"value": value, "unit": unit}
            traces.append(trace)

    return {
        "tick": state.tick,
        "stage": "gene",
        "mark_writes": writes,
        "genes": traces,
        "outputs": outputs,
        "committed": committed,
    }
