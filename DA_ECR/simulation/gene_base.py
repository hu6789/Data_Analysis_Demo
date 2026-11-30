"""从本轮已提交的修饰状态，计算所选映射下的 GeneBase。"""

from .gene import _number


def evaluate_mark_gene_base(mapping, state):
    """在已打开的读取批次中计算 GeneBase，返回数值及其来源。"""
    gene_id = mapping["gene_id"]
    mark_id = mapping["mark_state_id"]
    if mapping["formula_id"] != "linear_mark_gene_base":
        raise ValueError(f"{gene_id}: 未支持的 GeneBase 公式 {mapping['formula_id']}")

    source = mapping.get("source")
    if not isinstance(source, str) or not source.strip():
        raise ValueError(f"{gene_id}: GeneBase 映射缺少来源")

    unit = mapping.get("gene_value_unit")
    if not isinstance(unit, str) or not unit.strip():
        raise ValueError(f"{gene_id}: GeneBase 缺少单位")

    reference = _number(mapping["reference_mark"], "reference_mark")
    lower = _number(mapping["valid_min"], "valid_min")
    upper = _number(mapping["valid_max"], "valid_max")
    if not 0 <= lower <= reference <= upper <= 1:
        raise ValueError(f"{gene_id}: 需要 0 ≤ 有效下限 ≤ 参考修饰比例 ≤ 有效上限 ≤ 1")

    base_ref = _number(mapping["base_at_reference"], "base_at_reference")
    slope = _number(mapping["slope"], "slope")
    if base_ref < 0:
        raise ValueError(f"{gene_id}: 参考基础值不能为负数")

    mark = _number(state.read(mark_id, read_from="batch_start"), mark_id)
    if not lower <= mark <= upper:
        raise ValueError(f"{gene_id}: {mark_id}={mark} 超出映射有效区间 [{lower}, {upper}]")

    base = _number(base_ref + slope * (mark - reference), "gene_base")
    if base < 0:
        raise ValueError(f"{gene_id}: 当前修饰比例对应的 GeneBase 为负数")

    return {
        "stage": "gene",
        "gene_id": gene_id,
        "formula_id": mapping["formula_id"],
        "formula": "gene_base = base_at_reference + slope * (mark - reference_mark)",
        "source": source,
        "evidence_id": mapping.get("evidence_id"),
        "mark_state_id": mark_id,
        "mark_value": mark,
        "reference_mark": reference,
        "base_at_reference": base_ref,
        "slope": slope,
        "valid_range": [lower, upper],
        "gene_base": base,
        "gene_value_unit": unit,
    }
