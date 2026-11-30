"""根据本轮 TF 状态计算单个 gene 的即时 B 类效应。"""

from math import isfinite


def _number(value, name):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError(f"{name} 必须是有限数值")
    return value


def evaluate_linear_tf_effect(effect, state, *, gene_base):
    """读取已提交的 TF 状态，返回本轮 GeneValue 和计算依据。

    调用方提供本轮有效的 gene_base。此函数只读取状态，
    算出的 gene_value 供后续 Behavior 使用。
    """
    gene_id = effect["gene_id"]
    state_id = effect["tf_state_id"]
    formula_id = effect["formula_id"]
    if formula_id != "linear_tf_fold":
        raise ValueError(f"{gene_id}: 未支持的即时调节公式 {formula_id}")

    source = effect.get("source")
    if not isinstance(source, str) or not source.strip():
        raise ValueError(f"{gene_id}: TF 调节公式缺少来源")

    base = _number(gene_base, "gene_base")
    if base < 0:
        raise ValueError(f"{gene_id}: gene_base 不能为负数")

    # x、reference 和有效区间使用同一 TF 状态单位，slope 使用其倒数单位。
    reference = _number(effect["reference"], "reference")
    slope = _number(effect["slope"], "slope")
    lower = _number(effect["valid_min"], "valid_min")
    upper = _number(effect["valid_max"], "valid_max")
    if not lower <= reference <= upper:
        raise ValueError(f"{gene_id}: 参考值必须落在公式有效区间内")

    value = _number(state.read(state_id, read_from="batch_start"), state_id)
    if not lower <= value <= upper:
        raise ValueError(
            f"{gene_id}: {state_id}={value} 超出公式有效区间 [{lower}, {upper}]"
        )

    fold = _number(1 + slope * (value - reference), "fold")
    if fold < 0:
        raise ValueError(f"{gene_id}: 所选公式在当前输入下给出负的调节倍数")
    gene_value = _number(base * fold, "gene_value")

    return {
        "gene_id": gene_id,
        "stage": "gene",
        "effect_class": "B",
        "formula_id": formula_id,
        "formula": "gene_value = gene_base * (1 + slope * (x - reference))",
        "source": source,
        "evidence_id": effect.get("evidence_id"),
        "tf_state_id": state_id,
        "tf_value": value,
        "tf_unit": effect["tf_unit"],
        "reference": reference,
        "slope_per_tf_unit": slope,
        "valid_range": [lower, upper],
        "gene_base": base,
        "fold": fold,
        "gene_value": gene_value,
        "gene_value_unit": effect["gene_value_unit"],
    }
