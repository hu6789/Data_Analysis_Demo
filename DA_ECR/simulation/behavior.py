"""根据本轮 Gene 输出，形成转录起始请求。"""

from math import isfinite


def request_transcription(behavior, gene_trace, *, tick_seconds):
    """按本轮转录能力、基因拷贝数和步长计算请求量。"""
    behavior_id = behavior["id"]
    gene_id = behavior["gene_id"]
    copies = behavior["gene_copies"]
    if type(copies) is not int or copies < 0:
        raise ValueError(f"{behavior_id}: gene_copies 需要是非负整数")
    if type(tick_seconds) not in (int, float) or not isfinite(tick_seconds) or tick_seconds <= 0:
        raise ValueError(f"{behavior_id}: tick_seconds 需要是有限正数")

    output = gene_trace["outputs"].get(gene_id)
    if output is None:
        raise ValueError(f"{behavior_id}: 本轮缺少 {gene_id} 的 GeneValue")
    if output["unit"] != "initiations/(copy*min)":
        raise ValueError(f"{behavior_id}: 无法从 {output['unit']!r} 换算转录起始量")

    value = output["value"]
    if type(value) not in (int, float) or not isfinite(value) or value < 0:
        raise ValueError(f"{behavior_id}: GeneValue 需要是有限非负数")

    details = [item for item in gene_trace["genes"] if item["gene_id"] == gene_id]
    if len(details) != 1:
        raise ValueError(f"{behavior_id}: 本轮需要一份与 {gene_id} 对应的 Gene 计算详情")

    minutes = tick_seconds / 60
    requested = value * copies * minutes
    if not isfinite(requested):
        raise ValueError(f"{behavior_id}: 转录起始请求量超出数值范围")

    detail = details[0]
    return {
        "tick": gene_trace["tick"],
        "behavior_id": behavior_id,
        "gene_id": gene_id,
        "requirement_id": detail.get("requirement_id"),
        "gene_formula_evidence_id": detail.get("formula_evidence_id"),
        "formula": "requested_initiations = gene_value * gene_copies * elapsed_min",
        "gene_value": value,
        "gene_value_unit": output["unit"],
        "gene_copies": copies,
        "elapsed_min": minutes,
        "requested_initiations": requested,
        "unit": "initiations",
    }
