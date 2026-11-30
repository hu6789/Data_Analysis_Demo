"""用历史中指定的两个成熟 mRNA 丰度和一个半衰期生成局部推断。"""

from history_update.update import read_evidence
from ..fitting.mrna import estimate_mrna_production
from ..time import convert_time


def _read_observation(evidence_id, quantity, history_dir):
    record = read_evidence(evidence_id, history_dir=history_dir)
    fields = record["fields"]
    if record["kind"] != "observation" or fields.get("quantity") != quantity:
        raise ValueError(f"{evidence_id}: 需要 {quantity} 观测")
    if record["value"] is None:
        raise ValueError(f"{evidence_id}: 该观测缺少数值")
    return record


def _shared_field(name, *records):
    """核对一组记录是否明确使用了同一个标识。"""
    values = [record["fields"].get(name) for record in records]
    if any(not isinstance(value, str) or not value.strip() for value in values):
        raise ValueError(f"用于比较的记录缺少 {name}")
    if len(set(values)) != 1:
        raise ValueError(f"用于比较的记录在 {name} 上不一致：{values}")
    return values[0]


def infer_from_history(start_id, end_id, half_life_id, *, history_dir):
    start = _read_observation(start_id, "mature_mrna_abundance", history_dir)
    end = _read_observation(end_id, "mature_mrna_abundance", history_dir)
    half_life = _read_observation(half_life_id, "mature_mrna_half_life", history_dir)

    fields = {
        name: _shared_field(name, start, end, half_life)
        for name in ("object_id", "context_id")
    }
    for name in ("series_id", "scale_id", "time_origin", "unit", "scale_type"):
        fields[name] = _shared_field(name, start, end)
    if fields["scale_type"] != "linear":
        raise ValueError("生成速率计算需要线性丰度尺度")

    first = start["fields"]
    last = end["fields"]
    start_h = convert_time(first.get("time"), first.get("time_unit"), "h")
    end_h = convert_time(last.get("time"), last.get("time_unit"), "h")
    estimate = estimate_mrna_production(
        start["value"], end["value"],
        elapsed=end_h - start_h, elapsed_unit="h",
        half_life=half_life["value"], half_life_unit=half_life["fields"].get("unit"),
        abundance_unit=fields["unit"],
    )
    return {
        "kind": "inference",
        "fields": {
            **fields,
            "quantity": estimate["quantity"],
            "unit": estimate["unit"],
            "start_h": start_h,
            "end_h": end_h,
        },
        "value": estimate["value"],
        "status": estimate["status"],
        "calculation": estimate,
        "sources": {
            "start_abundance": start_id,
            "end_abundance": end_id,
            "half_life": half_life_id,
        },
    }
