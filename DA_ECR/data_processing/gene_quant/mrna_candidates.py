"""给定一条半衰期记录，在同一基因的历史中寻找可比较的丰度区间。"""

from collections import defaultdict

from history_update.update import list_evidence_ids, read_evidence
from ..time import convert_time


SERIES_FIELDS = ("series_id", "scale_id", "time_origin", "unit")


def find_intervals(half_life_id, *, history_dir):
    half = read_evidence(half_life_id, history_dir=history_dir)
    fields = half["fields"]
    if half["kind"] != "observation" or fields.get("quantity") != "mature_mrna_half_life":
        raise ValueError("选材入口需要一条成熟 mRNA 半衰期观测")

    gene = fields.get("object_id")
    context = fields.get("context_id")
    if not all(isinstance(item, str) and item.strip() for item in (gene, context)):
        raise ValueError("半衰期记录缺少 object_id 或 context_id")

    groups = defaultdict(lambda: defaultdict(list))
    issues = []
    evidence_ids = list_evidence_ids(
        object_kind="gene", object_id=gene, history_dir=history_dir
    )
    for evidence_id in evidence_ids:
        record = read_evidence(evidence_id, history_dir=history_dir)
        if record["kind"] != "observation":
            continue
        obs = record["fields"]
        if (obs.get("quantity") != "mature_mrna_abundance"
                or obs.get("object_id") != gene
                or obs.get("context_id") != context):
            continue

        key = tuple(obs.get(name) for name in SERIES_FIELDS)
        if not all(isinstance(item, str) and item.strip() for item in key):
            issues.append({"evidence_id": evidence_id, "reason": "序列或标尺说明不完整"})
            continue
        if obs.get("scale_type") != "linear" or record.get("value") is None:
            issues.append({"evidence_id": evidence_id, "reason": "需要有数值的线性丰度"})
            continue
        try:
            time_h = convert_time(obs.get("time"), obs.get("time_unit"), "h")
        except ValueError as error:
            issues.append({"evidence_id": evidence_id, "reason": str(error)})
            continue
        groups[key][time_h].append(evidence_id)

    intervals = []
    for key, points in sorted(groups.items()):
        times = sorted(points)
        for time_h in times:
            if len(points[time_h]) > 1:
                issues.append({
                    "series": dict(zip(SERIES_FIELDS, key)),
                    "time_h": time_h,
                    "evidence_ids": points[time_h],
                    "reason": "同一时刻有多份丰度，需确认重复测量如何处理",
                })
        for start_h, end_h in zip(times, times[1:]):
            if len(points[start_h]) == 1 and len(points[end_h]) == 1:
                intervals.append({
                    "start_id": points[start_h][0],
                    "end_id": points[end_h][0],
                    "half_life_id": half_life_id,
                })

    return {"intervals": intervals, "issues": issues}
