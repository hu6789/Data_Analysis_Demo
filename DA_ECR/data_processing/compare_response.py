"""按刺激时间窗核对两组 RNA 观测。计算层不访问历史。"""
import json
from decimal import Decimal, InvalidOperation
from math import isfinite
from pathlib import Path

SECONDS = {"s": 1, "sec": 1, "min": 60, "h": 3600, "d": 86400}


def numeric(value):
    try:
        n = Decimal(str(value))
    except InvalidOperation:
        raise ValueError("数值缺失或格式错误")
    if not n.is_finite():
        raise ValueError("非有限数值")
    return n


def sample_minute(fields, group):
    # 统一为相对刺激零点的分钟；自带单位的列名也是时间元数据。
    points = []
    for key, unit in (("time", fields.get("time_unit")),
                      ("time_value", fields.get("time_unit")),
                      ("time_min", "min"), ("time_minutes", "min"),
                      ("time_s", "s")):
        if fields.get(key) in (None, ""):
            continue
        if unit not in SECONDS:
            raise ValueError("时间单位缺失或不支持")
        points.append(numeric(fields[key]) * SECONDS[unit] / 60)
    if not points or len(set(points)) != 1:
        raise ValueError("采样时间缺失或时间字段不一致")
    origin = fields.get("time_origin") or fields.get("time_reference")
    if origin and origin not in group["accepted_time_origins"]:
        raise ValueError("记录的时间零点与任务不匹配：" + str(origin))
    return points[0] - numeric(group["stimulus_at_min"])


def endpoint(rows, minute):
    hits = [r for r in rows if r["minute"] == minute]
    if not hits:
        return {"status": "missing_observation", "ids": []}
    ids = [r["evidence_id"] for r in hits]
    if len(hits) > 1:
        return {"status": "multiple_records", "ids": ids}
    row = hits[0]
    return {"status": row["status"], "value": row["value"], "ids": ids}


def group_report(entries, task, label):
    group = task["groups"][label]
    start, end = task["window_min"]
    samples, gaps, excluded = [], [], []
    for entry in entries:
        rec = entry["record"]
        f = rec.get("fields", {})
        if (rec.get("kind") != "observation" or f.get("object_id") != task["gene"]
                or f.get("context_id") != group["context_id"]
                or f.get("quantity") != group["quantity"]):
            continue
        # TF 名称只用于核对实验背景。证据约束的对象仍是 RNA 读数。
        if f.get("tf_id") != task["tf"]:
            excluded.append({"evidence_id": entry["evidence_id"],
                             "reason": "tf_id_missing" if not f.get("tf_id") else "tf_id_mismatch",
                             "observed_tf_id": f.get("tf_id")})
            continue
        row = dict(evidence_id=entry["evidence_id"], fields=f, raw_value=rec.get("raw_value"),
                   value=rec.get("value"), source_file=rec.get("source_file"),
                   source_line=rec.get("source_line"))
        try:
            minute = sample_minute(f, group)
            row["minute"] = float(minute)
        except ValueError as exc:
            row["reason"] = str(exc)
            gaps.append(row)
            continue
        value = row["value"]
        if value is None:
            status = "missing_value"
        elif type(value) not in (float, int) or not isfinite(value) or value < 0:
            status = "invalid_RNA_value"
        elif not f.get("unit"):
            status = "missing_unit"
        else:
            status = "available"
        row.update(status=status, window_endpoint=(
            "start" if minute == start else "end" if minute == end else None))
        samples.append(row)
    samples.sort(key=lambda r: (r["minute"], r["evidence_id"]))
    left, right = endpoint(samples, start), endpoint(samples, end)
    times = sorted({r["minute"] for r in samples})
    units = {r["fields"].get("unit") for r in samples}
    scales = {r["fields"].get("scale_id") for r in samples if r["fields"].get("scale_id")}
    issues = []
    for side, point in (("start", left), ("end", right)):
        if point["status"] != "available":
            issues.append(side + ": " + point["status"])
    if len(units) > 1 or len(scales) > 1:
        issues.append("组内单位或标尺不一致")
    if gaps:
        issues.append("有同条件记录的时间无法定位")
    if left["status"] == "available" and left["value"] == 0:
        issues.append("zero_baseline")
    fold = None if issues else right["value"] / left["value"]
    usable = [r for r in samples if r["status"] == "available"]
    maximum = None
    if usable and len(units) == 1 and len(scales) <= 1:
        highest = max(r["value"] for r in usable)
        maximum = {"value": highest, "minutes": sorted({r["minute"] for r in usable
                                                       if r["value"] == highest})}
    return dict(design=group, samples=samples, excluded_context_records=excluded, time_gaps=gaps, sampled_minutes=times,
                start=left, end=right, fold=fold, issues=issues, sampled_maximum=maximum,
                peak_time="连续时间峰值未确定")


def compare_response(entries, task):
    """entries 含 evidence_id 和 record，可独立用于同格式的轨迹或实验记录。"""
    entries = list(entries)
    start, end = task["window_min"]
    if not isfinite(start) or not isfinite(end) or end <= start:
        raise ValueError("需要递增的有限时间窗")
    a, b = (group_report(entries, task, label) for label in ("A", "B"))
    ratio = required = shift = None
    if a["fold"] is not None and a["fold"] > 0:
        if b["fold"] is not None:
            ratio = b["fold"] / a["fold"]
        if b["end"]["status"] == "available" and all(
                issue == "zero_baseline" for issue in b["issues"]):
            required = b["end"]["value"] / a["fold"]
            shift = required - b["start"]["value"]
    scope = {
        "use": "cross_layer_RNA_response_check",
        "tf_role": "experimental_background",
        "observable": "within_study_RNA_endpoint_fold",
        "fold_unit": "dimensionless",
        "baseline_definition": "同研究、同条件的窗口起点 RNA 观测",
        "unresolved_components": ["persistent_mark", "GeneBase", "acute_TF_effects",
                                  "TF_interactions", "transcription_resources",
                                  "RNA_processing_and_turnover"],
        "identified_edge_parameters": [],
    }
    return {"interpretation": scope, "tf": task["tf"], "gene": task["gene"], "comparison": task["comparison"],
            "window_min": task["window_min"], "A": a, "B": b,
            "fold_ratio_B_over_A": ratio,
            "hypothetical_B_baseline": {"quantity": "RNA_window_start",
                                        "required": required, "shift": shift,
                                        "scale": b["design"]["scale"]},
            "GeneBase": "未标定", "per_unit_TF_effect": "未标定"}


def run_compare_response(task_path, history_dir):
    from history_update.update import list_evidence_ids, read_evidence
    task = json.loads(Path(task_path).read_text(encoding="utf-8-sig"))
    ids = list_evidence_ids(object_kind="gene", object_id=task["gene"], history_dir=history_dir)
    entries = ({"evidence_id": eid, "record": read_evidence(eid, history_dir=history_dir)}
               for eid in ids)
    report = compare_response(entries, task)
    def show(value, places):
        return "未定义" if value is None else format(value, "." + str(places) + "f")
    h = report["hypothetical_B_baseline"]
    report["摘要"] = {
        "A 组 RNA 窗口倍数": show(report["A"]["fold"], 2), "B 组 RNA 窗口倍数": show(report["B"]["fold"], 2),
        "RNA 响应倍数之比 B/A": show(report["fold_ratio_B_over_A"], 2),
        "假设 B 组 RNA 起点": show(h["required"], 3), "相对 B 组 RNA 起点的位移": show(h["shift"], 3)}
    print(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False))
