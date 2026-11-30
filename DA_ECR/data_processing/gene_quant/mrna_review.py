"""检查已有 mRNA 推断的来源区间是否仍被当前选材规则选中。"""

from history_update.update import read_evidence
from .mrna_candidates import find_intervals


def review_interval(inference_id, *, history_dir):
    """返回当前选材状态、原因，以及与旧区间端点相关的歧义。"""
    record = read_evidence(inference_id, history_dir=history_dir)
    if (
        record.get("kind") != "inference"
        or record.get("fields", {}).get("quantity")
        != "mature_mrna_constant_production_rate_estimate"
    ):
        raise ValueError(f"{inference_id}: 需要成熟 mRNA 区间生成速率推断")

    sources = record["sources"]
    start_id = sources["start_abundance"]
    end_id = sources["end_abundance"]
    half_id = sources["half_life"]

    selection = find_intervals(half_id, history_dir=history_dir)
    for interval in selection["intervals"]:
        if interval["start_id"] == start_id and interval["end_id"] == end_id:
            return {
                "inference_id": inference_id,
                "selection_status": "current",
                "reason": "原来的两个端点仍被选为相邻区间",
                "issues": [],
            }

    endpoints = {start_id, end_id}
    related_issues = []
    for issue in selection["issues"]:
        issue_ids = set(issue.get("evidence_ids", []))
        if issue.get("evidence_id"):
            issue_ids.add(issue["evidence_id"])
        if endpoints.intersection(issue_ids):
            related_issues.append(issue)

    if related_issues:
        reason = "原区间端点存在选材问题，请查看相关记录"
    else:
        reason = "原来的两个端点已不再被当前规则选为相邻区间"

    return {
        "inference_id": inference_id,
        "selection_status": "needs_review",
        "reason": reason,
        "issues": related_issues,
    }
