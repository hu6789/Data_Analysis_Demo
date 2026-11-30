"""将一次冻结基线 challenge 的提案、候选模型与运行结果一起发布。"""

import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .run_pair import run_frozen_mark_challenge


def _write_json(path, document):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as stream:
        json.dump(document, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


def _read_verified_cell(reference):
    raw = Path(reference["path"]).read_bytes()
    if hashlib.sha256(raw).hexdigest() != reference["sha256"]:
        raise ValueError("基线 cell 在运行核验后发生变化，无法保存这次候选快照")
    return json.loads(raw.decode("utf-8-sig"))


def _publish_report(output_dir, proposal, report):
    output_dir = Path(output_dir)
    if output_dir.exists() or output_dir.is_symlink():
        raise FileExistsError(f"challenge 目录已存在：{output_dir}")
    output_dir.parent.mkdir(parents=True, exist_ok=True)

    prepared = report["preparation"]
    summary = {
        "proposal_id": prepared["proposal_id"],
        "graph_id": prepared["graph_id"],
        "status": report["status"],
        "changes": prepared["changes"],
    }
    for key in (
        "edge_id", "gene_id", "requirement_id", "formula_evidence_ids",
        "target_site_status", "target_gaps", "mismatches",
        "matching_edge_ids", "unresolved_edge_ids",
    ):
        if key in prepared:
            summary[key] = prepared[key]
    if "run" in report:
        summary["differences"] = report["run"]["differences"]

    # 同一父目录内暂存，所有文件成功后一次发布。
    with TemporaryDirectory(dir=str(output_dir.parent)) as tmp:
        staged = Path(tmp) / "challenge"
        _write_json(staged / "proposal.json", proposal)
        _write_json(staged / "baseline.json", {
            "artifacts": report["baseline_artifacts"],
            "run_settings": report["run_settings"],
        })
        _write_json(staged / "result.json", summary)

        if "candidate_graph" in prepared:
            model_dir = staged / "candidate" / "model"
            cell = _read_verified_cell(report["baseline_artifacts"]["cell"])
            _write_json(model_dir / "graph.json", prepared["candidate_graph"])
            _write_json(model_dir / "cell.json", cell)
            _write_json(model_dir / "assembled.json", prepared["candidate_model"])

        if report["status"] == "ran":
            _write_json(staged / "candidate" / "trace.json",
                        report["run"]["traces"]["candidate"])

        if output_dir.exists() or output_dir.is_symlink():
            raise FileExistsError(f"challenge 目录已存在：{output_dir}")
        staged.rename(output_dir)

    return summary


def save_frozen_mark_challenge(model_dir, trace_path, proposal, *, history_dir, output_dir):
    """运行并保存一次 challenge，返回与 result.json 相同的摘要。"""
    output_dir = Path(output_dir)
    if output_dir.exists() or output_dir.is_symlink():
        raise FileExistsError(f"challenge 目录已存在：{output_dir}")
    report = run_frozen_mark_challenge(
        model_dir, trace_path, proposal, history_dir=history_dir
    )
    return _publish_report(output_dir, proposal, report)
