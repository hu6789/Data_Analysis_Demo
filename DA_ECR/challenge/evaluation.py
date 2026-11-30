"""用同一组观测并排核对已保存的原图和候选图轨迹。"""

import hashlib
import json
from pathlib import Path

from simulation.compare_observation import compare_history_observation


OBSERVATION_ROLES = {"used_for_proposal", "additional_readout", "held_out"}


def _load(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def _load_reference(reference):
    path = Path(reference["path"])
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != reference["sha256"]:
        raise ValueError(f"基线文件指纹不一致：{path}")
    return json.loads(raw.decode("utf-8-sig"))


def _time_axis(trace):
    return [(tick["tick"], tick["start_s"], tick["end_s"]) for tick in trace["ticks"]]


def evaluate_challenge(challenge_dir, observations):
    """observations 每项包含 observation_id、role 和原始历史 record。"""
    folder = Path(challenge_dir)
    summary = _load(folder / "result.json")
    baseline = _load(folder / "baseline.json")
    references = baseline["artifacts"]
    base_trace = _load_reference(references["trace"])
    cell = _load_reference(references["cell"])

    candidate_trace = None
    if summary["status"] == "ran":
        candidate_cell = _load(folder / "candidate/model/cell.json")
        candidate_trace = _load(folder / "candidate/trace.json")
        if candidate_cell != cell:
            raise ValueError("原图与候选的冻结 cell 内容不同")
        if _time_axis(candidate_trace) != _time_axis(base_trace):
            raise ValueError("原图与候选轨迹的 tick 时间轴不同")

    rows = []
    seen = set()
    for item in observations:
        observation_id = item["observation_id"]
        role = item["role"]
        if role not in OBSERVATION_ROLES:
            raise ValueError(f"{observation_id}: 未知观测用途 {role!r}")
        if observation_id in seen:
            raise ValueError(f"{observation_id}: 同一观测在本次评价中重复出现")
        seen.add(observation_id)

        record = item["record"]
        original = compare_history_observation(observation_id, record, base_trace, cell)
        if candidate_trace is None:
            candidate = {"status": "gap", "reason": summary["status"]}
        else:
            candidate = compare_history_observation(observation_id, record, candidate_trace, cell)

        row = {
            "observation_id": observation_id,
            "role": role,
            "baseline": original,
            "candidate": candidate,
        }
        if original["status"] == candidate["status"] == "matched":
            reduction = abs(original["residual"]) - abs(candidate["residual"])
            row["absolute_error_reduction"] = reduction
            row["unit"] = original["unit"]
        rows.append(row)

    return {
        "proposal_id": summary["proposal_id"],
        "graph_id": summary["graph_id"],
        "run_status": summary["status"],
        "observations": rows,
    }


def save_challenge_evaluation(challenge_dir, selection, *, history_dir,
                              filename="evaluation.json"):
    """按真实观测编号评价；完整生成后发布到 challenge 目录。"""
    import os
    from tempfile import NamedTemporaryFile

    from history_update.update import read_evidence

    folder = Path(challenge_dir)
    # 评价文件只占用 evaluation 命名空间，避免误用 result.json 等运行材料名。
    name = Path(filename)
    if (name.name != filename or name.suffix != ".json"
            or (name.stem != "evaluation" and not name.stem.startswith("evaluation_"))):
        raise ValueError("评价文件名请使用 evaluation.json 或 evaluation_名称.json")
    output = folder / filename

    observations = []
    for item in selection:
        evidence_id = item["observation_id"]
        record = read_evidence(evidence_id, history_dir=history_dir)
        if record["kind"] != "observation":
            raise ValueError(f"{evidence_id}: 成对评价需要 observation 历史记录")
        observations.append({
            "observation_id": evidence_id,
            "role": item["role"],
            "record": record,
        })

    report = evaluate_challenge(folder, observations)
    payload = json.dumps(
        report, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False
    ).encode("utf-8") + b"\n"

    # 临时文件与正式文件同目录。硬链接只在目标名空闲时发布完整文件。
    with NamedTemporaryFile(dir=str(folder), prefix=".evaluation-", delete=False) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(payload)
            stream.flush()
            try:
                os.link(temporary, output)
                created = True
            except FileExistsError:
                if output.read_bytes() != payload:
                    raise FileExistsError(
                        f"{output} 已有不同评价，请指定新的 evaluation_名称.json"
                    ) from None
                created = False
        finally:
            temporary.unlink(missing_ok=True)

    return {"path": str(output), "created": created, "report": report}
