"""保存已有 M3 报告及其历史证据引用。"""

import hashlib
import json
from pathlib import Path

from .update import (
    read_evidence,
    save_evidence,
    link_evidence,
)


def verify_artifact(ref):
    path = Path(ref["path"])
    actual = hashlib.sha256(path.read_bytes()).hexdigest()

    if actual != ref["sha256"]:
        raise ValueError(f"文件指纹不一致：{path}")


def contrast_sources(report, history_dir):
    sources = set()
    objects = set()

    for row in report["observations"]:
        eid = row["evidence_id"]
        record = read_evidence(eid, history_dir=history_dir)

        if record["kind"] != "observation":
            raise ValueError(f"{eid}: 需要原始观测记录")

        if (
            record["fields"] != row["fields"]
            or record["value"] != row["value"]
        ):
            raise ValueError(f"{eid}: 报告与历史观测不一致")

        sources.add(eid)

        fields = record["fields"]
        objects.add(("gene", fields["object_id"]))
        objects.add(("node", fields["tf_id"]))

    for row in report["contrasts"]:
        for eid in row.get("evidence_ids", []):
            if eid not in sources:
                raise ValueError(f"{eid}: 对比引用不属于本报告")

    return sources, objects


def diagnosis_sources(report, history_dir):
    sources = set()
    objects = set()

    for candidate in report["candidates"]:
        for ref in candidate.get("artifacts", {}).values():
            verify_artifact(ref)

        for check in candidate["checks"]:
            observation = check["observation"]
            eid = observation.get("evidence_id")

            if not eid:
                raise ValueError(
                    f"{observation['id']}: 缺少历史观测编号"
                )

            record = read_evidence(
                eid, history_dir=history_dir
            )

            if record["kind"] != "observation":
                raise ValueError(f"{eid}: 需要原始观测")

            if record["value"] != observation["value"]:
                raise ValueError(f"{eid}: 观测数值不一致")

            fields = record["fields"]

            for key in (
                "context_id",
                "quantity",
                "unit",
                "window_s",
                "selector",
            ):
                if fields.get(key) != observation.get(key):
                    raise ValueError(
                        f"{eid}: {key} 与历史观测不一致"
                    )

            sources.add(eid)
            objects.add((
                fields["object_kind"],
                fields["object_id"],
            ))

    return sources, objects


def register_report(report, *, report_kind, history_dir):
    if report_kind == "contrasts":
        sources, objects = contrast_sources(
            report, history_dir
        )
    elif report_kind == "diagnosis":
        sources, objects = diagnosis_sources(
            report, history_dir
        )
    else:
        raise ValueError("未知报告类别")

    if not sources:
        raise ValueError("报告缺少历史观测引用")

    for kind, object_id in objects:
        if kind not in ("node", "passive", "gene", "behavior", "edge"):
            raise ValueError(f"未知对象类别：{kind}")

        if (
            not isinstance(object_id, str)
            or not object_id.strip()
            or object_id in (".", "..")
            or "/" in object_id
            or "\\" in object_id
        ):
            raise ValueError("无效对象编号")

    record = {
        "kind": "m3_report",
        "fields": {
            "task_id": report["task_id"],
            "report_kind": report_kind,
        },
        "sources": sorted(sources),
        "result": report,
    }

    evidence_id, created = save_evidence(
        record, history_dir=history_dir
    )

    links = []

    for kind, object_id in sorted(objects):
        link_evidence(
            evidence_id,
            object_kind=kind,
            object_id=object_id,
            history_dir=history_dir,
        )

        links.append({
            "object_kind": kind,
            "object_id": object_id,
        })

    return {
        "report_id": evidence_id,
        "created": created,
        "report_kind": report_kind,
        "source_count": len(sources),
        "sources": sorted(sources),
        "objects": links,
    }


def cli(report_path, report_kind, history_dir):
    report = json.loads(
        Path(report_path).read_text(encoding="utf-8")
    )

    result = register_report(
        report,
        report_kind=report_kind,
        history_dir=history_dir,
    )

    print(json.dumps(
        result,
        ensure_ascii=False,
        indent=2,
        allow_nan=False,
    ))
