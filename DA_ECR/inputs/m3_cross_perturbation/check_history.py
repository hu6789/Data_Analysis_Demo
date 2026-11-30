"""M3 报告历史登记验收。"""

import sys
import tempfile
from pathlib import Path

from check_trace import build_task, run_case

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from history_update.update import (
    save_evidence,
    read_evidence,
    list_evidence_ids,
)
from history_update.m3_reports import register_report


def main():
    model_root = Path(sys.argv[1]).resolve()

    folder = Path(tempfile.mkdtemp(
        prefix="da_m3_history_"
    ))
    history = folder / "history"
    history.mkdir()

    task = build_task(
        model_root,
        "control",
        (4, 4.4, 7.4, 1, 1.5 + 22/37),
    )

    owners = {
        "Z": ("node", "Z"),
        "G1": ("gene", "G1"),
        "request": ("behavior", "test_behavior"),
        "actual": ("behavior", "test_behavior"),
        "product": ("node", "P_G1"),
    }

    observation_ids = []

    for observation in task["observations"]:
        kind, name = owners[observation["id"]]

        record = {
            "kind": "observation",
            "source_file": "synthetic_expectations.json",
            "source_line": len(observation_ids) + 1,
            "fields": {
                "object_kind": kind,
                "object_id": name,
                **{
                    key: observation[key]
                    for key in (
                        "context_id",
                        "quantity",
                        "unit",
                        "window_s",
                        "selector",
                    )
                },
            },
            "value": observation["value"],
        }

        eid, _ = save_evidence(
            record, history_dir=history
        )

        observation["evidence_id"] = eid
        observation_ids.append(eid)

    report = run_case(
        folder, "historical_check", task
    )

    first = register_report(
        report,
        report_kind="diagnosis",
        history_dir=history,
    )

    assert first["created"]
    assert first["source_count"] == 5
    assert set(first["sources"]) == set(observation_ids)

    second = register_report(
        report,
        report_kind="diagnosis",
        history_dir=history,
    )

    assert second["report_id"] == first["report_id"]
    assert not second["created"]

    saved = read_evidence(
        first["report_id"],
        history_dir=history,
    )

    assert saved["result"] == report

    for kind, name in set(owners.values()):
        ids = list_evidence_ids(
            object_kind=kind,
            object_id=name,
            history_dir=history,
        )

        assert first["report_id"] in ids

    print("通过：5 条验收观测均可从报告追溯。")
    print("通过：同一报告关联多个对象。")
    print("通过：重复登记沿用原报告编号。")
    print("报告编号：", first["report_id"])
    print("验收目录：", folder)


if __name__ == "__main__":
    main()
