"""核对既有抽象测试轨迹及文件来源。"""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def observation(name, layer, quantity, unit,
                value, window, selector):

    return {
        "id": name,
        "layer": layer,
        "context_id": "synthetic_test",
        "quantity": quantity,
        "unit": unit,
        "value": value,
        "window_s": window,
        "selector": selector,
        "absolute_tolerance": 1e-9,
        "source": "independent_teaching_expectation",
    }


def build_task(work, label, expected):
    z, g1, requested, actual, product = expected

    return {
        "task_id": "m2_trace_check_" + label,

        "observations": [
            observation(
                "Z", "node", "state_amount", "nM",
                z, [120, 120],
                {
                    "phase": "end_state",
                    "state_id": "Z",
                    "tick": 2,
                },
            ),
            observation(
                "G1", "gene", "gene_output",
                "initiations/(copy*min)",
                g1, [60, 120],
                {
                    "phase": "gene_output",
                    "gene_id": "G1",
                    "tick": 2,
                },
            ),
            observation(
                "request", "behavior",
                "requested_initiations", "initiations",
                requested, [60, 120],
                {
                    "phase": "behavior_total",
                    "field": "requested_initiations",
                    "tick": 2,
                },
            ),
            observation(
                "actual", "behavior",
                "actual_initiations", "initiations",
                actual, [60, 120],
                {
                    "phase": "behavior_total",
                    "field": "actual_initiations",
                    "tick": 2,
                },
            ),
            observation(
                "product", "end_state",
                "state_amount", "molecule",
                product, [120, 120],
                {
                    "phase": "end_state",
                    "state_id": "P_G1",
                    "tick": 2,
                },
            ),
        ],

        "trace_candidates": [{
            "id": label,
            "model_dir": str(work / label / "model"),
            "trace_path": str(work / (label + "_trace.json")),
        }],
    }


def run_case(folder, name, task):
    path = folder / (name + "_task.json")
    path.write_text(
        json.dumps(task, indent=2),
        encoding="utf-8",
    )

    output = subprocess.check_output([
        sys.executable,
        str(ROOT / "run.py"),
        "diagnose-perturbation",
        "--task", str(path),
    ], cwd=ROOT, text=True)

    report_path = folder / (name + "_report.json")
    report_path.write_text(output, encoding="utf-8")

    return json.loads(output)


def main():
    work = Path(sys.argv[1]).resolve()
    folder = Path(tempfile.mkdtemp(prefix="da_m3_trace_"))

    cases = {
        "control": (4, 4.4, 7.4, 1, 1.5 + 22/37),
        "disturbed": (2, 3.3, 5.3, 2, 1.25 + 66/53),
    }

    for label, expected in cases.items():
        task = build_task(work, label, expected)
        report = run_case(folder, label, task)

        candidate, = report["candidates"]

        assert candidate["status"] == "consistent"
        assert len(candidate["checks"]) == 5

        for row in candidate["checks"]:
            assert row["status"] == "consistent", row

            print(
                label,
                row["layer"],
                row["observation_id"],
                "预测 =", row["prediction"]["value"],
                "残差 =", row["residual"],
            )

        assert set(candidate["artifacts"]) == {
            "model", "cell", "trace"
        }

        for ref in candidate["artifacts"].values():
            assert len(ref["sha256"]) == 64

        print("通过：", label, "五项读数与文件来源。")

    task = build_task(work, "control", cases["control"])
    task["observations"][0]["window_s"] = [90, 90]

    report = run_case(folder, "wrong_time", task)
    check = report["candidates"][0]["checks"][0]

    assert check["status"] == "incompatible"
    assert check["reason"] == "window_s_mismatch"

    print("通过：相同数值但时间不匹配时保留缺口。")

    print("完整诊断目录：", folder)


if __name__ == "__main__":
    main()
