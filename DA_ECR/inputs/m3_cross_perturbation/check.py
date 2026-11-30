"""抽象数值诊断与缺口处理验收。"""

import json
import subprocess
import sys
import tempfile
from copy import deepcopy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def reading(quantity, value):
    return {
        "context_id": "abstract_test",
        "quantity": quantity,
        "unit": "count",
        "window_s": [0, 60],
        "value": value,
    }


def observed(reading_id, layer, quantity, value):
    return {
        "id": reading_id,
        "layer": layer,
        "absolute_tolerance": 1e-9,
        **reading(quantity, value),
    }


def run_case(folder, name, task):
    path = folder / (name + ".json")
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

    report = json.loads(output)

    (folder / (name + "_report.json")).write_text(
        output, encoding="utf-8"
    )

    return report


def main():
    folder = Path(tempfile.mkdtemp(prefix="da_m3_diagnosis_"))

    task = {
        "task_id": "synthetic_diagnosis",
        "observations": [
            observed("end", "output", "actual_count", 2),
        ],
        "candidates": [
            {
                "id": "A",
                "model_version": "synthetic_A",
                "readings": {
                    "end": reading("actual_count", 2),
                    "request": reading("requested_count", 2),
                },
            },
            {
                "id": "B",
                "model_version": "synthetic_B",
                "readings": {
                    "end": reading("actual_count", 2),
                    "request": reading("requested_count", 6),
                },
            },
        ],
    }

    report = run_case(folder, "endpoint_only", task)

    assert report["status"] == "underdetermined"
    assert report["viable_candidates"] == ["A", "B"]

    print("通过：相同末端输出保留两个候选。")

    extended = deepcopy(task)
    extended["observations"].append(
        observed("request", "intermediate", "requested_count", 6)
    )

    report = run_case(folder, "with_intermediate", extended)

    assert report["status"] == "distinguished_among_candidates"
    assert report["viable_candidates"] == ["B"]

    a, b = report["candidates"]

    assert a["mismatches"] == ["request"]
    assert a["checks"][1]["residual"] == 4
    assert b["status"] == "consistent"

    print("通过：增加中间观测后，候选 A 出现残差 +4。")

    incomplete = deepcopy(extended)
    del incomplete["candidates"][0]["readings"]["request"]

    report = run_case(folder, "missing_reading", incomplete)

    assert report["status"] == "underdetermined"
    assert report["viable_candidates"] == ["A", "B"]

    print("通过：缺少候选读数时仍保留该候选。")

    wrong_unit = deepcopy(extended)
    wrong_unit["candidates"][0]["readings"]["request"]["unit"] = "ratio"

    report = run_case(folder, "incompatible_unit", wrong_unit)

    assert report["candidates"][0]["checks"][1]["status"] == "incompatible"

    print("通过：不同测量单位保留可比性缺口。")

    print("完整验收目录：", folder)


if __name__ == "__main__":
    main()
