"""M2 第一阶段：连续状态计算与跨轮继承验收。"""

import json
import subprocess
import sys
import tempfile
from copy import deepcopy
from math import isclose
from pathlib import Path

ASSETS = Path(__file__).resolve().parent
ROOT = ASSETS.parent.parent
sys.path.insert(0, str(ROOT))

from history_update.update import save_evidence


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path, data):
    path.write_text(
        json.dumps(data, ensure_ascii=False, indent=2),
        encoding="utf-8"
    )


def cli(*args):
    subprocess.run(
        [sys.executable, str(ROOT / "run.py"), *map(str, args)],
        cwd=ROOT,
        check=True
    )


def check_trace(trace, expected, evidence_ids):
    assert trace["executed_stages"] == ["node", "passive"]
    assert trace["tick_seconds"] == 60
    assert len(trace["ticks"]) == len(expected)

    for i, (tick, values) in enumerate(
        zip(trace["ticks"], expected), 1
    ):
        assert tick["tick"] == i
        assert tick["start_s"] == (i - 1) * 60
        assert tick["end_s"] == i * 60

        for name, value in values.items():
            actual = tick["end_state"][name]
            assert isclose(actual, value, abs_tol=1e-10), (
                i, name, actual, value
            )

        assert len(tick["batches"]) == 2

        for batch, reaction_id in zip(
            tick["batches"], ("step_1", "step_2")
        ):
            step, = batch["steps"]

            assert step["formula_evidence_id"] == (
                evidence_ids[reaction_id]
            )

        assert isclose(
            sum(tick["end_state"][name] for name in ("X", "Y", "Z")),
            sum(trace["initial_state"][name] for name in ("X", "Y", "Z"))
        )

        print("通过：tick", i, tick["end_state"])

    assert trace["final_state"] == trace["ticks"][-1]["end_state"]


def main():
    work = Path(tempfile.mkdtemp(prefix="da_m2_cross_layer_"))
    history = work / "history"
    history.mkdir()
    print("验收目录：", work, flush=True)

    graph = load(ASSETS / "graph.json")
    cell = load(ASSETS / "cell.json")
    formulas = load(ASSETS / "formulas.json")

    evidence_ids = {}

    for record in formulas:
        evidence_id, _ = save_evidence(
            record, history_dir=history
        )
        reaction_id = record["fields"]["reaction_id"]
        evidence_ids[reaction_id] = evidence_id

    for reaction in graph["reactions"]:
        reaction["formula_evidence_id"] = evidence_ids[reaction["id"]]

    graph_path = work / "graph.json"
    write(graph_path, graph)

    disturbed = deepcopy(cell)
    disturbed["cell_id"] = "m2_disturbed"
    disturbed["initial_states"]["X"]["value"] = 4

    cases = [
        ("control", cell, [
            {"X": 4, "Y": 2, "Z": 2, "P": 4},
            {"X": 2, "Y": 2, "Z": 4, "P": 2},
        ]),
        ("disturbed", disturbed, [
            {"X": 2, "Y": 1, "Z": 1, "P": 4},
            {"X": 1, "Y": 1, "Z": 2, "P": 2},
        ])
    ]

    for label, initial, expected in cases:
        print("\n验收条件：", label, flush=True)

        cell_path = work / (label + "_cell.json")
        run_dir = work / label
        trace_path = work / (label + "_trace.json")

        write(cell_path, initial)

        cli(
            "export", graph_path, cell_path,
            "--history-dir", history,
            "--run-dir", run_dir
        )

        model = load(run_dir / "model" / "assembled.json")
        assert model["assembly_status"] == "assembled", (
            model["assembly_issues"]
        )

        cli(
            "simulate", run_dir,
            "--ticks", 2,
            "--duration", 1,
            "--time-unit", "min",
            "--output", trace_path
        )

        check_trace(load(trace_path), expected, evidence_ids)

    print("\n通过：两条件连续执行、状态继承、数值守恒及公式追溯。")
    print("完整验收目录：", work)


if __name__ == "__main__":
    main()
