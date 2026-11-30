"""M2 抽象运行器多对象联合回归测试。"""

import json
import sys
import tempfile
from copy import deepcopy
from math import isclose
from pathlib import Path

ASSETS = Path(__file__).resolve().parent
ROOT = ASSETS.parent.parent
sys.path.insert(0, str(ROOT))

from check import load, write, cli
from history_update.update import save_evidence, link_evidence

UNIT = "initiations/(copy*min)"
SOURCE = "synthetic_runtime_test"


def extend_fixture(graph, cell, formulas):
    """为既有测试拓扑加入两个抽象输出及共享池。"""

    for gene_id, base, slope in (
        ("G1", 2, 0.25),
        ("G2", 1, 0.5),
    ):
        edge_id = "Z_to_" + gene_id
        behavior_id = "B_" + gene_id
        output_edge = gene_id + "_output"
        product = "P_" + gene_id

        graph["edges"].extend([
            {
                "id": edge_id,
                "kind": "node-gene",
                "source": "Z",
                "target": gene_id,
            },
            {
                "id": output_edge,
                "kind": "gene-behavior",
                "source": gene_id,
                "target": behavior_id,
            },
        ])

        graph["genes"].append({
            "id": gene_id,
            "requirements": [{
                "id": "current",
                "purpose": "dynamic_transcription",
                "input_edges": [edge_id],
            }],
        })

        formulas.append({
            "kind": "dynamic_gene_formula",
            "fields": {
                "object_id": gene_id,
                "context_id": cell["context_id"],
                "purpose": "dynamic_transcription",
                "bindings": [{
                    "edge_id": edge_id,
                    "node_id": "Z",
                    "role": "tf_effect",
                    "state_id": "Z",
                }],
            },
            "plan": {
                "gene_id": gene_id,
                "fixed_base": {
                    "value": base,
                    "gene_value_unit": UNIT,
                    "source": SOURCE,
                },
                "tf_effect": {
                    "gene_id": gene_id,
                    "formula_id": "linear_tf_fold",
                    "tf_state_id": "Z",
                    "tf_unit": "nM",
                    "reference": 0,
                    "slope": slope,
                    "valid_min": 0,
                    "valid_max": 10,
                    "gene_value_unit": UNIT,
                    "source": SOURCE,
                },
            },
        })

        graph.setdefault("behaviors", []).append({
            "id": behavior_id,
            "kind": "transcription_initiation",
            "input_edge": output_edge,
            "effects": [
                {
                    "state_id": "R",
                    "coefficient": -1,
                    "unit": "molecule",
                },
                {
                    "state_id": product,
                    "coefficient": 1,
                    "unit": "molecule",
                },
            ],
        })

        graph["passive"].append({
            "id": product + "_decay",
            "state_id": product,
            "state_unit": "molecule",
        })

        cell["selected_half_lives"][product + "_decay"] = {
            "value": 1,
            "unit": "min",
            "source": SOURCE,
        }

        cell["initial_states"][product] = {
            "value": 0,
            "unit": "molecule",
        }

        cell.setdefault("behavior_settings", {})[behavior_id] = {
            "gene_copies": 1,
            "tuning": {"factor": 1, "source": SOURCE},
        }

    cell["initial_states"]["R"] = {
        "value": 6,
        "unit": "molecule",
    }


def near(actual, expected, label):
    assert isclose(actual, expected, abs_tol=1e-9), (
        label, actual, expected
    )


def check_joint(trace, expected, evidence_ids):
    assert trace["executed_stages"] == [
        "node", "passive", "gene", "behavior"
    ]
    assert trace["unexecuted_gene_requirements"] == []
    assert len(trace["ticks"]) == 2

    for tick, wanted in zip(trace["ticks"], expected):
        index = tick["tick"]
        outputs = tick["gene"]["outputs"]
        details = {
            item["gene_id"]: item
            for item in tick["gene"]["genes"]
        }

        assert set(outputs) == {"G1", "G2"}

        for gene, value in wanted["gene"].items():
            near(outputs[gene]["value"], value, gene)
            assert outputs[gene]["unit"] == UNIT
            assert details[gene]["formula_evidence_id"] == (
                evidence_ids[gene]
            )

        steps = tick["behavior"]["steps"]

        requested = sum(
            item["requested_initiations"] for item in steps
        )
        actual = sum(
            item["actual_initiations"] for item in steps
        )

        near(requested, wanted["requested"], "request")
        near(actual, wanted["actual"], "actual")

        for state_id, value in wanted["state"].items():
            near(tick["end_state"][state_id], value, state_id)

        assert len(tick["batches"]) == 2
        for batch, name in zip(
            tick["batches"], ("step_1", "step_2")
        ):
            step, = batch["steps"]
            assert step["formula_evidence_id"] == evidence_ids[name]

        print(
            "通过：tick", index,
            "Gene =", outputs,
            "请求 =", requested,
            "实际 =", actual,
            "终态 =", tick["end_state"],
            flush=True,
        )

    assert trace["final_state"] == trace["ticks"][-1]["end_state"]


def main():
    work = Path(tempfile.mkdtemp(prefix="da_m2_joint_"))
    history = work / "history"
    history.mkdir()

    print("验收目录：", work, flush=True)

    graph = load(ASSETS / "graph.json")
    cell = load(ASSETS / "cell.json")
    formulas = load(ASSETS / "formulas.json")

    graph["graph_id"] = "m2_joint_runtime"
    cell["graph_id"] = graph["graph_id"]

    extend_fixture(graph, cell, formulas)

    evidence_ids = {}

    for record in formulas:
        eid, _ = save_evidence(record, history_dir=history)

        if record["kind"] == "reaction_formula":
            name = record["fields"]["reaction_id"]
        else:
            name = record["fields"]["object_id"]
            link_evidence(
                eid,
                object_kind="gene",
                object_id=name,
                history_dir=history,
            )

        evidence_ids[name] = eid

    for reaction in graph["reactions"]:
        reaction["formula_evidence_id"] = (
            evidence_ids[reaction["id"]]
        )

    graph_path = work / "graph.json"
    write(graph_path, graph)
    write(work / "formulas.json", formulas)

    disturbed = deepcopy(cell)
    disturbed["cell_id"] = "m2_disturbed"
    disturbed["initial_states"]["X"]["value"] = 4

    cases = [
        ("control", cell, [
            {
                "gene": {"G1": 3, "G2": 2},
                "requested": 5,
                "actual": 5,
                "state": {
                    "X": 4, "Y": 2, "Z": 2,
                    "P": 4, "R": 1,
                    "P_G1": 3, "P_G2": 2,
                },
            },
            {
                "gene": {"G1": 4, "G2": 3},
                "requested": 7,
                "actual": 1,
                "state": {
                    "X": 2, "Y": 2, "Z": 4,
                    "P": 2, "R": 0,
                    "P_G1": 1.5 + 4/7,
                    "P_G2": 1 + 3/7,
                },
            },
        ]),
        ("disturbed", disturbed, [
            {
                "gene": {"G1": 2.5, "G2": 1.5},
                "requested": 4,
                "actual": 4,
                "state": {
                    "X": 2, "Y": 1, "Z": 1,
                    "P": 4, "R": 2,
                    "P_G1": 2.5, "P_G2": 1.5,
                },
            },
            {
                "gene": {"G1": 3, "G2": 2},
                "requested": 5,
                "actual": 2,
                "state": {
                    "X": 1, "Y": 1, "Z": 2,
                    "P": 2, "R": 0,
                    "P_G1": 2.45,
                    "P_G2": 1.55,
                },
            },
        ]),
    ]

    for label, used_cell, expected in cases:
        print("\n验收条件：", label, flush=True)

        cell_path = work / (label + "_cell.json")
        run_dir = work / label
        trace_path = work / (label + "_trace.json")

        write(cell_path, used_cell)

        cli(
            "export", graph_path, cell_path,
            "--history-dir", history,
            "--run-dir", run_dir,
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
            "--output", trace_path,
        )

        check_joint(load(trace_path), expected, evidence_ids)

    print("通过：多阶段、多对象、共享资源及跨轮更新联合验收。")
    print("完整验收目录：", work)


if __name__ == "__main__":
    main()
