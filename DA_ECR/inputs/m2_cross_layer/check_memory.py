"""M2 抽象持久状态与多对象联合回归验收。"""

import sys
import tempfile
from copy import deepcopy
from math import log
from pathlib import Path

from check_joint import (
    ASSETS, ROOT, UNIT, SOURCE,
    load, write, cli, near, extend_fixture, check_joint,
)
from history_update.update import save_evidence, link_evidence


def add_memory_fixture(graph, cell, formulas):
    graph["nodes"].append({"id": "A"})
    graph["edges"].append({
        "id": "A_to_G1",
        "kind": "node-gene",
        "subtype": "persistent_mark_write",
        "source": "A",
        "source_state": "A.occ",
        "target": "G1",
        "target_site": "test_site",
        "mark_state_id": "M",
    })

    gene = next(g for g in graph["genes"] if g["id"] == "G1")
    gene["requirements"][0]["input_edges"].append("A_to_G1")

    cell["initial_states"]["A.occ"] = {
        "value": 1,
        "unit": "fraction",
    }
    cell["initial_states"]["M"] = {
        "value": 0.2,
        "unit": "fraction",
    }

    record = next(
        r for r in formulas
        if r["kind"] == "dynamic_gene_formula"
        and r["fields"]["object_id"] == "G1"
    )

    record["fields"]["bindings"].append({
        "edge_id": "A_to_G1",
        "node_id": "A",
        "role": "mark_write",
        "state_id": "A.occ",
        "target_site": "test_site",
    })

    plan = record["plan"]
    del plan["fixed_base"]

    plan["mark_write"] = {
        "gene_id": "G1",
        "formula_id": "first_order_mark_write",
        "mark_state_id": "M",
        "occupancy_state_id": "A.occ",
        "write_rate_per_s": log(2) / 60,
        "source": SOURCE,
    }

    plan["base_mapping"] = {
        "gene_id": "G1",
        "formula_id": "linear_mark_gene_base",
        "mark_state_id": "M",
        "reference_mark": 0,
        "base_at_reference": 1.4,
        "slope": 1,
        "valid_min": 0,
        "valid_max": 1,
        "gene_value_unit": UNIT,
        "source": SOURCE,
    }


def main():
    work = Path(tempfile.mkdtemp(prefix="da_m2_memory_"))
    history = work / "history"
    history.mkdir()

    graph = load(ASSETS / "graph.json")
    cell = load(ASSETS / "cell.json")
    formulas = load(ASSETS / "formulas.json")

    graph["graph_id"] = "m2_memory_runtime"
    cell["graph_id"] = graph["graph_id"]

    extend_fixture(graph, cell, formulas)
    add_memory_fixture(graph, cell, formulas)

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
        reaction["formula_evidence_id"] = evidence_ids[reaction["id"]]

    graph_path = work / "graph.json"
    write(graph_path, graph)
    write(work / "formulas.json", formulas)

    disturbed = deepcopy(cell)
    disturbed["cell_id"] = "m2_disturbed"
    disturbed["initial_states"]["X"]["value"] = 4

    expected = {
        "control": [
            {
                "gene": {"G1": 3, "G2": 2},
                "requested": 5,
                "actual": 5,
                "state": {
                    "X": 4, "Y": 2, "Z": 2,
                    "M": 0.6, "P": 4, "R": 1,
                    "P_G1": 3, "P_G2": 2,
                },
            },
            {
                "gene": {"G1": 4.4, "G2": 3},
                "requested": 7.4,
                "actual": 1,
                "state": {
                    "X": 2, "Y": 2, "Z": 4,
                    "M": 0.8, "P": 2, "R": 0,
                    "P_G1": 1.5 + 22/37,
                    "P_G2": 1 + 15/37,
                },
            },
        ],
        "disturbed": [
            {
                "gene": {"G1": 2.5, "G2": 1.5},
                "requested": 4,
                "actual": 4,
                "state": {
                    "X": 2, "Y": 1, "Z": 1,
                    "M": 0.6, "P": 4, "R": 2,
                    "P_G1": 2.5, "P_G2": 1.5,
                },
            },
            {
                "gene": {"G1": 3.3, "G2": 2},
                "requested": 5.3,
                "actual": 2,
                "state": {
                    "X": 1, "Y": 1, "Z": 2,
                    "M": 0.8, "P": 2, "R": 0,
                    "P_G1": 1.25 + 66/53,
                    "P_G2": 0.75 + 40/53,
                },
            },
        ],
    }

    print("验收目录：", work, flush=True)

    for label, used_cell in (
        ("control", cell),
        ("disturbed", disturbed),
    ):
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

        assembled = load(run_dir / "model" / "assembled.json")
        assert assembled["assembly_status"] == "assembled", (
            assembled["assembly_issues"]
        )

        cli(
            "simulate", run_dir,
            "--ticks", 2,
            "--duration", 1,
            "--time-unit", "min",
            "--output", trace_path,
        )

        trace = load(trace_path)
        check_joint(trace, expected[label], evidence_ids)

        for tick, expected_base in zip(trace["ticks"], (2, 2.2)):
            genes = {
                item["gene_id"]: item
                for item in tick["gene"]["genes"]
            }

            near(
                genes["G1"]["base"]["gene_base"],
                expected_base,
                "G1 base",
            )
            near(genes["G2"]["base"]["gene_base"], 1, "G2 base")

            print(
                "通过：tick", tick["tick"],
                "M =", tick["end_state"]["M"],
                "G1 base =", genes["G1"]["base"]["gene_base"],
                "G2 base =", genes["G2"]["base"]["gene_base"],
            )

    print("\n通过：持久状态继承与整图联合执行。")
    print("完整验收目录：", work)


if __name__ == "__main__":
    main()
