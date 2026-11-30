"""多对象实验观测的描述性配对与核对。"""

import json
from math import isfinite
from pathlib import Path

from history_update.update import (
    list_evidence_ids,
    read_evidence,
)


def collect_observations(task, history_dir):
    genes = [task["main_gene"]] + task["secondary_genes"]
    records = []

    for gene in genes:
        ids = list_evidence_ids(
            object_kind="gene",
            object_id=gene,
            history_dir=history_dir,
        )

        for eid in ids:
            record = read_evidence(
                eid, history_dir=history_dir
            )
            fields = record.get("fields", {})

            if record["kind"] != "observation":
                continue

            if fields.get("object_id") != gene:
                continue

            if task["source_directory"] not in Path(
                record.get("source_file", "")
            ).parts:
                continue

            if fields.get("quantity") != task["quantity"]:
                continue

            records.append({
                "evidence_id": eid,
                "value": record["value"],
                "fields": fields,
                "source_file": record.get("source_file"),
                "source_line": record.get("source_line"),
            })

    return records


def compare_pair(control, treated, unit):
    result = {
        "control_records": control,
        "treated_records": treated,
        "difference": None,
    }

    if len(control) != 1 or len(treated) != 1:
        result["status"] = "gap"
        result["reason"] = (
            "duplicate_observation"
            if len(control) > 1 or len(treated) > 1
            else "missing_observation"
        )
        return result

    a, b = control[0], treated[0]

    if any(
        row["fields"].get("unit") != unit
        for row in (a, b)
    ):
        result["status"] = "incompatible"
        result["reason"] = "unit_mismatch"
        return result

    scope_fields = (
        "object_id", "tf_id", "site",
        "context_id", "quantity", "time",
        "pair_id", "source",
    )

    for key in scope_fields:
        left = a["fields"].get(key)
        right = b["fields"].get(key)

        if not left or left != right:
            result["status"] = "incompatible"
            result["reason"] = "scope_mismatch"
            result["field"] = key
            return result

    before, after = a["value"], b["value"]

    if any(
        type(value) not in (int, float)
        or not isfinite(value)
        for value in (before, after)
    ):
        result["status"] = "gap"
        result["reason"] = "invalid_observation"
        return result

    result.update({
        "status": "compared",
        "control_value": before,
        "treated_value": after,
        "difference": after - before,
        "unit": unit,
        "evidence_ids": [
            a["evidence_id"], b["evidence_id"]
        ],
        "annotation": b["fields"].get(
            "comparison_annotation"
        ),
        "interpretation": "descriptive_observation_contrast",
    })

    return result


def build_contrast_report(task, history_dir):
    if task.get("mode") == "rna_replicates":
        from .rna_contrasts import build_rna_report
        return build_rna_report(task, history_dir)

    records = collect_observations(task, history_dir)

    genes = [task["main_gene"]] + task["secondary_genes"]
    tfs = [task["main_tf"]] + task["secondary_tfs"]

    contrasts = []

    for panel in task["panels"]:
        for gene in genes:
            for tf in tfs:

                def select(condition):
                    return [
                        row for row in records
                        if all(
                            row["fields"].get(key) == value
                            for key, value in {
                                "object_id": gene,
                                "tf_id": tf,
                                "panel": panel["panel"],
                                "context_id": panel["context_id"],
                                "condition_id": condition,
                                "perturbation_target":
                                    panel["perturbation_target"],
                            }.items()
                        )
                    ]

                result = compare_pair(
                    select(panel["control"]),
                    select(panel["treated"]),
                    task["unit"],
                )

                contrasts.append({
                    "panel": panel["panel"],
                    "context_id": panel["context_id"],
                    "perturbed_object":
                        panel["perturbation_target"],
                    "measured_tf": tf,
                    "gene_id": gene,
                    "quantity": task["quantity"],
                    **result,
                })

    return {
        "task_id": task["task_id"],
        "main_tf": task["main_tf"],
        "secondary_tfs": task["secondary_tfs"],
        "main_gene": task["main_gene"],
        "secondary_genes": task["secondary_genes"],
        "observation_count": len(records),
        "contrast_count": len(contrasts),
        "compared_count": sum(
            row["status"] == "compared"
            for row in contrasts
        ),
        "observations": records,
        "contrasts": contrasts,
    }


def cli(task_path, history_dir):
    task = json.loads(
        Path(task_path).read_text(encoding="utf-8")
    )

    report = build_contrast_report(task, history_dir)

    print(json.dumps(
        report,
        ensure_ascii=False,
        indent=2,
        allow_nan=False,
    ))
