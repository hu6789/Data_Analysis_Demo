"""对已有 RNA 观测进行分组和描述性统计。"""

from collections import Counter
from math import isfinite
from statistics import mean, stdev


def summarize_group(records):
    records = sorted(
        records,
        key=lambda r: (
            r["fields"].get("replicate_id", ""),
            r["evidence_id"],
        ),
    )

    result = {
        "records": records,
        "n": len(records),
        "mean": None,
        "sd": None,
        "issues": [],
    }

    if not records:
        result["issues"].append("missing_observations")
        return result

    replicate_ids = [
        r["fields"].get("replicate_id")
        for r in records
    ]

    if any(not rid for rid in replicate_ids):
        result["issues"].append("missing_replicate_id")
        return result

    duplicates = [
        rid for rid, count in Counter(replicate_ids).items()
        if count > 1
    ]

    if duplicates:
        result["issues"].append({
            "reason": "duplicate_replicate_id",
            "replicate_ids": sorted(duplicates),
        })
        return result

    values = [r["value"] for r in records]

    if any(
        type(value) not in (int, float)
        or not isfinite(value)
        for value in values
    ):
        result["issues"].append("invalid_numeric_value")
        return result

    result.update({
        "values": values,
        "replicate_ids": replicate_ids,
        "mean": mean(values),
        "sd": stdev(values) if len(values) > 1 else None,
        "quality_notes": sorted({
            r["fields"]["quality_note"]
            for r in records
            if r["fields"].get("quality_note")
        }),
    })

    return result


def compare_groups(control, treated, task):
    a = summarize_group(control)
    b = summarize_group(treated)

    result = {
        "control": a,
        "treated": b,
        "difference": None,
        "unit": task["unit"],
        "status": "gap",
        "evidence_ids": sorted({
            r["evidence_id"]
            for r in control + treated
        }),
        "comparison_method": "difference_of_group_means",
    }

    if a["issues"] or b["issues"]:
        result["reason"] = "group_observation_gap"
        return result

    if any(
        r["fields"].get("unit") != task["unit"]
        for r in control + treated
    ):
        result.update(
            status="incompatible",
            reason="unit_mismatch",
        )
        return result

    scope = {}

    for key in task["scope_fields"]:
        values = {
            r["fields"].get(key)
            for r in control + treated
        }

        if len(values) != 1 or None in values or "" in values:
            result.update(
                status="incompatible",
                reason="scope_mismatch",
                field=key,
            )
            return result

        scope[key] = next(iter(values))

    result.update({
        "status": "compared",
        "scope": scope,
        "difference": b["mean"] - a["mean"],
        "quality_notes": sorted(
            set(a["quality_notes"] + b["quality_notes"])
        ),
        "interpretation": "descriptive_RNA_response",
    })

    return result


def build_rna_report(task, history_dir):
    from .perturbation_contrasts import collect_observations

    records = collect_observations(task, history_dir)
    reports = []
    coverage = []
    used_ids = set()

    for comparison in task["comparisons"]:
        context_id = comparison["context_id"]
        context_records = [
            r for r in records
            if r["fields"].get("context_id") == context_id
        ]

        genes = sorted({
            r["fields"]["object_id"]
            for r in context_records
        })

        coverage.append({
            "comparison_id": comparison["id"],
            "context_id": context_id,
            "available_genes": genes,
        })

        for gene in genes:

            def select(condition):
                return [
                    r for r in context_records
                    if r["fields"].get("object_id") == gene
                    and r["fields"].get("condition_id") == condition
                    and r["fields"].get("tf_id") == task["main_tf"]
                ]

            control = select(comparison["control"])
            treated = select(comparison["treated"])

            result = compare_groups(
                control, treated, task
            )

            # 同一报告中的各个对比使用独立观测组。
            overlap = used_ids.intersection(result["evidence_ids"])

            if overlap:
                raise ValueError(
                    f"重复使用观测：{sorted(overlap)}"
                )

            used_ids.update(result["evidence_ids"])

            reports.append({
                "comparison_id": comparison["id"],
                "context_id": context_id,
                "gene_id": gene,
                "perturbed_object": task["main_tf"],
                "control_condition": comparison["control"],
                "treated_condition": comparison["treated"],
                "quantity": task["quantity"],
                **result,
            })

    return {
        "task_id": task["task_id"],
        "mode": "rna_replicates",
        "main_tf": task["main_tf"],
        "quantity": task["quantity"],
        "unit": task["unit"],
        "observation_count": len(records),
        "used_observation_count": len(used_ids),
        "contrast_count": len(reports),
        "compared_count": sum(
            row["status"] == "compared"
            for row in reports
        ),
        "coverage": coverage,
        "unassigned_evidence_ids": sorted({
            r["evidence_id"] for r in records
        } - used_ids),
        "observations": records,
        "contrasts": reports,
    }
