"""按轨迹汇总两个二元状态的联合计数。"""

import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from history_update.update import list_evidence_ids, read_evidence


def summarize_state_pair(task, *, history_dir):
    states = ("00", "01", "10", "11")
    groups = defaultdict(lambda: defaultdict(list))
    selected = []

    for eid in list_evidence_ids(
        object_kind=task["object_kind"],
        object_id=task["object_id"],
        history_dir=history_dir,
    ):
        record = read_evidence(eid, history_dir=history_dir)
        if record["kind"] != "observation":
            continue

        fields = record["fields"]
        if any(fields.get(k) != v for k, v in task["filters"].items()):
            continue

        trace_id = fields[task["trace_field"]]
        window = (fields["window_start"], fields["window_end"])
        state = str(fields[task["first_state"]]) + str(fields[task["second_state"]])
        value = record["value"]

        if state not in states:
            raise ValueError(f"{eid}: 非二元状态 {state}")

        if type(value) not in (int, float):
            raise ValueError(f"{eid}: 计数必须是数值")

        if value < 0 or not float(value).is_integer():
            raise ValueError(f"{eid}: 计数必须是非负整数")

        groups[(trace_id, window)][state].append({
            "value": int(value),
            "evidence_id": eid,
        })
        selected.append(eid)

    rows = []
    pooled = dict.fromkeys(states, 0)
    differences = []
    directions = {"higher": 0, "equal": 0, "lower": 0}
    complete = 0

    for (trace_id, window), cells in sorted(groups.items()):
        counts = {}
        issues = []

        for state in states:
            items = cells[state]

            if len(items) == 1:
                counts[state] = items[0]["value"]
            else:
                counts[state] = None
                issues.append({
                    "state": state,
                    "reason": "missing" if not items else "duplicate",
                })

        row = {
            "trace_id": trace_id,
            "window": list(window),
            "counts": counts,
            "evidence": dict(cells),
            "p0": None,
            "p1": None,
            "difference": None,
            "issues": issues,
        }

        if issues:
            rows.append(row)
            continue

        complete += 1
        for state in states:
            pooled[state] += counts[state]

        d0 = counts["00"] + counts["01"]
        d1 = counts["10"] + counts["11"]

        p0 = Fraction(counts["01"], d0) if d0 else None
        p1 = Fraction(counts["11"], d1) if d1 else None

        row["p0"] = float(p0) if p0 is not None else None
        row["p1"] = float(p1) if p1 is not None else None

        if not d0:
            issues.append({"reason": "zero_denominator_p0"})
        if not d1:
            issues.append({"reason": "zero_denominator_p1"})

        if p0 is not None and p1 is not None:
            diff = p1 - p0
            differences.append(diff)
            row["difference"] = float(diff)

            direction = "higher" if diff > 0 else (
                "lower" if diff < 0 else "equal"
            )
            directions[direction] += 1
            row["direction"] = direction

        rows.append(row)

    d0 = pooled["00"] + pooled["01"]
    d1 = pooled["10"] + pooled["11"]

    return {
        "object_id": task["object_id"],
        "filters": task["filters"],
        "selected_count": len(selected),
        "evidence_ids": sorted(selected),
        "trace_count": len(rows),
        "complete_trace_count": complete,
        "paired_trace_count": len(differences),
        "equal_weight": {
            "directions": directions,
            "mean_difference": (
                float(sum(differences) / len(differences))
                if differences else None
            ),
        },
        "pooled_frames": {
            "counts": pooled,
            "p0": pooled["01"] / d0 if d0 else None,
            "p1": pooled["11"] / d1 if d1 else None,
        },
        "interpretation": "descriptive_conditional_state_association",
        "traces": rows,
    }


def cli(task_path, history_dir):
    task = json.loads(Path(task_path).read_text(encoding="utf-8"))
    result = summarize_state_pair(task, history_dir=history_dir)
    print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
