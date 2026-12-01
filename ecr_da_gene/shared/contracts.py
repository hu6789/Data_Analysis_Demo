"""Batch 01 validates input declarations and the mapped cells."""
import math
from pathlib import Path

from shared.io import read_json, read_rows


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(value):
    require(not isinstance(value, bool), "expected number")
    result = float(value)
    require(math.isfinite(result), "expected finite number")
    return result


def validate_task(task, available):
    require(number(task["tick_seconds"]) > 0, "tick_seconds must be positive")
    for key in ("target", "formula_version", "conditions", "allowed_tables"):
        require(bool(task[key]), f"missing {key}")
    require(set(task["allowed_tables"]) <= available, "unknown allowed table")
    for condition in task["conditions"]:
        params = task["parameters"][condition]
        for name, spec in params.items():
            kind = spec["kind"]
            fields = {"reference": {"value"}, "known": {"value"},
                      "shared_unknown": {"symbol"}, "unknown": set()}
            require(kind in fields, f"{name}: invalid parameter kind")
            require(set(spec) == fields[kind] | {"kind"}, f"{name}: invalid fields")
            if "value" in spec:
                number(spec["value"])
            if "symbol" in spec:
                require(isinstance(spec["symbol"], str) and spec["symbol"].strip(),
                        f"{name}: missing shared symbol")


def validate_table(folder, table):
    path = folder / table["file"]
    outputs = table["outputs"]
    ids = table["identity_columns"]
    require(all(ids.get(k) for k in ("sample", "condition", "replicate")), "missing identity mapping")
    columns = set(ids.values())
    for out in outputs:
        for key in ("quantity", "unit_or_scale", "normalization", "destinations"):
            require(bool(out[key]), f"{path}: missing {key}")
        values = out["columns"]
        roles = set(values)
        require(roles in ({"value"}, {"numerator", "denominator"}), "invalid value mapping")
        if "denominator" in roles:
            require(bool(out["denominator_definition"]), "missing denominator definition")
        clock = out["time"]
        require(set(clock) in ({"point"}, {"start", "end"}), "invalid time mapping")
        require(out["time_unit"] in ("s", "min", "h"), "unsupported time unit")
        columns.update(values.values())
        columns.update(clock.values())
    count = 0
    for line, row in read_rows(path, columns):
        count += 1
        try:
            require(all(row[col].strip() for col in ids.values()), "empty identity")
            for out in outputs:
                clock = {role: number(row[col]) for role, col in out["time"].items()}
                if "end" in clock:
                    require(clock["end"] > clock["start"], "empty or reversed window")
                mapping = out["columns"]
                cells = {k: number(row[c]) for k, c in mapping.items()
                         if row[c] not in ("", "NA")}
                if "denominator" in mapping:
                    require(all(v >= 0 and v.is_integer() for v in cells.values()), "invalid count")
                    if len(cells) == 2:
                        require(cells["numerator"] <= cells["denominator"], "count exceeds denominator")
                elif out["quantity"].endswith("_fraction") and cells:
                    require(0 <= cells["value"] <= 1, "fraction outside [0,1]")
        except ValueError as exc:
            raise ValueError(f"{path}:{line}: {exc}") from exc
    require(count and outputs, f"{path}: empty table or output definitions")
    return count


def validate(dataset_path, task_path):
    dataset = read_json(dataset_path)
    require(bool(dataset["dataset_id"]) and bool(dataset["source"]), "missing dataset identity")
    tables = dataset["tables"]
    names = [table["id"] for table in tables]
    require(names and len(names) == len(set(names)), "missing or duplicate table IDs")
    counts = {}
    for table in tables:
        require(all(table.get(k) for k in ("method", "objects", "background")), "missing table metadata")
        counts[table["id"]] = validate_table(Path(dataset_path).parent, table)
    validate_task(read_json(task_path), set(names))
    return counts
