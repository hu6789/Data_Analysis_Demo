from pathlib import Path

from shared.contracts import number, require
from shared.io import read_rows


def lookup(task):
    table = task["table"]
    columns = table["columns"]
    constants = table.get("constants", {})
    keys = ("gene", "mark", "background", "npe_bp", "relative_G4", "baseline", "source", "approximate")
    require(set(columns).isdisjoint(constants) and set(columns) | set(constants) == set(keys),
            "incomplete or overlapping calibration field mapping")
    index = {}
    for line, raw in read_rows(Path(table["file"]), columns.values()):
        row = dict(constants)
        row.update({k: raw[col] for k,col in columns.items()})
        require(all(str(row[k]).strip() for k in keys), f"empty calibration field at line {line}")
        key = (row["gene"], row["mark"], row["background"], number(row["npe_bp"]))
        require(key not in index, f"ambiguous calibration at line {line}")
        approx = str(row["approximate"]).lower()
        require(approx in ("true","false","approximate figure readout"), f"unknown approximation marker at line {line}")
        value = number(row["relative_G4"])
        require(value >= 0, "negative relative_G4")
        index[key] = dict(relative_G4=value, baseline=row["baseline"], source=row["source"],
                          approximate=approx != "false", value_kind=row["approximate"], line=line)
    trace = []
    for tick, state in enumerate(task["steps"]):
        key = (state["gene"], state["mark"], state["background"], number(state["npe_bp"]))
        result = index.get(key, dict(relative_G4=None, reason="uncalibrated_configuration"))
        trace.append(dict(tick=tick, inputs=state, table=table["file"], **result))
    return dict(task=task, trace=trace)
