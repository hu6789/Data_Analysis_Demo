from pathlib import Path

from shared.contracts import require, validate_task
from shared.io import read_json
from m1_observations.methods.reported import read_reported
from .matching import select, PairingError
from .comparison import net_change, calibration

LIBRARY = Path(__file__).parent / "library"


def infer(bundle, task, library=LIBRARY):
    relation = read_json(library / "relations.json")[task["relation"]]
    formulas = read_json(library / "formulas.json")
    version = task["formula_version"]
    target = task["target"]
    require(relation["stage"] == formulas[version]["stage"] == target, "relation/formula mismatch")
    require(bundle["tick_seconds"] == task["tick_seconds"], "tick duration mismatch")
    require(len(task["conditions"]) == 1, "paired inference expects one condition")
    condition = task["conditions"][0]
    raw_params = task["parameters"][condition]
    params = dict(raw_params)
    references = {}
    for name, spec in raw_params.items():
        if spec["kind"] == "reported":
            ref = read_json(library / "references.json")[spec["id"]]
            require(ref["parameter"] == name, "reported parameter mismatch")
            params[name] = read_reported(ref, relation)
            references[name] = ref
    normalized = dict(task, parameters={condition: params})
    validate_task(normalized, set(task["allowed_tables"]))
    rows = [r for r in bundle["observations"]
            if r["source"]["table"] in task["allowed_tables"]
            and r["identity"]["condition"] == condition
            and r["identity"]["replicate"] == task["replicate"]
            and r["background"] == relation["background"]
            and all(r["objects"].get(k) == v for k,v in relation["objects"].items())]
    start, end = task["window_ticks"]
    require(end > start, "invalid inference window")
    specs = relation["inputs"]
    used = []
    report = dict(task=task, relation=relation, formula=formulas[version], references=references,
                  dataset_id=bundle["dataset_id"], source=bundle["source"], evidence=used)

    def take(name, time):
        row = select(rows, specs[name], time)
        used.append({"id": row["id"], "source": row["source"], "time": row["time"],
                     "quantity": row["quantity"], "value": row["value"], "identity": row["identity"]})
        return row

    try:
        state = take("state", {"point": start})
        if target == "E1":
            occupancy = take("occupancy", {"point": start})
            if occupancy["identity"]["sample"] != state["identity"]["sample"]:
                raise PairingError("occupancy and starting state require matched samples")
            result = net_change(occupancy, state, take("state", {"point": end}))
        elif target == "E3":
            rna = take("rna", {"start": start, "end": end})
            if rna["identity"]["sample"] != state["identity"]["sample"]:
                raise PairingError("starting state and RNA window require matched samples")
            result = calibration(state, rna, params)
            if result["window_mean_U"] is None:
                return dict(report, status="underdetermined", result=result)
        else:
            raise ValueError("unsupported target")
    except PairingError as exc:
        return dict(report, status="unmatched", reason=str(exc))
    return dict(report, status="estimated", result=result)
