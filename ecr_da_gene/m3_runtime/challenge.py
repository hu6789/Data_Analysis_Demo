from shared.contracts import number, require
from m2_inference.history import load
from .window_replay import replay


def challenge(folder, versions, config, bundle):
    inputs = config["inputs"]
    require(config["transfer"] == "resource_only", "unsupported transfer assumption")
    prediction = replay(folder, versions, inputs)
    expected = prediction["window_total"]
    require(expected is not None, "unresolved prediction")
    matches = [row for row in bundle["observations"] if row["id"] == config["target_id"]]
    require(len(matches) == 1, "expected one held-out observation")
    row = matches[0]
    fit = {key: load(folder, versions[key]) for key in ("E1", "E3")}
    evidence = [item for report in fit.values() for item in report["evidence"]]
    require(all(item["id"] != row["id"] and
                item["identity"]["sample"] != row["identity"]["sample"] for item in evidence),
            "held-out sample appears in fitting evidence")
    require("challenge" in row["destinations"], "target lacks challenge route")
    require(row["identity"]["condition"] == config["condition"], "held-out condition mismatch")
    require(row["background"] == inputs["background"] and
            all(row["objects"].get(k) == v for k,v in inputs["objects"].items()), "context mismatch")
    spec = fit["E3"]["relation"]["inputs"]["rna"]
    for key in ("quantity", "unit_or_scale", "normalization"):
        require(row[key] == spec[key], f"held-out {key} mismatch")
    require(inputs["tick_seconds"] == bundle["tick_seconds"], "tick duration mismatch")
    start = config["start_tick"] + inputs["duration_ticks"]["E1"]
    end = start + inputs["duration_ticks"]["E3"]
    require(row["time"]["ticks"] == dict(start=start, end=end), "held-out window mismatch")
    require(row["value"] is not None, "missing held-out output")
    observed = number(row["value"])
    error = expected - observed
    return dict(versions=versions, prediction=prediction, transfer=config["transfer"],
                fitting_ids=[e["id"] for e in evidence], heldout=row, data_source=bundle["source"],
                window_total_predicted=expected, window_total_observed=observed, signed_error=error,
                absolute_error=abs(error), relative_error=None if observed == 0 else error/observed,
                unit=row["unit_or_scale"])
