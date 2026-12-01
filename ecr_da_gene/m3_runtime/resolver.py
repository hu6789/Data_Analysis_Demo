from shared.contracts import number, require


def value(spec):
    kind = spec["kind"]
    if kind in ("unknown", "shared_unknown"):
        require("value" not in spec, "unknown with explicit value")
        if kind == "shared_unknown":
            require(bool(spec["symbol"]), "missing shared symbol")
        return None
    require(kind in ("reference", "known", "default"), f"unknown value kind {kind}")
    return number(spec["value"])


def factor(spec):
    if "occupancy" in spec:
        occ = value(spec["occupancy"])
        slope = value(spec["slope"])
        require(occ is None or 0 <= occ <= 1, "occupancy outside [0,1]")
        result = None if None in (occ, slope) else 1 + slope * occ
    else:
        result = value(spec)
    require(result is None or result >= 0, "negative execution factor")
    return result


def measured_state(identifier, bundle, task, tick):
    matches = [r for r in bundle["observations"] if r["id"] == identifier]
    require(len(matches) == 1, f"missing or ambiguous observation {identifier}")
    row = matches[0]
    require(bundle["tick_seconds"] == task["tick_seconds"], "tick duration mismatch")
    for field in ("quantity", "normalization", "unit_or_scale", "background"):
        require(row[field] == task["state_context"][field], f"state mismatch: {field}")
    require(row["identity"]["condition"] == task["condition"], "condition mismatch")
    for key in ("gene", "cre"):
        require(row["objects"][key] == task["objects"][key], f"object mismatch: {key}")
    require("M3_initial_state" in row["destinations"], "state not routed to M3")
    require(row["time"]["ticks"].get("point") == tick, "state observation time mismatch")
    return row["value"]
