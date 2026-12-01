class PairingError(ValueError):
    pass


def select(rows, spec, time):
    matches = []
    for row in rows:
        if any(row[k] != spec[k] for k in ("quantity", "unit_or_scale", "normalization")):
            continue
        if spec["route"] not in row["destinations"] or row["time"]["ticks"] != time:
            continue
        if any(row["objects"].get(k) != v for k, v in spec.get("objects", {}).items()):
            continue
        if row["value"] is not None:
            matches.append(row)
    if len(matches) != 1:
        raise PairingError(f"{spec['quantity']} at {time}: expected one usable observation, found {len(matches)}")
    return matches[0]
