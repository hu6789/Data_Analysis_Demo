def read_measurement(out, row, time):
    values = {}
    for role, column in out["columns"].items():
        raw = row[column]
        values[role] = None if raw in ("", "NA") else float(raw)
    result = {"raw_values": values}
    if "denominator" in values:
        n, d = values["numerator"], values["denominator"]
        result["denominator_definition"] = out["denominator_definition"]
        if d is None or d == 0 or n is None:
            result["value"] = None
            result["missing_reason"] = ("missing_denominator" if d is None else
                                        "zero_denominator" if d == 0 else "missing_numerator")
        else:
            result["value"] = n / d
    else:
        result["value"] = values["value"]
        if values["value"] is None:
            result["missing_reason"] = "missing_value"
        if out["quantity"].endswith("_fraction"):
            result["denominator_count"] = None
            result["denominator_definition"] = out.get("denominator_definition", out["normalization"])
    return result
