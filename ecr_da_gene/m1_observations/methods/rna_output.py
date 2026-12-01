from .occupancy import read_measurement


def read_rna(out, row, time):
    result = read_measurement(out, row, time)
    if out["quantity"] == "rna_produced":
        ticks = time["ticks"]
        if "end" not in ticks:
            raise ValueError("rna_produced requires a measurement window")
        if result["value"] is not None:
            result["window_mean_per_tick"] = {
                "value": result["value"] / (ticks["end"] - ticks["start"]),
                "unit": out["unit_or_scale"] + " per tick",
            }
    return result
