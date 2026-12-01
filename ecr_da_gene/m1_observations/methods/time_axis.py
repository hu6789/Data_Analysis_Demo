def read_time(out, row, tick_seconds):
    unit = out["time_unit"]
    seconds = {"s": 1, "min": 60, "h": 3600}[unit]
    raw = {key: float(row[col]) for key, col in out["time"].items()}
    ticks = {key: value * seconds / tick_seconds for key, value in raw.items()}
    return {"original": raw, "unit": unit, "ticks": ticks}
