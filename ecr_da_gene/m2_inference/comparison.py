from m3_runtime.manager import reverse
from m3_runtime.resolver import factor
from m3_runtime.stages.direct_tf import direct
from m3_runtime.stages.resource import output


def net_change(occupancy, first, last):
    return {"occupancy_at_start": occupancy["value"], "initial_state": first["value"],
            "final_state": last["value"], "window_net_change": last["value"] - first["value"],
            "unit": first["unit_or_scale"], "unseparated": ["other inputs", "state turnover"]}


def calibration(state, rna, parameters):
    clock = rna["time"]["ticks"]
    duration = clock["end"] - clock["start"]
    y = rna["value"] / duration
    d, r = (factor(parameters[k]) for k in ("D", "R"))
    solution = reverse(y, d, r)
    return {"state_at_start": state["value"], "window_total": rna["value"],
            "window_mean_Y": y, "window_mean_U": solution["U"],
            "unit": rna["unit_or_scale"] + " per tick",
            "reconstructed_window_total": (None if solution["U"] is None else
                output(direct(solution["U"], d), r) * duration)}
