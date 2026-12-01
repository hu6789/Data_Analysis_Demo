import math
from shared.contracts import require
from m2_inference.history import load
from m3_runtime.resolver import factor
from .stages.direct_tf import direct
from .stages.resource import output


def replay(folder, versions, inputs):
    a, b = (load(folder, versions[k]) for k in ("E1", "E3"))
    for stage, report, formula in (("E1", a, "window_net_v1"), ("E3", b, "window_product_v1")):
        require(report["relation"]["stage"] == stage and report["task"]["formula_version"] == formula,
                "unsupported history rule")
        for k in ("objects", "background"):
            require(report["relation"][k] == inputs[k], f"context mismatch: {k}")
        require(report["task"]["conditions"] == [inputs["condition"]], "condition mismatch")
        require(report["task"]["tick_seconds"] == inputs["tick_seconds"], "tick mismatch")
        lo, hi = report["task"]["window_ticks"]
        require(hi-lo == inputs["duration_ticks"][stage], "window duration mismatch")
        spec = dict(report["relation"]["inputs"]["state"])
        spec.pop("route")
        require(spec == inputs["state_scale"], "state scale mismatch")
    ar, br = a["result"], b["result"]
    require(inputs["occupancy"] == ar["occupancy_at_start"] and
            inputs["initial_state"] == ar["initial_state"], "outside E1 calibration point")
    state = inputs["initial_state"] + ar["window_net_change"]
    require(math.isclose(state, br["state_at_start"], rel_tol=0, abs_tol=1e-12),
            "outside E3 calibration point")
    mean = output(direct(br["window_mean_U"], factor(inputs["D"])), factor(inputs["R"]))
    return dict(versions=versions, inputs=inputs, final_state=state, window_mean_U=br["window_mean_U"],
                window_mean_Y=mean, window_total=None if mean is None else mean*inputs["duration_ticks"]["E3"])
