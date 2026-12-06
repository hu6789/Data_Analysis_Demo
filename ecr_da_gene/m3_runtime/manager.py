from shared.contracts import require, number
from .resolver import value, factor, measured_state
from .stages.gene_state import update
from .stages.intent import intent
from .stages.direct_tf import direct
from .stages.resource import output

VERSION = "gene_fraction_demo_v1"


def reverse(y, d, r):
    def divide(amount, divisor):
        if divisor == 0 and amount is not None and amount != 0:
            raise ValueError("nonzero product with zero factor")
        if amount is None or divisor in (None, 0):
            return None
        return amount / divisor
    v = divide(y, r)
    return {"V": v, "U": divide(v, d)}


def simulate(task, bundle=None):
    if task["formula_version"] == "promoter_e3_table_v1":
        from .stages.promoter import lookup
        return lookup(task)
    if task["formula_version"] == "teto7_v1":
        from .teto import simulate_teto
        return simulate_teto(task)
    require(task["formula_version"] == VERSION, "unsupported runtime formula version")
    require(number(task["tick_seconds"]) > 0, "invalid tick duration")
    require(task["state_context"]["quantity"] == "accessible_fraction" and
            task["state_context"]["unit_or_scale"] == "fraction", "expected accessible fraction")
    rules = task["rules"]
    state = value(task["initial_state"])
    require(state is None or 0 <= state <= 1, "invalid initial fraction")
    trace = []
    require(bool(task["steps"]), "empty runtime")
    for index, step in enumerate(task["steps"]):
        tick = task["start_tick"] + index
        previous = state
        if "state_observation" in step:
            require(bundle is not None, "M1 bundle required for measured state")
            require("A" not in step, "choose measured state or A update")
            state = measured_state(step["state_observation"], bundle, task, tick)
        else:
            state = update(state, value(step["A"]), value(rules["net_gain_per_tick"]))
        u = intent(state, value(rules["baseline"]), value(rules["state_weight"]))
        d, r = factor(step["D"]), factor(step["R"])
        v = direct(u, d)
        trace.append(dict(tick=tick, inputs=step, previous_state=previous, M=state,
                          U=u, D=d, V=v, R=r, Y=output(v, r)))
    return {"task": task, "trace": trace}


def invert(task):
    require(task["formula_version"] == VERSION, "unsupported runtime formula version")
    y = value(task["Y"])
    require(y is None or y >= 0, "negative output")
    return {"task": task, "solution": reverse(y, factor(task["D"]), factor(task["R"]))}
