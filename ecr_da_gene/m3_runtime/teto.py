"""Piecewise-constant external occupied-site count, rates in seconds."""
from math import expm1
from shared.contracts import number, require


def simulate_teto(task):
    dt = number(task["tick_seconds"])
    m = number(task["initial_M"])
    on, off, trs = [number(task[k]) for k in ("k_on", "k_off", "k_trs")]
    require(dt > 0 and 0 <= m <= 1 and min(on, off, trs) >= 0, "invalid kinetics")
    require(isinstance(task["n"], list) and task["n"], "expected occupancy series")
    trace = []
    total = 0
    for i, raw in enumerate(task["n"]):
        n = number(raw)
        require(0 <= n <= 7, "expected occupied-site count in [0,7]")
        previous = m
        activation = on*n
        rate = activation + off
        x = rate*dt
        area = dt*m
        if x > 0:
            equilibrium = activation/rate
            approach = -expm1(-x)
            mean_weight = (x/2 - x*x/6 + x**3/24) if x < 1e-4 else 1 - approach/x
            area = dt*(previous + (equilibrium-previous)*mean_weight)
            m = previous + (equilibrium-previous)*approach
        increment = trs*area
        total += increment
        trace.append(dict(tick=i, start_seconds=i*dt, end_seconds=(i+1)*dt,
                          n=n, previous_M=previous, M=m, delta_M=m-previous,
                          delta_Y=increment, cumulative_Y=total))
    return dict(task=task, trace=trace, window_total=total)
