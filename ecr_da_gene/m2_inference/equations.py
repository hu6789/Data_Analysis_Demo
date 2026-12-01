"""Positive multiplicative factors. Eliminate log(U) via a reference row."""
import math
from fractions import Fraction

from shared.contracts import require, number


def solve(task):
    names = task["factors"]
    require(names and len(set(names)) == len(names), "expected distinct factor names")
    rows = task["conditions"]
    require(rows and task["shared_U"] and task["unit"], "missing shared U or unit")
    matrix = []
    for row in rows:
        y, resource = number(row["Y"]), number(row["R"])
        require(y > 0 and resource > 0, "log-factor model requires positive Y and R")
        require(set(row["active"]) <= set(names), "unknown factor")
        coeff = [Fraction(1)] + [Fraction(name in row["active"]) for name in names]
        matrix.append([coeff, math.log(y) - math.log(resource)])
    rank = 0
    for col in range(len(names) + 1):
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][0][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        coeff, rhs = matrix[rank]
        divisor = coeff[col]
        coeff, rhs = [v / divisor for v in coeff], rhs / float(divisor)
        matrix[rank] = [coeff, rhs]
        for i, (other, value) in enumerate(matrix):
            if i != rank and other[col]:
                a = other[col]
                matrix[i] = [[x - a*y for x,y in zip(other, coeff)], value - float(a)*rhs]
        rank += 1
    if any(abs(rhs) > 1e-10 for _, rhs in matrix[rank:]):
        return {"status": "inconsistent", "constraints": []}
    variables = ["U"] + names
    constraints = []
    for coeff, rhs in matrix[:rank]:
        powers = {k: str(v) for k, v in zip(variables, coeff) if v}
        constraints.append({"product_of_powers": powers, "value": math.exp(rhs)})
    return {"status": "unique" if rank == len(variables) else "combined_only",
            "constraints": constraints, "formula_version": "positive_product_v1", "task": task}
