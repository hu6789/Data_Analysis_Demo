from .methods.gene_state import read_state
from .methods.occupancy import read_measurement
from .methods.rna_output import read_rna

READERS = {
    "occupancy_fraction": read_measurement, "occupancy_signal": read_measurement,
    "mark_signal": read_state, "accessibility_signal": read_state,
    "accessible_fraction": read_state, "nascent_signal": read_rna,
    "rna_produced": read_rna, "rna_production_rate": read_rna,
}


def resolve(out):
    quantity = out["quantity"]
    if quantity not in READERS:
        raise ValueError(f"unsupported M1 quantity: {quantity}")
    if "denominator" in out["columns"] and not quantity.endswith("_fraction"):
        raise ValueError(f"{quantity} requires a value column")
    routes = out["destinations"]
    if not isinstance(routes, list) or not all(isinstance(r, str) and r.strip() for r in routes):
        raise ValueError("destinations must be a list of stage names")
    return READERS[quantity], list(dict.fromkeys(routes))
