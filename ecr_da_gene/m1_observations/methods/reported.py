from shared.contracts import require


def read_reported(reference, context):
    """Resolve an explicitly selected published parameter for the same context."""
    require(reference["background"] == context["background"], "reported background mismatch")
    require(reference["objects"] == context["objects"], "reported objects mismatch")
    require(reference["unit"] == "factor" and reference["source"], "invalid reported factor")
    return {"kind": "known", "value": reference["value"]}
