def intent(state, baseline, weight):
    if None in (state, baseline, weight):
        return None
    value = baseline + weight * state
    if value < 0:
        raise ValueError("negative transcription intent")
    return value
