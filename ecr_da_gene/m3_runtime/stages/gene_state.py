def update(previous, occupancy, gain):
    """Synthetic one-tick net change in accessible fraction."""
    if previous is None or occupancy is None or gain is None:
        return None
    if not 0 <= occupancy <= 1:
        raise ValueError("A occupancy outside [0,1]")
    state = previous + occupancy * gain
    if not 0 <= state <= 1:
        raise ValueError("predicted accessible fraction outside [0,1]")
    return state
