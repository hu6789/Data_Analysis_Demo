from .occupancy import read_measurement


def read_state(out, row, time):
    return read_measurement(out, row, time)
