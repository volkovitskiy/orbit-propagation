import math


def time_steps(T, step=60):
    chunks = math.ceil(T / step)
    return [min(i * step, T) for i in range(1, chunks + 1)]


def time_steps1(T, step=60):
    """Return the number of time intervals needed to cover T seconds."""
    return math.ceil(T / step)
