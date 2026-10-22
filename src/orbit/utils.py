import math


def time_steps(T, step=60):
    """Return times spaced by step seconds, ending exactly at T."""
    chunks = math.ceil(T / step)
    return [min(i * step, T) for i in range(1, chunks + 1)]
