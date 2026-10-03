import numpy as np
from . import constants


def period(a, mu=constants.mu):
    return 2 * np.pi * np.sqrt(a**3 / mu)


def distance(a, true_anomaly_value, e=constants.e):
    return a * (1 - e**2) / (1 + e * np.cos(true_anomaly_value))


def speed(distance_value, a=constants.a, mu=constants.mu):
    return np.sqrt(mu * (2 / distance_value - 1 / a))
