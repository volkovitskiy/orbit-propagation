import numpy as np
from . import constants


def mean_motion(a, mu=constants.mu):
    return np.sqrt(mu / (a**3))


def mean_anomaly(time_value, a=constants.a, mu=constants.mu):
    return mean_motion(a, mu) * time_value


def eccentric_anomaly(mean_anomaly_value, e=constants.e):
    E = mean_anomaly_value
    for _ in range(50):
        f = E - e * np.sin(E) - mean_anomaly_value
        fp = 1 - e * np.cos(E)
        Ei = E - f / fp
        if abs(Ei - E) < 1e-8:
            return Ei
        E = Ei
    return E


def true_anomaly(eccentric_anomaly_value, e=constants.e):
    f = 2 * np.arctan(
        np.sqrt((1 + e) / (1 - e)) * np.tan(eccentric_anomaly_value / 2)
    )
    return f
