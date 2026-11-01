from . import initial_conditions
import numpy as np
from . import constants


def initial_eccentric_anomaly(initial_true_anomaly, e=initial_conditions.e):
    E0 = 2 * np.arctan2(
        np.sqrt(1 - e) * np.sin(initial_true_anomaly / 2),
        np.sqrt(1 + e) * np.cos(initial_true_anomaly / 2),
    )
    return E0


def initial_mean_anomaly(
    e=initial_conditions.e, initial_true_anomaly=initial_conditions.f0
):
    E0 = initial_eccentric_anomaly(initial_true_anomaly, e=e)
    return E0 - e * np.sin(E0)


def mean_motion(a, mu=constants.mu):
    return np.sqrt(mu / (a**3))


def mean_anomaly(
    time_value,
    a=initial_conditions.a,
    mu=constants.mu,
    e=initial_conditions.e,
    initial_true_anomaly=initial_conditions.f0,
):
    M0 = initial_mean_anomaly(e=e, initial_true_anomaly=initial_true_anomaly)
    return M0 + mean_motion(a, mu) * time_value


def eccentric_anomaly(mean_anomaly_value, e=initial_conditions.e):
    mean_anomaly_value = mean_anomaly_value % (2 * np.pi)
    E = mean_anomaly_value if e < 0.8 else np.pi
    for _ in range(100):
        f = E - e * np.sin(E) - mean_anomaly_value
        fp = 1 - e * np.cos(E)
        Ei = E - f / fp
        if abs(Ei - E) < 1e-12:
            return Ei
        E = Ei
    raise RuntimeError("Kepler solver did not converge")


def true_anomaly(eccentric_anomaly_value, e=initial_conditions.e):
    f = 2 * np.arctan2(
        np.sqrt(1 + e) * np.sin(eccentric_anomaly_value / 2),
        np.sqrt(1 - e) * np.cos(eccentric_anomaly_value / 2),
    )
    return f
