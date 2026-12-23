"""Angles describing motion along an elliptical orbit. All angles use radians."""

import numpy as np

from . import constants, initial_conditions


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
    """Return the rate at which mean anomaly increases, in radians per second."""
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
    """Solve Kepler's equation M = E - e sin(E) using Newton's method."""
    # Whole revolutions do not change the satellite's position.
    M = mean_anomaly_value % (2 * np.pi)
    E = M
    if e >= 0.8:
        # Starting at pi avoids a small initial slope near periapsis.
        E = np.pi

    for _ in range(100):
        residual = E - e * np.sin(E) - M
        slope = 1 - e * np.cos(E)
        next_E = E - residual / slope
        if abs(next_E - E) < 1e-12:
            return next_E
        E = next_E
    raise RuntimeError("Kepler solver did not converge")


def true_anomaly(eccentric_anomaly_value, e=initial_conditions.e):
    """Return the satellite's angle from periapsis, measured at Earth's center."""
    f = 2 * np.arctan2(
        np.sqrt(1 + e) * np.sin(eccentric_anomaly_value / 2),
        np.sqrt(1 - e) * np.cos(eccentric_anomaly_value / 2),
    )
    return f
