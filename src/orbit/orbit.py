from . import initial_conditions
import numpy as np

from .rotations import rotation_x, rotation_z
from . import constants as c
from .j2_gravity import j2_acceleration


def period(a=initial_conditions.a, mu=c.mu):
    return 2 * np.pi * np.sqrt(a**3 / mu)


def distance(a, true_anomaly_value, e=initial_conditions.e):
    p = semi_latus_rectum(a, e)
    return p / (1 + e * np.cos(true_anomaly_value))


def speed(distance_value, a=initial_conditions.a, mu=c.mu):
    return np.sqrt(mu * (2 / distance_value - 1 / a))


def semi_latus_rectum(a, e=initial_conditions.e):
    return a * (1 - e**2)


def r_perifocal(true_anomaly_value, a=initial_conditions.a, e=initial_conditions.e):
    """Position in the orbital plane, in meters; angle is in radians."""
    f = true_anomaly_value
    r = distance(a, f, e)
    return r * np.array([np.cos(f), np.sin(f), 0])


def v_perifocal(
    true_anomaly_value, a=initial_conditions.a, e=initial_conditions.e, mu=c.mu
):
    """Velocity in the orbital plane, in m/s; angle is in radians."""
    p = semi_latus_rectum(a, e=e)
    f = true_anomaly_value
    return np.sqrt(mu / p) * np.array([-np.sin(f), e + np.cos(f), 0])


def PQW_to_ECI_transformation(
    true_anomaly_value,
    a=initial_conditions.a,
    e=initial_conditions.e,
    mu=c.mu,
    inc=initial_conditions.inc,
    raan=initial_conditions.raan,
    argp=initial_conditions.argp,
):
    """Return ECI position (meters) and velocity (m/s); angles are radians."""
    r_pqw = r_perifocal(true_anomaly_value, a=a, e=e)
    v_pqw = v_perifocal(true_anomaly_value, a=a, e=e, mu=mu)
    R = rotation_z(raan) @ rotation_x(inc) @ rotation_z(argp)
    return R @ r_pqw, R @ v_pqw


def two_body_ode(t, state, mu=c.mu, include_j2=False):
    """Return state derivatives, optionally including Earth's J2 gravity."""
    # state = [rx, ry, rz, vx, vy, vz]

    r = state[:3]
    acc = -mu * r / np.linalg.norm(r) ** 3
    if include_j2:
        acc += j2_acceleration(r, mu=mu)

    return np.array([state[3], state[4], state[5], acc[0], acc[1], acc[2]])
