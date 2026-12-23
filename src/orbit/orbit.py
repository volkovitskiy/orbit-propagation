import numpy as np

from . import initial_conditions
from .rotations import rotation_x, rotation_z
from . import constants as c
from .j2_gravity import j2_acceleration


def period(a=initial_conditions.a, mu=c.mu):
    """Return the time for one complete orbit in seconds."""
    return 2 * np.pi * np.sqrt(a**3 / mu)


def distance(a, true_anomaly_value, e=initial_conditions.e):
    """Return distance from Earth's center in meters for an angle in radians."""
    p = semi_latus_rectum(a, e)
    return p / (1 + e * np.cos(true_anomaly_value))


def speed(distance_value, a=initial_conditions.a, mu=c.mu):
    """Calculate speed in m/s from the orbital radius using the vis-viva equation."""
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
    # Read the rotations from right to left. Orient periapsis in the orbital
    # plane, tilt the plane, then align the ascending node with its RAAN.
    rotation = rotation_z(raan) @ rotation_x(inc) @ rotation_z(argp)
    return rotation @ r_pqw, rotation @ v_pqw


def two_body_ode(t, state, mu=c.mu, include_j2=False):
    """Return state derivatives, optionally including Earth's J2 gravity."""
    position = state[:3]
    velocity = state[3:]
    radius = np.linalg.norm(position)
    acceleration = -mu * position / radius**3
    if include_j2:
        acceleration += j2_acceleration(position, mu=mu)

    # The derivative of position is velocity, and that of velocity is acceleration.
    return np.concatenate((velocity, acceleration))
