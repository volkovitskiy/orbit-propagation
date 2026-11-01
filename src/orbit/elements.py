"""Recover classical orbital elements from ECI position and velocity."""

import numpy as np

from . import constants


def orbital_elements_from_state(position, velocity, mu=constants.mu):
    """Return all six classical elements for a bound orbit, in meters/radians.

    These are instantaneous (osculating) two-body elements, even when the
    state was propagated with J2. Undefined angles are returned as NaN:
    RAAN for equatorial orbits, argp for circular or equatorial orbits,
    and true_anomaly for circular orbits. Defined angles are in [0, 2*pi).
    """
    r = np.asarray(position, dtype=float)
    v = np.asarray(velocity, dtype=float)
    if (
        r.shape != (3,)
        or v.shape != (3,)
        or not np.all(np.isfinite(r))
        or not np.all(np.isfinite(v))
        or not np.isfinite(mu)
        or mu <= 0
    ):
        raise ValueError("Expected finite 3D state vectors and positive mu")
    radius = np.linalg.norm(r)
    h = np.cross(r, v)
    h_magnitude = np.linalg.norm(h)
    if radius == 0 or h_magnitude == 0:
        raise ValueError("Position and angular momentum must be nonzero")

    energy = np.dot(v, v) / 2 - mu / radius
    if energy >= 0:
        raise ValueError("Expected a bound elliptical orbit")
    a = -mu / (2 * energy)
    e_vector = np.cross(v, h) / mu - r / radius
    e = np.linalg.norm(e_vector)
    inc = np.arctan2(np.linalg.norm(h[:2]), h[2])
    node = np.cross([0, 0, 1], h)

    raan = np.nan
    argp = np.nan
    true_anomaly = np.nan
    # True anomaly is measured from periapsis, even in an equatorial orbit.
    if e > 1e-10:
        true_anomaly = np.arctan2(
            np.dot(np.cross(e_vector, r), h / h_magnitude),
            np.dot(e_vector, r),
        ) % (2 * np.pi)

    # Near circular/equatorial orbits, these angles are not well defined.
    if np.linalg.norm(node) > 1e-10 * h_magnitude:
        raan = np.arctan2(node[1], node[0]) % (2 * np.pi)
        if e > 1e-10:
            argp = np.arctan2(
                np.dot(np.cross(node, e_vector), h / h_magnitude),
                np.dot(node, e_vector),
            ) % (2 * np.pi)

    return {
        "a": a,
        "e": e,
        "inc": inc,
        "raan": raan,
        "argp": argp,
        "true_anomaly": true_anomaly,
    }
