from . import initial_conditions
import numpy as np
from . import constants as c


def j2_acceleration(position, mu=c.mu, j2=c.J2, earth_radius=c.earth_radius):
    """Return the J2 perturbing acceleration in ECI, in m/s^2.

    The ECI z-axis is assumed to point along Earth's rotation axis.
    """
    x, y, z = position
    radius_squared = x**2 + y**2 + z**2
    radius = np.sqrt(radius_squared)
    z_ratio_squared = z**2 / radius_squared

    factor = 1.5 * j2 * mu * earth_radius**2 / radius**5
    return factor * np.array(
        [
            x * (5 * z_ratio_squared - 1),
            y * (5 * z_ratio_squared - 1),
            z * (5 * z_ratio_squared - 3),
        ]
    )


def raan_dot(
    a=initial_conditions.a,
    e=initial_conditions.e,
    mu=c.mu,
    inc=initial_conditions.inc,
    j2=c.J2,
    earth_radius=c.earth_radius,
):
    return -(
        (3 / 2)
        * (np.sqrt(mu) * j2 * earth_radius**2)
        / ((1 - e**2) ** 2 * a ** (7 / 2))
    ) * np.cos(inc)


def argp_dot(
    a=initial_conditions.a,
    e=initial_conditions.e,
    mu=c.mu,
    inc=initial_conditions.inc,
    j2=c.J2,
    earth_radius=c.earth_radius,
):
    return -(
        (3 / 2)
        * (np.sqrt(mu) * j2 * earth_radius**2)
        / ((1 - e**2) ** 2 * a ** (7 / 2))
    ) * (5 / 2 * (np.sin(inc) ** 2) - 2)
