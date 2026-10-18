from . import constants
from .anomalies import (
    initial_mean_anomaly,
    mean_motion,
    eccentric_anomaly,
    true_anomaly,
)
from .orbit import distance, speed, PQW_to_ECI_transformation


def propagate(
    time_values,
    a_value=constants.a,
    e_value=constants.e,
    mu_value=constants.mu,
    initial_true_anomaly=constants.f0,
    inc=constants.inc,
    raan=constants.raan,
    argp=constants.argp,
):
    """Propagate at elapsed times in seconds; use meters and radians as inputs.

    Each result includes scalar distance/speed and ECI vectors in meters and m/s.
    The initial true anomaly specifies the position at time zero.
    """
    # Short names match the symbols used in the orbital equations.
    a, e, mu = a_value, e_value, mu_value
    if a <= 0 or not (0 <= e < 1) or mu <= 0:
        raise ValueError("Expected a > 0, 0 <= e < 1, and mu > 0")

    # These values are the same for every time in this orbit.
    M0 = initial_mean_anomaly(e, initial_true_anomaly)
    n = mean_motion(a, mu)

    results = []
    for time_value in time_values:
        # Advance the anomalies, then calculate distance, speed, and ECI vectors.
        M = M0 + n * time_value
        E = eccentric_anomaly(M, e)
        f = true_anomaly(E, e)
        dist = distance(a, f, e)
        vel = speed(dist, a, mu)
        r_eci, v_eci = PQW_to_ECI_transformation(
            f,
            a=a,
            e=e,
            mu=mu,
            inc=inc,
            raan=raan,
            argp=argp,
        )
        results.append(
            {
                "time": time_value,
                "mean_anomaly": M,
                "eccentric_anomaly": E,
                "true_anomaly": f,
                "distance": dist,
                "speed": vel,
                "r_eci": r_eci,
                "v_eci": v_eci,
            }
        )
    return results
