from . import constants
from .anomalies import mean_anomaly, eccentric_anomaly, true_anomaly
from .orbit import distance, speed


def propagate(time_values, a_value=constants.a, e_value=constants.e, mu_value=constants.mu):
    results = []
    for time_value in time_values:
        mean_anom = mean_anomaly(time_value, a=a_value, mu=mu_value)
        ecc_anom = eccentric_anomaly(mean_anom, e=e_value)
        true_anom = true_anomaly(ecc_anom, e=e_value)
        dist = distance(a_value, true_anom, e=e_value)
        vel = speed(dist, a=a_value, mu=mu_value)
        results.append(
            {
                "time": time_value,
                "mean_anomaly": mean_anom,
                "eccentric_anomaly": ecc_anom,
                "true_anomaly": true_anom,
                "distance": dist,
                "speed": vel,
            }
        )
    return results
