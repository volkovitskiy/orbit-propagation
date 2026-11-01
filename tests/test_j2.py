"""Validate numerical J2 precession against first-order secular formulas."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import constants, propagate_rk4
from orbit.j2_gravity import argp_dot, raan_dot
from orbit.orbit import period


@pytest.mark.parametrize("inclination", [40, 100])
def test_j2_rate_helpers_match_secular_formulas(inclination):
    a, e, mu = 9_000_000.0, 0.2, 3.986004418e14
    inc = np.radians(inclination)
    n = np.sqrt(mu / a**3)
    p = a * (1 - e**2)
    factor = constants.J2 * n * (constants.earth_radius / p) ** 2

    expected_raan_rate = -1.5 * factor * np.cos(inc)
    expected_argp_rate = 0.75 * factor * (5 * np.cos(inc) ** 2 - 1)

    assert raan_dot(a=a, e=e, mu=mu, inc=inc) == pytest.approx(
        expected_raan_rate, rel=1e-12, abs=0
    )
    assert argp_dot(a=a, e=e, mu=mu, inc=inc) == pytest.approx(
        expected_argp_rate, rel=1e-12, abs=0
    )


@pytest.fixture(scope="module", params=[40, 100], ids=["prograde", "retrograde"])
def j2_orbit(request):
    # Eccentric, inclined orbits keep both RAAN and periapsis well defined.
    # Avoid the critical inclination, where the predicted periapsis rate is zero.
    parameters = dict(
        a_value=9_000_000.0,
        e_value=0.2,
        mu_value=3.986004418e14,
        initial_true_anomaly=0.7,
        inc=np.radians(request.param),
        raan=0.02,
        argp=3.12,
    )
    T = period(parameters["a_value"], parameters["mu_value"])
    times = np.linspace(0, 100 * T, 100 * 600 + 1)
    results = propagate_rk4(times, include_j2=True, **parameters)

    raan_values = []
    argp_values = []
    # RK4 integrates every step; sample 30 times per orbit for measuring drift.
    for result in results[::20]:
        r, v = result["r_eci"], result["v_eci"]
        h = np.cross(r, v)
        node = np.cross([0, 0, 1], h)
        e_vector = np.cross(v, h) / parameters["mu_value"] - r / np.linalg.norm(r)

        raan_values.append(np.arctan2(node[1], node[0]))
        argp_values.append(
            np.arctan2(
                np.dot(np.cross(node, e_vector), h / np.linalg.norm(h)),
                np.dot(node, e_vector),
            )
        )

    # Remove artificial jumps at +/- pi before fitting a long-term trend.
    return (
        parameters,
        times[::20],
        np.unwrap(raan_values),
        np.unwrap(argp_values),
    )


def test_j2_raan_history_and_drift_match_secular_prediction(j2_orbit):
    parameters, times, raan_values, _ = j2_orbit
    predicted_rate = raan_dot(
        a=parameters["a_value"],
        e=parameters["e_value"],
        mu=parameters["mu_value"],
        inc=parameters["inc"],
    )
    predicted_raan = parameters["raan"] + predicted_rate * times
    measured_rate = np.polyfit(times, raan_values, 1)[0]

    assert raan_values[0] == pytest.approx(parameters["raan"], abs=1e-12)
    # The first-order formula predicts the average trend, not every oscillation.
    assert measured_rate == pytest.approx(predicted_rate, rel=0.01, abs=0)
    np.testing.assert_allclose(raan_values, predicted_raan, rtol=0, atol=0.002)


def test_j2_perigee_history_and_drift_match_secular_prediction(j2_orbit):
    parameters, times, _, argp_values = j2_orbit
    predicted_rate = argp_dot(
        a=parameters["a_value"],
        e=parameters["e_value"],
        mu=parameters["mu_value"],
        inc=parameters["inc"],
    )
    predicted_argp = parameters["argp"] + predicted_rate * times
    measured_rate = np.polyfit(times, argp_values, 1)[0]

    assert argp_values[0] == pytest.approx(parameters["argp"], abs=1e-12)
    assert measured_rate == pytest.approx(predicted_rate, rel=0.01, abs=0)
    # Periapsis has larger short-period oscillations than RAAN. This tolerance
    # is for the averaged model; the separate rate check measures secular drift.
    np.testing.assert_allclose(argp_values, predicted_argp, rtol=0, atol=0.01)
