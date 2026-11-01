import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import propagate_kepl, propagate_rk4, propagate_rk45
from orbit.anomalies import eccentric_anomaly
from orbit.orbit import period


def test_propagate_returns_one_result_per_time_step():
    steps = [60, 120]

    results = propagate_kepl(steps)

    assert len(results) == 2
    assert all(result["time"] == step for result, step in zip(results, steps))
    assert all("mean_anomaly" in result for result in results)
    assert all("distance" in result for result in results)


def test_initial_position_and_forward_motion_on_circular_orbit():
    a = 7_000_000.0
    mu = 3.986004418e14
    results = propagate_kepl(
        [0, period(a, mu) / 4],
        a_value=a,
        e_value=0,
        mu_value=mu,
        initial_true_anomaly=np.pi / 2,
        inc=0,
        raan=0,
        argp=0,
    )
    velocity = np.sqrt(mu / a)
    np.testing.assert_allclose(results[0]["r_eci"], [0, a, 0], atol=1e-7)
    np.testing.assert_allclose(results[0]["v_eci"], [-velocity, 0, 0], atol=1e-9)
    np.testing.assert_allclose(results[1]["r_eci"], [-a, 0, 0], atol=1e-7)


def test_elliptical_orbit_preserves_energy_and_angular_momentum():
    a, e, mu = 9_000_000.0, 0.3, 3.986004418e14
    f0 = 0.7
    T = period(a, mu)
    results = propagate_kepl(
        [0, T / 4, T / 2, T],
        a_value=a,
        e_value=e,
        mu_value=mu,
        initial_true_anomaly=f0,
        inc=0.8,
        raan=0.4,
        argp=1.1,
    )
    assert results[0]["true_anomaly"] == pytest.approx(f0)
    for result in results:
        r, v = result["r_eci"], result["v_eci"]
        assert np.linalg.norm(r) == pytest.approx(result["distance"])
        assert np.linalg.norm(v) == pytest.approx(result["speed"])
        energy = np.dot(v, v) / 2 - mu / np.linalg.norm(r)
        assert energy == pytest.approx(-mu / (2 * a))
        assert np.linalg.norm(np.cross(r, v)) == pytest.approx(
            np.sqrt(mu * a * (1 - e**2))
        )
    np.testing.assert_allclose(results[-1]["r_eci"], results[0]["r_eci"], atol=1e-7)
    # The returned velocity must agree with how position changes with time.
    before, after = propagate_kepl(
        [-0.01, 0.01],
        a_value=a,
        e_value=e,
        mu_value=mu,
        initial_true_anomaly=f0,
        inc=0.8,
        raan=0.4,
        argp=1.1,
    )
    numerical_velocity = (after["r_eci"] - before["r_eci"]) / 0.02
    np.testing.assert_allclose(
        numerical_velocity, results[0]["v_eci"], rtol=1e-8, atol=1e-6
    )


@pytest.mark.parametrize(
    "inc, raan, argp",
    [(0.8, 0.4, 1.1), (2.2, 5.4, 4.3)],
)
def test_orbital_elements_recovered_from_eci_vectors(inc, raan, argp):
    # Use eccentric, inclined orbits so all classical elements are defined.
    a, e, mu = 9_000_000.0, 0.3, 3.986004418e14
    T = period(a, mu)
    results = propagate_kepl(
        [-T / 4, 0, T / 4, T / 2, T, 2.3 * T],
        a_value=a,
        e_value=e,
        mu_value=mu,
        initial_true_anomaly=0.7,
        inc=inc,
        raan=raan,
        argp=argp,
    )

    for result in results:
        r, v = result["r_eci"], result["v_eci"]
        radius = np.linalg.norm(r)

        # Recover the orbit geometry directly from position and velocity.
        h = np.cross(r, v)  # Angular momentum, normal to the orbital plane.
        h_unit = h / np.linalg.norm(h)
        node = np.cross([0, 0, 1], h)  # Points toward the ascending node.
        e_vector = np.cross(v, h) / mu - r / radius  # Points toward periapsis.

        recovered_a = 1 / (2 / radius - np.dot(v, v) / mu)
        recovered_e = np.linalg.norm(e_vector)
        recovered_inc = np.arctan2(np.linalg.norm(h[:2]), h[2])
        recovered_raan = np.arctan2(node[1], node[0])
        # atan2 uses both sine and cosine to identify the correct quadrant.
        recovered_argp = np.arctan2(
            np.dot(np.cross(node, e_vector), h_unit), np.dot(node, e_vector)
        )
        recovered_f = np.arctan2(
            np.dot(np.cross(e_vector, r), h_unit), np.dot(e_vector, r)
        )

        assert recovered_a == pytest.approx(a, rel=1e-12)
        assert recovered_e == pytest.approx(e, abs=1e-12)
        assert recovered_inc == pytest.approx(inc, abs=1e-12)
        for recovered, expected in [
            (recovered_raan, raan),
            (recovered_argp, argp),
            (recovered_f, result["true_anomaly"]),
        ]:
            # Angles differing by a full revolution describe the same direction.
            difference = (recovered - expected + np.pi) % (2 * np.pi) - np.pi
            assert difference == pytest.approx(0, abs=1e-12)


@pytest.mark.parametrize("M", [-0.1, 0, 0.001, 3, 20 * np.pi + 0.1])
def test_kepler_solver_at_high_eccentricity(M):
    e = 0.99
    E = eccentric_anomaly(M, e=e)
    assert E - e * np.sin(E) == pytest.approx(M % (2 * np.pi), abs=1e-12)


@pytest.mark.parametrize(
    "a, e, mu", [(0, 0.1, 1), (1, 1, 1), (1, -0.1, 1), (1, 0.1, 0)]
)
def test_invalid_orbit_is_rejected(a, e, mu):
    with pytest.raises(ValueError):
        propagate_kepl([0], a_value=a, e_value=e, mu_value=mu)


def test_rk4_matches_kepler_and_improves_with_smaller_steps():
    # A custom mu also checks that both the initial state and ODE use it.
    parameters = dict(
        a_value=9_000_000.0,
        e_value=0.3,
        mu_value=2e14,
        initial_true_anomaly=0.7,
        inc=0.8,
        raan=0.4,
        argp=1.1,
    )
    T = period(parameters["a_value"], parameters["mu_value"])
    errors = []
    for count in [600, 1200]:
        times = np.linspace(0, T, count + 1)
        numerical = propagate_rk4(times, **parameters)
        kepler = propagate_kepl(times, **parameters)
        position_errors = []
        for actual, expected in zip(numerical, kepler):
            position_errors.append(np.linalg.norm(actual["r_eci"] - expected["r_eci"]))
            assert np.linalg.norm(actual["v_eci"] - expected["v_eci"]) < 0.01
        errors.append(max(position_errors))
    assert errors[1] < 1.0  # Less than one meter over a full orbit.
    assert errors[1] < errors[0] / 10


@pytest.mark.parametrize("times", [[-1], [10, 5], [float("nan")]])
def test_rk4_rejects_invalid_times(times):
    with pytest.raises(ValueError):
        propagate_rk4(times)


def test_rk45_matches_kepler_at_sparse_output_times():
    parameters = dict(
        a_value=9_000_000.0,
        e_value=0.3,
        mu_value=2e14,
        initial_true_anomaly=0.7,
        inc=0.8,
        raan=0.4,
        argp=1.1,
    )
    T = period(parameters["a_value"], parameters["mu_value"])
    # Large output intervals should still work with adaptive internal steps.
    times = [0, T / 4, T / 2, T]
    numerical = propagate_rk45(times, **parameters)
    kepler = propagate_kepl(times, **parameters)
    assert len(numerical) == len(times)
    for actual, expected in zip(numerical, kepler):
        assert actual["time"] == expected["time"]
        assert np.linalg.norm(actual["r_eci"] - expected["r_eci"]) < 1.0
        assert np.linalg.norm(actual["v_eci"] - expected["v_eci"]) < 0.001


def test_rk45_empty_and_initial_time():
    assert propagate_rk45([]) == []
    actual = propagate_rk45([0])[0]
    expected = propagate_kepl([0])[0]
    np.testing.assert_allclose(actual["r_eci"], expected["r_eci"], atol=1e-7)
    np.testing.assert_allclose(actual["v_eci"], expected["v_eci"], atol=1e-9)


@pytest.mark.parametrize("inc", [np.radians(40), np.radians(100)])
def test_rk4_converges_to_rk45_with_j2(inc):
    parameters = dict(
        a_value=9_000_000.0,
        e_value=0.2,
        mu_value=2e14,
        initial_true_anomaly=0.7,
        inc=inc,
        raan=0.4,
        argp=1.1,
    )
    T = period(parameters["a_value"], parameters["mu_value"])
    errors = []
    for steps_per_orbit in [600, 1200]:
        times = np.linspace(0, 2 * T, 2 * steps_per_orbit + 1)
        rk4 = propagate_rk4(times, include_j2=True, **parameters)
        rk45 = propagate_rk45(times, include_j2=True, max_step=T / 1200, **parameters)
        position_errors = []
        for actual, expected in zip(rk4, rk45):
            assert actual["time"] == expected["time"]
            position_errors.append(np.linalg.norm(actual["r_eci"] - expected["r_eci"]))
            assert np.linalg.norm(actual["v_eci"] - expected["v_eci"]) < 0.001
        errors.append(max(position_errors))

    assert errors[1] < 1.0  # Less than one meter over two orbits.
    assert errors[1] < errors[0] / 10

    # J2 must actually change the trajectory compared with two-body gravity.
    two_body = propagate_rk45([2 * T], **parameters)[0]
    assert np.linalg.norm(rk45[-1]["r_eci"] - two_body["r_eci"]) > 100


def test_rk45_options_match_direct_scipy_and_keep_accuracy():
    from scipy.integrate import solve_ivp
    from orbit.orbit import PQW_to_ECI_transformation, two_body_ode

    parameters = dict(
        a_value=9_000_000.0,
        e_value=0.3,
        mu_value=2e14,
        initial_true_anomaly=0.7,
        inc=0.8,
        raan=0.4,
        argp=1.1,
    )
    T = period(parameters["a_value"], parameters["mu_value"])
    times = [0, T / 4, T]

    numerical = propagate_rk45(times, max_step=30, rtol=1e-12, atol=1e-10, **parameters)
    kepler = propagate_kepl(times, **parameters)

    # Run SciPy directly with the same initial state and requested options.
    r, v = PQW_to_ECI_transformation(
        parameters["initial_true_anomaly"],
        a=parameters["a_value"],
        e=parameters["e_value"],
        mu=parameters["mu_value"],
        inc=parameters["inc"],
        raan=parameters["raan"],
        argp=parameters["argp"],
    )
    solution = solve_ivp(
        two_body_ode,
        (0, T),
        np.concatenate((r, v)),
        args=(parameters["mu_value"],),
        method="RK45",
        t_eval=times,
        max_step=30,
        rtol=1e-12,
        atol=1e-10,
    )
    assert solution.success
    for index, result in enumerate(numerical):
        np.testing.assert_array_equal(result["r_eci"], solution.y[:3, index])
        np.testing.assert_array_equal(result["v_eci"], solution.y[3:, index])

    # Kepler provides an independent check of the physical accuracy.
    for actual, expected in zip(numerical, kepler):
        assert np.linalg.norm(actual["r_eci"] - expected["r_eci"]) < 1.0
        assert np.linalg.norm(actual["v_eci"] - expected["v_eci"]) < 0.001


@pytest.mark.parametrize("max_step", [0, -1, float("nan")])
def test_rk45_rejects_invalid_max_step(max_step):
    with pytest.raises(ValueError, match="max_step"):
        propagate_rk45([0], max_step=max_step)


@pytest.mark.parametrize("name", ["rtol", "atol"])
@pytest.mark.parametrize("value", [0, -1, float("nan"), float("inf"), [1e-10]])
def test_rk45_rejects_invalid_tolerances(name, value):
    with pytest.raises(ValueError, match=name):
        propagate_rk45([0], **{name: value})


@pytest.mark.parametrize("times", [[-1], [10, 5], [0, 0], [float("nan")]])
def test_rk45_rejects_invalid_times(times):
    with pytest.raises(ValueError):
        propagate_rk45(times)
