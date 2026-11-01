import runpy
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import orbital_elements_from_state, period, propagate_kepl
from orbit.orbit import PQW_to_ECI_transformation


examples = Path(__file__).parent.parent / "examples"
conservation_errors = runpy.run_path(str(examples / "plot_conservation.py"))["conservation_errors"]
element_history = runpy.run_path(str(examples / "plot_orbital_elements.py"))["element_history"]


def test_relative_conservation_errors_keep_energy_sign_and_use_h_magnitude():
    radius = 7_000_000.0
    velocity = 7000.0
    mu = radius * velocity**2  # The initial state is circular.
    results = []
    for factor in [1, 1.01, 0.99]:
        results.append({
            "r_eci": np.array([radius, 0, 0]),
            "v_eci": np.array([0, factor * velocity, 0]),
        })
    energy_errors, momentum_errors = conservation_errors(results, mu=mu)
    np.testing.assert_allclose(energy_errors, [0, 0.0201, -0.0199], atol=1e-14)
    np.testing.assert_allclose(momentum_errors, [0, 0.01, 0.01], atol=1e-14)


@pytest.mark.parametrize("inc", [0.7, 2.1])
def test_recovered_elements_match_initial_orbit_at_different_phases(inc):
    a, e, mu = 9_000_000.0, 0.3, 2e14
    raan, argp = 5.4, 4.3
    T = period(a, mu)
    results = propagate_kepl(
        [0, T / 4, T / 2, T, 2.3 * T], a_value=a, e_value=e,
        mu_value=mu, initial_true_anomaly=0.7, inc=inc, raan=raan, argp=argp,
    )
    for result in results:
        elements = orbital_elements_from_state(result["r_eci"], result["v_eci"], mu=mu)
        assert elements["a"] == pytest.approx(a, rel=1e-12)
        assert elements["e"] == pytest.approx(e, abs=1e-12)
        assert elements["inc"] == pytest.approx(inc, abs=1e-12)
        assert elements["raan"] == pytest.approx(raan, abs=1e-12)
        assert elements["argp"] == pytest.approx(argp, abs=1e-12)
        difference = (elements["true_anomaly"] - result["true_anomaly"] + np.pi) % (2 * np.pi) - np.pi
        assert difference == pytest.approx(0, abs=1e-12)
        assert 0 <= elements["true_anomaly"] < 2 * np.pi


@pytest.mark.parametrize("e, inc", [(0, 0.7), (0.2, 0), (0.2, np.pi)])
def test_degenerate_orbits_report_undefined_angles(e, inc):
    r, v = PQW_to_ECI_transformation(0.7, a=9_000_000, e=e, inc=inc)
    elements = orbital_elements_from_state(r, v)
    assert elements["e"] == pytest.approx(e, abs=1e-12)
    assert elements["inc"] == pytest.approx(inc, abs=1e-12)
    assert np.isnan(elements["argp"])
    if e == 0:
        assert np.isnan(elements["true_anomaly"])
    else:
        assert elements["true_anomaly"] == pytest.approx(0.7, abs=1e-12)
    if inc == 0 or inc == np.pi:
        assert np.isnan(elements["raan"])
    else:
        assert np.isfinite(elements["raan"])


@pytest.mark.parametrize("anomaly", [0, np.pi, 2 * np.pi - 0.01])
def test_true_anomaly_at_apsides_and_before_wrap(anomaly):
    r, v = PQW_to_ECI_transformation(anomaly, a=9_000_000, e=0.3, inc=0.7)
    elements = orbital_elements_from_state(r, v)
    difference = (elements["true_anomaly"] - anomaly + np.pi) % (2 * np.pi) - np.pi
    assert difference == pytest.approx(0, abs=1e-12)
    assert 0 <= elements["true_anomaly"] < 2 * np.pi


def test_recovered_elements_reject_unbound_or_radial_states():
    with pytest.raises(ValueError, match="bound"):
        orbital_elements_from_state([7_000_000, 0, 0], [0, 20_000, 0])
    with pytest.raises(ValueError, match="nonzero"):
        orbital_elements_from_state([7_000_000, 0, 0], [1000, 0, 0])


def test_element_history_unwraps_raan_without_changing_perigee_branch():
    results = []
    for raan, argp in [(359, 269), (0, 270), (1, 271)]:
        r, v = PQW_to_ECI_transformation(
            0.7, a=9_000_000, e=0.2, inc=0.7,
            raan=np.radians(raan), argp=np.radians(argp),
        )
        results.append({"r_eci": r, "v_eci": v})
    history = element_history(results)
    np.testing.assert_allclose(np.degrees(history["raan"]), [359, 360, 361], atol=1e-10)
    np.testing.assert_allclose(np.degrees(history["argp"]), [269, 270, 271], atol=1e-10)


def test_undefined_initial_perigee_does_not_hide_later_defined_values():
    results = []
    for e, argp in [(0, 269), (0.01, 270), (0.02, 271)]:
        r, v = PQW_to_ECI_transformation(
            0.7, a=9_000_000, e=e, inc=0.7, argp=np.radians(argp)
        )
        results.append({"r_eci": r, "v_eci": v})
    history = element_history(results)
    assert np.isnan(history["argp"][0])
    np.testing.assert_allclose(np.degrees(history["argp"][1:]), [270, 271], atol=1e-10)
