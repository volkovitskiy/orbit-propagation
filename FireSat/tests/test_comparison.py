import numpy as np
import pytest

from FireSat.compare_finland_orbits import baseline_orbits, camera_swath_km, distance_km, grid_points, metrics, pass_summary


def test_distance_is_zero_at_the_site():
    assert distance_km(60, 25, 60, 25) == pytest.approx(0)
    assert distance_km(61, 25, 60, 25) == pytest.approx(111.3, abs=1)


def test_camera_swath_increases_with_altitude():
    assert camera_swath_km(500) == pytest.approx(95.6, abs=0.2)
    assert camera_swath_km(450) < camera_swath_km(500) < camera_swath_km(550)


def test_state_array_matches_regular_propagation():
    from orbit import propagate_rk45

    times = [0, 60, 120]
    states = propagate_rk45(times, return_states=True)
    results = propagate_rk45(times)
    np.testing.assert_allclose(states[:, :3], [row["r_eci"] for row in results])
    np.testing.assert_allclose(states[:, 3:], [row["v_eci"] for row in results])


def test_grid_includes_small_edge_parts():
    from shapely.geometry import box

    # This region touches four cells, even though it contains no cell center.
    points = grid_points(box(0.9, 0.4, 1.1, 0.6))
    assert len(points) == 4
    assert all(0.9 <= lon <= 1.1 and 0.4 <= lat <= 0.6 for lat, lon in points)


def test_passes_and_gaps_include_window_edges():
    times = np.arange(7) * 3600
    assert pass_summary(times, [False, True, True, False, True, False, False]) == (2, 3)
    assert pass_summary(times, [False] * 7) == (0, 6)


def test_nine_baseline_cases():
    cases = baseline_orbits()
    assert len(cases) == 9
    assert {(c["family"], c["altitude_km"]) for c in cases} == {
        (family, altitude) for family in ("LEO", "Polar", "SSO")
        for altitude in (450, 500, 550)
    }


def test_coverage_and_rolling_zero_windows():
    times = np.arange(49) * 3600
    visits = np.zeros((2, len(times)), dtype=bool)
    visits[0, 24] = True
    result = metrics(times, visits)
    assert result["coverage_pct"] == 50
    assert result["longest_gap_h"] == 48
    assert result["unobserved_points"] == 1
    assert result["longest_observed_gap_h"] == 24
    assert result["windows_24h"] == 25
    assert result["zero_24h"] == 1  # [0, 24) excludes the sample at 24 h
    assert result["zero_48h"] == 0
