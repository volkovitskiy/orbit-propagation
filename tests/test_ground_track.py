import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import constants, eci_to_lat_lon, period, propagate_kepl


def test_initial_earth_angle_changes_longitude():
    latitude, longitude = eci_to_lat_lon(
        [7_000_000, 0, 7_000_000], 0, initial_earth_angle=np.pi / 2
    )
    assert latitude == pytest.approx(45)
    assert longitude == pytest.approx(-90)


def test_earth_rotation_moves_fixed_inertial_position_west():
    quarter_day = (2 * np.pi / constants.earth_rotation_rate) / 4
    latitude, longitude = eci_to_lat_lon([7_000_000, 0, 0], quarter_day)
    assert latitude == pytest.approx(0)
    assert longitude == pytest.approx(-90)


def test_geostationary_two_body_orbit_has_fixed_ground_track():
    # Match orbital angular velocity to Earth's rotation rate.
    a = (constants.mu / constants.earth_rotation_rate**2) ** (1 / 3)
    T = period(a, constants.mu)
    results = propagate_kepl(
        np.linspace(0, T, 25), a_value=a, e_value=0,
        initial_true_anomaly=np.radians(30), inc=0, raan=0, argp=0,
    )
    for result in results:
        latitude, longitude = eci_to_lat_lon(result["r_eci"], result["time"])
        assert latitude == pytest.approx(0, abs=1e-10)
        assert longitude == pytest.approx(30, abs=1e-10)


def test_inclined_orbit_latitude_range_and_longitude_wrapping():
    T = period(7_000_000, constants.mu)
    results = propagate_kepl(
        np.linspace(0, T, 101), a_value=7_000_000, e_value=0,
        initial_true_anomaly=0, inc=np.radians(40), raan=0, argp=0,
    )
    latitudes = []
    for result in results:
        latitude, longitude = eci_to_lat_lon(result["r_eci"], result["time"])
        latitudes.append(latitude)
        assert -180 <= longitude <= 180
    assert max(latitudes) == pytest.approx(40)
    assert min(latitudes) == pytest.approx(-40)
