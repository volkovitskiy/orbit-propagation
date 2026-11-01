import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import constants, eci_to_lat_lon, greenwich_angle, period, propagate_kepl


@pytest.mark.parametrize(
    "start_time, expected_degrees",
    [
        (datetime(2000, 1, 1, 12, tzinfo=timezone.utc), 280.46061837),
        (datetime(1987, 4, 10, 0, tzinfo=timezone.utc), 197.693195),
    ],
)
def test_greenwich_angle_matches_reference_values(start_time, expected_degrees):
    # J2000 reference angle and Meeus's 1987 sidereal-time example.
    assert np.degrees(greenwich_angle(start_time)) == pytest.approx(
        expected_degrees, abs=0.0001
    )


def test_greenwich_angle_uses_the_same_instant_in_different_timezones():
    utc_time = datetime(2026, 10, 31, 0, 0, tzinfo=timezone.utc)
    local_time = datetime(2026, 10, 31, 2, 0, tzinfo=timezone(timedelta(hours=2)))
    assert greenwich_angle(local_time) == pytest.approx(greenwich_angle(utc_time))


def test_greenwich_angle_rejects_time_without_timezone():
    with pytest.raises(ValueError, match="timezone"):
        greenwich_angle(datetime(2026, 10, 31))


def test_greenwich_angle_wraps_and_sets_ground_track_longitude():
    for year in [1987, 2000, 2026, 2050]:
        angle = greenwich_angle(datetime(year, 1, 1, tzinfo=timezone.utc))
        assert 0 <= angle < 2 * np.pi
        # An ECI vector pointing along the Greenwich meridian has longitude zero.
        position = 7_000_000 * np.array([np.cos(angle), np.sin(angle), 0])
        latitude, longitude = eci_to_lat_lon(position, 0, angle)
        assert latitude == pytest.approx(0, abs=1e-10)
        assert longitude == pytest.approx(0, abs=1e-10)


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
        np.linspace(0, T, 25),
        a_value=a,
        e_value=0,
        initial_true_anomaly=np.radians(30),
        inc=0,
        raan=0,
        argp=0,
    )
    for result in results:
        latitude, longitude = eci_to_lat_lon(result["r_eci"], result["time"])
        assert latitude == pytest.approx(0, abs=1e-10)
        assert longitude == pytest.approx(30, abs=1e-10)


def test_inclined_orbit_latitude_range_and_longitude_wrapping():
    T = period(7_000_000, constants.mu)
    results = propagate_kepl(
        np.linspace(0, T, 101),
        a_value=7_000_000,
        e_value=0,
        initial_true_anomaly=0,
        inc=np.radians(40),
        raan=0,
        argp=0,
    )
    latitudes = []
    for result in results:
        latitude, longitude = eci_to_lat_lon(result["r_eci"], result["time"])
        latitudes.append(latitude)
        assert -180 <= longitude <= 180
    assert max(latitudes) == pytest.approx(40)
    assert min(latitudes) == pytest.approx(-40)
