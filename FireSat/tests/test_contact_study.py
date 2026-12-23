import numpy as np

from FireSat.contact_study import DAY, contact_windows, elevation, merge_windows, statistics
from FireSat.compare_finland_orbits import constants


def test_elevation_overhead_and_horizon():
    station = ("test", 0, 0, 0)
    horizon_lon = np.degrees(np.arccos(constants.earth_radius / (constants.earth_radius + 450000)))
    result = elevation(np.array([[0, 0, 450000], [0, horizon_lon, 450000]]), station)
    np.testing.assert_allclose(result, [90, 0], atol=1e-8)


def test_crossings_and_boundary_clipping():
    times = np.arange(5) * 2
    assert contact_windows(times, np.array([12, 8, 8, 12, 12])) == [(0, 2), (6, 8)]
    assert contact_windows(times, np.zeros(5)) == []
    assert contact_windows(times, np.array([0, 0, 0, 0, 12])) == []


def test_union_daily_split_and_gaps():
    windows = merge_windows([(DAY - 10, DAY + 10), (DAY, DAY + 20), (2 * DAY - 10, 2 * DAY)])
    daily, values = statistics(windows, 2 * DAY)
    np.testing.assert_allclose(daily, [10, 30])
    assert values[0] == 2
    assert values[-1] == DAY - 10
    assert statistics([], 2 * DAY)[1][-1] == 2 * DAY
