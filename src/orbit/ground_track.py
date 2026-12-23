from datetime import datetime, timezone

import numpy as np

from . import constants
from .rotations import rotation_z


def greenwich_angle(start_time):
    """Return approximate Greenwich mean sidereal angle in radians (0 to 2*pi).

    start_time must be a timezone-aware datetime. UTC approximates UT1 here.
    """
    if start_time.utcoffset() is None:
        raise ValueError("start_time must include a timezone")

    utc_time = start_time.astimezone(timezone.utc)
    midnight = utc_time.replace(hour=0, minute=0, second=0, microsecond=0)
    reference_time = datetime(2000, 1, 1, 12, tzinfo=timezone.utc)
    days = (midnight - reference_time).total_seconds() / 86400
    hours = (utc_time - midnight).total_seconds() / 3600
    centuries = (days + hours / 24) / 36525

    # USNO approximate GMST formula, with UTC used in place of UT1:
    # https://aa.usno.navy.mil/faq/GAST
    sidereal_hours = (
        6.697375 + 0.065709824279 * days + 1.0027379 * hours + 0.0000258 * centuries**2
    ) % 24
    return np.radians(sidereal_hours * 15)


def eci_to_lat_lon(position, time, initial_earth_angle=0):
    """Return latitude and longitude in degrees, assuming a spherical Earth.

    Position is an ECI vector in meters; time is elapsed seconds.
    initial_earth_angle is the angle in radians from the ECI x-axis to
    Greenwich at time zero. Zero aligns the two axes at the start.
    """
    earth_angle = initial_earth_angle + constants.earth_rotation_rate * time
    position_ecef = rotation_z(-earth_angle) @ position
    x, y, z = position_ecef

    latitude = np.degrees(np.arctan2(z, np.hypot(x, y)))
    longitude = np.degrees(np.arctan2(y, x))
    return latitude, longitude


def ground_track_coordinates(results, initial_earth_angle=0):
    """Return latitude and longitude arrays in degrees for propagation results."""
    latitudes = []
    longitudes = []
    for result in results:
        latitude, longitude = eci_to_lat_lon(
            result["r_eci"], result["time"], initial_earth_angle
        )
        latitudes.append(latitude)
        longitudes.append(longitude)
    return np.array(latitudes), np.array(longitudes)


def split_ground_track(latitudes, longitudes):
    """Return (latitude, longitude) segments split at jumps over 180 degrees.

    The input coordinates must be matching one-dimensional arrays in degrees.
    Empty tracks produce no segments.
    """
    latitudes = np.asarray(latitudes)
    longitudes = np.asarray(longitudes)
    if latitudes.ndim != 1 or longitudes.ndim != 1 or latitudes.shape != longitudes.shape:
        raise ValueError("Latitudes and longitudes must be matching one-dimensional arrays")
    if len(longitudes) == 0:
        return []
    jumps = np.flatnonzero(np.abs(np.diff(longitudes)) > 180) + 1
    return list(zip(np.split(latitudes, jumps), np.split(longitudes, jumps)))
