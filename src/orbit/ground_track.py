import numpy as np

from . import constants
from .rotations import rotation_z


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
