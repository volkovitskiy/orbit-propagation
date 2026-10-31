import numpy as np

# Orbital mechanics constants
a = 26600 * 10**3  # Semi-major axis (meters)
e = 0.7  # Eccentricity
mu = 3986 * 10**11  # Earth's standard gravitational parameter (m^3/s^2)
step = 60  # Time step (seconds)
earth_radius = 6378 * 10**3
earth_rotation_rate = 7.2921150e-5  # radians per second
f0 = np.radians(0)  # radians
inc = np.radians(63.4)  # inclination
raan = np.radians(30)  # right ascension of ascending node
argp = np.radians(270)  # argument of periapse
J2 = 1.08263 * 10**-3
