# Orbit Propagation

A Python library for orbital propagation and analysis using Kepler's equations and the vis-viva equation.

## Project Structure

```
orbit_propagation/
├── src/orbit/              # Main package
│   ├── constants.py        # Orbital parameters
│   ├── propagation.py      # Core propagation logic
│   ├── anomalies.py        # Mean/eccentric/true anomaly calculations
│   ├── orbit.py            # Orbital mechanics (distance, speed)
│   └── utils.py            # Utility functions
├── tests/                  # Unit tests
├── examples/               # Example usage
├── notebooks/              # Jupyter notebooks for exploration
└── pyproject.toml          # Project configuration
```

## Installation

```bash
pip install -r requirements.txt
```

## Usage

### Quick Start

```python
from orbit import propagate_kepl, period, time_steps, constants

# Calculate orbital period
T = period(constants.a)

# Generate time steps
steps = time_steps(T, step=constants.step)

# propagate_kepl orbit
results = propagate_kepl(steps)
```

Each result contains `time`, the three anomalies, `distance` in meters,
`speed` in m/s, and the 3D vectors `r_eci` (meters) and `v_eci` (m/s).
Times are elapsed seconds from the initial position. All angles are radians.

To start at a different position or change the orbit orientation:

```python
import numpy as np

results = propagate_kepl(
    [0, 60, 120],
    initial_true_anomaly=np.radians(90),
    inc=np.radians(45),
    raan=np.radians(30),
    argp=np.radians(60),
)
print(results[0]["r_eci"])
print(results[0]["v_eci"])
```

The numerical RK4 and RK45 propagators can also include Earth's J2 gravity term. It is
off by default, so existing calls keep the two-body model:

```python
from orbit import propagate_rk4, propagate_rk45

results = propagate_rk4([0, 60, 120], include_j2=True)
results_rk45 = propagate_rk45([0, 60, 120], include_j2=True, max_step=60)
```

Both methods use the same J2 acceleration. RK4 takes one step between output
times, while RK45 chooses its own steps, limited by `max_step`. To compare
their numerical accuracy with J2, enable J2 in both methods.

`propagate_kepl` remains the analytical two-body solution and does not include
J2. J2 calculations assume the ECI z-axis is aligned with Earth's rotation
axis.

The defaults for these angles are defined in `constants.py`; `f0` is the
initial true anomaly. Kepler propagation uses an elliptical two-body orbit.

### Run Tests

```bash
pytest tests/
```

### Compare Propagation Methods

Run the numerical comparison and plot the accumulated position and velocity
errors over 100 orbits:

```bash
python examples/compare_propagation.py
```

The script compares RK4 and RK45 with the Keplerian propagator, using time
steps of 10, 30, 60, and 120 seconds. You can change the orbit count and time
steps near the top of `examples/compare_propagation.py`. Position error is the
distance between the numerical and Keplerian position vectors, in meters;
velocity error is the distance between their velocity vectors, in m/s. The
plots show these errors at each time, so they can rise and fall as the orbit
continues. The script saves `propagation_errors.png` in the current directory
and also opens the plot.

RK4 takes each listed time step directly. RK45 is adaptive and uses the listed
step as a maximum; its internal steps can be smaller to satisfy its error
tolerances. As a result, RK45 curves for different maximum steps can look
similar when its tolerances already require smaller steps.

### Plot J2 Validation

```bash
python examples/plot_j2_validation.py
```

This plots RAAN and argument of perigee from RK4 with J2 alongside their
analytical average predictions over 100 orbits. It uses eccentric orbits with
40-degree and 100-degree inclinations, similar to the J2 tests. You can edit
the settings at the top of the script. The script prints the measured and
predicted average drift rates and saves `j2_validation.png` in the current
directory. Small oscillations around the analytical lines are expected because
the formulas describe average drift.

### Plot the Ground Track

```bash
python examples/plot_ground_track.py
```

This plots latitude against longitude on a world map with coastlines and
country borders for three orbits using RK45 with J2.
It saves `ground_track.png` in the current directory and opens the figure.
Edit `number_of_orbits`, `step` (seconds), `include_j2`, and
`start_time` near the top of the script. The default start is
October 31, 2026 at 00:00 UTC. Set it with a timezone-aware datetime:

```python
from datetime import datetime, timezone

start_time = datetime(2026, 10, 31, 0, 0, tzinfo=timezone.utc)
```

The script calculates Greenwich's starting angle from this date and displays
the UTC start on the plot. The orbital elements describe the initial state
at this time; changing the date does not retrieve a satellite's real orbit.
Orbital elements come from
`src/orbit/constants.py`. Lines break at the longitude boundary to avoid
drawing across the plot when the satellite crosses 180 degrees.

The map uses Cartopy, included in `requirements.txt`. Install it into the
same Python environment you use to run the script:

```bash
python -m pip install -r requirements.txt
```

On the first run, Cartopy downloads small Natural Earth map datasets and
caches them for later use, so that first run needs internet access.

The conversion rotates ECI positions into the Earth-fixed frame using a
constant Earth rotation rate, then calculates latitude and longitude on a
spherical Earth. Longitude is positive eastward. The public helper
`greenwich_angle(start_time)` returns the approximate Greenwich mean sidereal
angle in radians using the [USNO sidereal-time formula](https://aa.usno.navy.mil/faq/GAST).
It accepts timezone-aware datetimes and converts them to UTC; datetimes without
a timezone are rejected. The example passes this angle to `eci_to_lat_lon`
through its existing `initial_earth_angle` argument.

This illustrative model uses UTC in place of UT1 and geocentric latitude.
Interpret the orbit's ECI axes as the mean equator and equinox at the start
date, held fixed during propagation. The conversion omits precession,
nutation, and polar motion; it is not a precise conversion of arbitrary
J2000 coordinates. See the [ESA frame transformation explanation](https://gssc.esa.int/navipedia/index.php?title=Transformation_between_Celestial_and_Terrestrial_Frames)
for the full transformation.

## Orbital Parameters

Default parameters (defined in `src/orbit/constants.py`):
- **a** (semi-major axis): 25,000 km
- **e** (eccentricity): 0.625
- **μ** (Earth's gravitational parameter): 3.986 × 10¹⁴ m³/s²
- **step** (time step): 60 seconds

## Key Functions

- `propagate_kepl(time_values, a, e, mu)` - propagate_kepl orbit over time
- `mean_anomaly(time, a, mu)` - Calculate mean anomaly
- `eccentric_anomaly(mean_anomaly, e)` - Solve Kepler's equation
- `true_anomaly(eccentric_anomaly, e)` - Calculate true anomaly
- `distance(a, true_anomaly, e)` - Calculate distance from Earth
- `speed(distance, a, mu)` - Calculate orbital speed
- `period(a, mu)` - Calculate orbital period
