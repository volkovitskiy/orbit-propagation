# Orbit Propagation

A beginner-friendly Python project for elliptical Earth orbits. It includes
analytical Kepler propagation, numerical RK4 and RK45 propagation, optional
J2 gravity, accuracy comparisons, and ground tracks on a world map.

## Setup

Open Anaconda Prompt, activate the environment you want to use, and open the
project directory. For the Anaconda base environment:

```bash
conda activate base
```

Run these commands from the directory containing this README:

```bash
python -m pip install -r requirements.txt
python -m pip install -e . --no-deps
```

The first command installs NumPy, SciPy, Matplotlib, Cartopy, and pytest.
The second makes the local `orbit` package available to Python. With an
editable installation, changes under `src/orbit` are available on the next run.
Use the same Python environment for installation, examples, and tests.
To check which interpreter you are using:

```bash
python -c "import sys; print(sys.executable)"
```

On this machine, Anaconda Python is at `C:\Users\Vlad\anaconda3\python.exe`.
If `python` in PowerShell points elsewhere, select Anaconda in your editor
or use the explicit path, for example:

```powershell
& 'C:\Users\Vlad\anaconda3\python.exe' -m pytest tests/ -q
```

Cartopy downloads and caches small Natural Earth datasets on the first map
run. Internet access is needed for that download; later runs use the cache.

## Run the Examples

Run these commands from the project directory. Each script opens a figure;
close the figure window to finish the script. Saved PNG files are written
to `figures/` inside the current working directory and overwritten when the
script runs again. Run from the repository root to keep all figures together.

| Command | What it shows | Saved figure |
|---|---|---|
| `python examples/plot_orbit.py` | One Kepler orbit in 3D and example state vectors | `orbit.png` |
| `python examples/compare_propagation.py` | Two-body RK4 and RK45 errors against Kepler | `propagation_errors.png` |
| `python examples/compare_j2_propagation.py` | Separate RK4 and RK45 figures comparing accuracy with and without J2 | `rk4_j2_comparison.png`, `rk45_j2_comparison.png` |
| `python examples/plot_conservation.py` | Relative two-body energy and angular-momentum errors for RK4 and RK45 | `conservation_errors.png` |
| `python examples/plot_orbital_elements.py` | Evolution of a, e, i, RAAN, and argument of perigee with and without J2 | `orbital_elements_j2.png` |
| `python examples/plot_j2_divergence.py` | ECI position divergence between two-body and J2 models | `j2_position_divergence.png` |
| `python examples/plot_j2_validation.py` | Numerical RAAN and perigee drift against analytical J2 averages | `j2_validation.png` |
| `python examples/plot_ground_track.py` | A ground track with coastlines and country borders | `ground_track.png` |
| `python examples/compare_j2_ground_tracks.py` | Ground tracks with and without J2 after seven days | `j2_ground_track_comparison.png` |

### Two-Body Accuracy Comparison

`compare_propagation.py` runs for **100 initial orbital periods** with
`dt = 10, 30, 60, 120` seconds. Edit `NUMBER_OF_ORBITS` and `TIME_STEPS` at
the top of the script to change the experiment.

Both numerical methods are compared with the analytical Kepler solution at
matching times. Position error is `np.linalg.norm(r_numerical - r_kepler)`
in meters; velocity error is `np.linalg.norm(v_numerical - v_kepler)` in m/s.
The script prints final and maximum errors and plots four panels: methods
by row, position and velocity by column. Each column shares a vertical scale.

RK4 takes one fixed step between consecutive output times. RK45 chooses its
own internal steps, with `max_step=dt`, `rtol=1e-10`, and `atol=1e-8`.
Its steps can be smaller than dt, so different dt limits can produce similar
RK45 curves. All runs integrate continuously without restarting each orbit.
The final interval may be shorter to reach the exact end time.

Error is measured at each elapsed time, not added to all previous errors.
It can rise and fall within an orbit. Logarithmic plots omit zero errors
without changing the calculated values.

### Accuracy With and Without J2

`compare_j2_propagation.py` is a shortcut that calls `compare_propagation.py`
with `include_j2=True`. It also uses **100 initial orbital periods** and
`dt = 10, 30, 60, 120` seconds. Edit `NUMBER_OF_ORBITS`, `TIME_STEPS`, and
the reference settings near the top of `compare_propagation.py`.
Setting `INCLUDE_J2 = True` there enables the same comparison directly.

The script creates **two separate figures**, one for RK4 and one for RK45.
Each figure has four panels: **without J2** on the top row and **with J2** on
the bottom row, with position on the left and velocity on the right. The two
gravity models are plotted separately to avoid overlapping curves. Colors
identify dt consistently. Vertical axes scale automatically; position panels share one scale across
both figures and velocity panels share another. The printed summaries include
final and maximum differences. The output files are `rk4_j2_comparison.png`
and `rk45_j2_comparison.png`, replacing the previous combined figure.

Without J2, the reference is the analytical Kepler solution. With J2, the
reference is a more strictly controlled RK45 run:

```python
REFERENCE_MAX_STEP = 10  # seconds
REFERENCE_RTOL = 1e-13
REFERENCE_ATOL = 1e-11
```

The RK4 and ordinary RK45 runs use the same J2 acceleration as the reference.
Ordinary RK45 retains `rtol=1e-10` and `atol=1e-8`, with `max_step=dt`.
Smaller tolerances ask SciPy to control its estimated local error more
strictly; they do not guarantee an exact final position error.

The script checks the J2 reference automatically by repeating it with a
5-second maximum step. The maximum position and velocity changes must each
be below **1% of the corresponding maximum RK4 difference at the smallest dt**.
For example, a 67 m maximum RK4 position difference gives a 0.67 m target
for the reference refinement. A failed check appears in the terminal and
figure title. The target is relative to RK4, not an absolute 1% accuracy
guarantee for every curve. Even a passing check does not establish exact
errors or resolve RK45 differences below the reference uncertainty.

Use the default settings to run the check; no manual acceptance step is
required. The full experiment can take several minutes. Each propagation
runs continuously to the exact final time, and position/velocity differences
are calculated at matching times in meters and m/s.

### Energy and Angular-Momentum Conservation

```bash
python examples/plot_conservation.py
```

This uses the pure two-body model for both RK4 and RK45. Defaults are
`NUMBER_OF_ORBITS = 100` and `TIME_STEP = 60` seconds, editable at the top.
The RK45 maximum step equals `TIME_STEP`; the orbital elements come from
`initial_conditions.py`. Both runs start at time zero and propagate continuously to
the exact final time.

For each state, the script calculates specific orbital energy
`energy = np.dot(v, v) / 2 - mu / np.linalg.norm(r)` and specific angular-momentum
magnitude `h = np.linalg.norm(np.cross(r, v))`. The initial values are taken
from the state at time zero. The two plotted quantities are dimensionless:

- Signed relative energy error: `(energy - initial_energy) / abs(initial_energy)`.
- Absolute relative angular-momentum error: `abs(h - initial_h) / initial_h`.

The four panels have methods by row and quantities by column, with shared
vertical scales within each column. Energy uses a symmetric logarithmic
scale, linear between -1e-12 and +1e-12, to retain negative errors and zero.
Angular-momentum error uses a logarithmic scale and omits zero samples only
from the plot. The script prints final and maximum absolute relative errors
and saves `conservation_errors.png`. These conservation checks are for
two-body gravity; they do not interpret the two-body energy or total angular
momentum as conserved quantities in the J2 model.

### Orbital Elements With and Without J2

```bash
python examples/plot_orbital_elements.py
```

This propagates the same initial state with RK45 twice, with J2 disabled and
enabled. Edit `NUMBER_OF_DAYS` (default 7) and `TIME_STEP` (default 60 seconds)
at the top. Both runs use matching output times and `max_step=TIME_STEP`.
The five panels show semi-major axis in kilometers, eccentricity, inclination,
RAAN, and argument of perigee in degrees. Angles are unwrapped to avoid
artificial jumps at 360 degrees. The script saves `orbital_elements_j2.png`
and prints initial, final, minimum, and maximum values in the plotted units.

The elements are recovered from each position and velocity vector using
`orbital_elements_from_state(position, velocity, mu)`. It returns a dictionary
with `a` (meters), `e` (dimensionless), and `inc`, `raan`, `argp`, and
`true_anomaly` (radians). Defined angles are in [0, 2*pi). These are
instantaneous, or osculating, two-body elements, rather than averaged J2
elements. Short-period variations in a, e, and i are expected with J2; they
should not be read as numerical conservation errors. The default inclination
of 63.4 degrees is near the critical inclination, so average argument-of-perigee
drift is small. Undefined angles are NaN: RAAN for equatorial orbits,
argument of perigee for circular/equatorial orbits, and true anomaly for
circular orbits. True anomaly is defined for eccentric equatorial orbits;
the plot labels entirely undefined angle histories instead of inventing values.

### Position Divergence Caused by J2

```bash
python examples/plot_j2_divergence.py
```

This runs RK45 twice from identical initial conditions: once with two-body
gravity and once with J2 enabled. Edit `NUMBER_OF_DAYS` (default 7) and
`TIME_STEP` (default 60 seconds) at the top. Orbital elements come from
`initial_conditions.py`. Both runs integrate continuously at matching output times,
including time zero and the exact final time, with `max_step=TIME_STEP`.

The plotted value is `np.linalg.norm(r_j2 - r_two_body) / 1000`, in kilometers,
against elapsed days. The script saves `j2_position_divergence.png` and
prints the final and maximum sampled position differences, with the time of
the maximum. This is the three-dimensional ECI separation between the two
model predictions, not a ground-surface distance or an estimate of numerical
integration error. It includes both orientation and orbital-phase differences
caused by J2, so it can rise and fall within an orbit rather than growing
monotonically. It does not measure either model against a real satellite.

### Analytical J2 Validation

`plot_j2_validation.py` compares RAAN and argument of perigee recovered from
RK4 state vectors with first-order analytical J2 drift predictions:

```python
predicted_raan = initial_raan + raan_rate * times
predicted_argp = initial_argp + argp_rate * times
```

It uses a separate test orbit: **a = 9,000 km**, **e = 0.2**, and inclinations
of **40° and 100°**, over **100 initial orbital periods** with **600 RK4 steps
per period**. Edit these values and the initial angles at the top of the
script. It prints measured and predicted average drift rates in degrees/day.

The analytical formulas describe average drift, so short-period oscillations
around the predicted lines are expected. This validates long-term angular
trends, rather than providing a complete analytical J2 position and velocity
solution. The numerical accuracy comparison and analytical drift validation
check different aspects of the implementation.

### Ground Tracks

`plot_ground_track.py` uses RK45 with J2 for **three initial orbital periods**.
Edit `NUMBER_OF_ORBITS`, `TIME_STEP` (default 60 seconds), `INCLUDE_J2`, and
`START_TIME` at the top of `plot_ground_track.py`. The starting date must include a timezone:

```python
from datetime import datetime, timezone

START_TIME = datetime(2026, 10, 31, 0, 0, tzinfo=timezone.utc)
```

`compare_j2_ground_tracks.py` is a shortcut for `plot_ground_track.py` with
`compare_j2=True`. It uses RK45 twice from the same initial state,
with J2 disabled and enabled. Edit `NUMBER_OF_DAYS` (default 7), `TIME_STEP`
(default 60 seconds), and `START_TIME` in `plot_ground_track.py`.
Setting `COMPARE_J2 = True` there enables the same comparison directly. Both runs propagate through the
entire duration; the map shows only the final initial-orbital-period interval
to keep it readable. If the duration is shorter than one period, it shows
the entire run. The displayed hour count is rounded, so the default label
says **Final 12 hours**. Blue solid lines show two-body gravity, orange dashed
lines include J2, and dots mark the final positions. This comparison shows
the physical effect of J2, rather than numerical integration error.

Both map examples convert ECI positions into Earth-fixed coordinates using
Earth's rotation, then calculate geocentric latitude and longitude on a
spherical Earth. Longitude is positive eastward and latitude is positive
northward. Lines break at ±180° longitude to avoid drawing across the map.

The starting Greenwich angle uses the approximate
[USNO sidereal-time formula](https://aa.usno.navy.mil/faq/GAST). The model
uses UTC in place of UT1 and a constant rotation rate during propagation.
Interpret the orbit's ECI axes as the mean equator and equinox at the start
date, held fixed during the run. Precession, nutation, polar motion, and
ellipsoidal/geodetic latitude are omitted. This is not a precise conversion
of arbitrary J2000 coordinates; see the
[ESA frame transformation explanation](https://gssc.esa.int/navipedia/index.php?title=Transformation_between_Celestial_and_Terrestrial_Frames)
for the full transformation. Changing the date sets Earth's starting
orientation; it does not retrieve a satellite's real orbit.

## Use the Package

After installation, a simple propagation looks like this:

```python
from orbit import constants, initial_conditions, period, time_steps, propagate_kepl

T = period(initial_conditions.a, constants.mu)
times = [0] + time_steps(T, step=60)
results = propagate_kepl(times)

print(results[0]["r_eci"])  # Position in meters.
print(results[0]["v_eci"])  # Velocity in m/s.
```

`time_steps(T, step)` excludes zero and includes T exactly. Prepend `[0]`
when you want the initial state in the output.

All three propagators accept `time_values` (elapsed seconds) and these
optional orbital arguments, whose orbit defaults come from `initial_conditions.py`
and gravitational parameter comes from `constants.py`:
`a_value`, `e_value`, `mu_value`, `initial_true_anomaly`, `inc`, `raan`, `argp`.
Use meters, seconds, and radians. The initial true anomaly (`f0` in the
initial conditions) specifies the position along the orbit at time zero.

| Function | Model and additional options |
|---|---|
| `propagate_kepl(time_values, ...)` | Analytical elliptical two-body solution; no J2 |
| `propagate_rk4(time_values, ..., include_j2=False)` | Fixed-step numerical propagation, optionally with J2 |
| `propagate_rk45(time_values, ..., max_step=np.inf, include_j2=False, rtol=1e-10, atol=1e-8)` | Adaptive numerical propagation, optionally with J2 |

The `...` above represents the common orbital arguments, not literal Python
syntax for a call. For example:

```python
import numpy as np
from orbit import propagate_rk4, propagate_rk45

times = [0, 60, 120]
rk4_results = propagate_rk4(times, inc=np.radians(45), include_j2=True)
rk45_results = propagate_rk45(
    times, inc=np.radians(45), include_j2=True, max_step=60,
)
```

Numerical times must be finite, nonnegative, and increasing. RK4 also accepts
repeated times; RK45 requires strictly increasing times. Choose small output
intervals for RK4 because each interval is one integration step. RK45's
`rtol` and `atol` must be finite positive scalars; `max_step` must be positive
and may be infinity.

Every result contains `time`, `r_eci`, `v_eci`, `distance`, and `speed`.
Only Kepler results also contain `mean_anomaly`, `eccentric_anomaly`, and
`true_anomaly`. Both numerical methods use the same J2 acceleration when
enabled; J2 is off by default. The ECI z-axis is aligned with Earth's spin
axis. Atmospheric drag is not implemented.

Other useful functions:

| Function | Result |
|---|---|
| `period(a, mu)` | Two-body orbital period in seconds |
| `distance(a, true_anomaly_value, e)` | Distance from Earth's center in meters |
| `speed(distance_value, a, mu)` | Two-body speed in m/s |
| `greenwich_angle(start_time)` | Approximate starting Greenwich angle in radians; requires a timezone-aware datetime |
| `eci_to_lat_lon(position, time, initial_earth_angle=0)` | Geocentric latitude and longitude in degrees; the default angle aligns Greenwich with the ECI x-axis at time zero |
| `orbital_elements_from_state(position, velocity, mu)` | Instantaneous a, e, inc, raan, argp, and true_anomaly; meters/radians, with NaN for undefined angles |

## Default Orbit

Edit `src/orbit/initial_conditions.py` before running a script to change the
default orbit. Earth parameters are kept separately in `src/orbit/constants.py`.
Choose integration timesteps in each example using `TIME_STEP` or `TIME_STEPS`. The analytical J2 validation example instead defines its test
orbit at the top of its own file.

| Parameter | Current value |
|---|---|
| Semi-major axis, `a` | 26,600 km |
| Eccentricity, `e` | 0.7 |
| Gravitational parameter, `mu` | 3.986 × 10¹⁴ m³/s² |
| Initial true anomaly, `f0` | 0° |
| Inclination, `inc` | 63.4° |
| RAAN, `raan` | 30° |
| Argument of perigee, `argp` | 270° |
| Typical example time step, `TIME_STEP` | 60 seconds |
| Earth radius | 6,378 km |
| Earth rotation rate | 7.2921150 × 10⁻⁵ rad/s |
| J2 coefficient | 1.08263 × 10⁻³ |

Distances are stored in meters and angles in radians in the code, even when
the table and plots display kilometers or degrees.

Reusable calculations live in `src/orbit/analysis.py`: `conservation_errors`,
`element_history`, and `calculate_errors`. The examples call these functions
and draw the figures; the tests import the calculations directly.

The scientific report outline is in `report/README.md`. Keep explanations of
results there and use this README for setup and running the experiments.

## Tests

Run with the same Anaconda environment used for the examples:

```bash
python -m pytest tests/ -q
```

The tests cover Kepler propagation and recovered orbital elements, numerical
accuracy and convergence, J2 average drift, RK45 options and input checks,
Greenwich-angle and ground-track conversion, orbital-element recovery,
conservation-error calculations, and a short combined comparison.
The long 100-orbit accuracy experiments are separate scripts, not part of
the normal test command.

## Project Structure

```text
src/orbit/
    constants.py       Physical Earth parameters
    initial_conditions.py  Default example orbital elements
    propagation.py     Kepler, RK4, and RK45 propagators
    rk4_integrator.py             One classical RK4 integration step
    j2_gravity.py              J2 acceleration and analytical average drift rates
    ground_track.py    Greenwich angle and latitude/longitude conversion
    elements.py        Recover instantaneous elements from a state vector
    analysis.py        Conservation errors, element histories, and state errors
    orbit.py           Orbital geometry, state conversion, and acceleration
    anomalies.py       Mean, eccentric, and true anomalies
    rotations.py       Rotation matrices
    utils.py           Output-time generation
examples/              Runnable plots and comparisons
tests/                 Automated tests
notebooks/             Notebook experiments
figures/               Generated PNG plots
report/                Scientific report outline and future results
requirements.txt       Dependencies for examples and tests
pyproject.toml         Package configuration
```
