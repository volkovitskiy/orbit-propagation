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

## Quick Orbit Notebook

Open `notebooks/quick_orbit.ipynb` in VS Code or Jupyter and select your
Anaconda Python kernel. Run all cells from top to bottom. Edit the settings
cell and run all cells again to update the orbit summary, 3D orbit, and
ground track on a world map.

The settings use kilometers and degrees: semi-major axis, eccentricity,
inclination, RAAN, argument of perigee, and initial true anomaly. You can
also change the number of orbits, time interval in seconds, and UTC start
date.
Set `include_j2 = False` for Kepler propagation or `True` for RK45 with J2
(the current notebook setting).
The interval controls plotted samples and also limits RK45's internal step.
Plots appear inside the notebook.

To launch Jupyter from the project directory:

```bash
python -m notebook notebooks/quick_orbit.ipynb
```

If Jupyter is missing from your selected environment, install it with
`python -m pip install notebook ipykernel`. The other dependencies are in
`requirements.txt`. The first map run may need internet to cache map data.

## Propagator Experiments

Run these commands from the repository root. The scripts save PNGs in
`figures/` and open the plots. Rerunning a script replaces its figures.

| Command | What it shows |
|---|---|
| `python examples/compare_propagation.py` | RK4 and RK45 errors against Kepler, plus two-body conservation |
| `python examples/compare_j2_effects.py` | J2 effects on position and orbital elements, with analytical drift predictions |

The accuracy comparison runs for 100 initial orbital periods by default. Edit
`NUMBER_OF_ORBITS` and `TIME_STEPS` to change the experiment. RK4 uses each output
interval as an integration step. RK45 uses it as the maximum internal step
and can take smaller steps. Both are compared with Kepler at matching times
in `propagation_errors.png`.

`conservation_errors.png` uses the same two-body runs at 60 seconds when that
interval is available, or the smallest selected interval otherwise. It shows
signed relative specific energy error and absolute relative angular momentum
magnitude error. Set `INCLUDE_J2 = True` in the same script to also compare
both integrators against a tighter RK45 J2 reference. The script checks
reference stability by halving its maximum step and saves
`rk4_j2_comparison.png` and `rk45_j2_comparison.png`.

The J2 effects experiment runs RK45 from the same initial orbit with J2 off
and on for seven days by default. Edit `NUMBER_OF_DAYS` and `TIME_STEP` in the
script, or change the shared orbit in `src/orbit/initial_conditions.py`. The
six panels in `j2_effects.png` show 3D position separation, semi-major axis,
eccentricity, inclination, RAAN, and argument of perigee. Position separation
compares the two gravity models at matching times. The orbital elements are
instantaneous (osculating), so they include short-period variations. The
RAAN and perigee panels include the first-order secular predictions where the
starting angles are defined. The printed numerical rate is a straight-line
fit through the unwrapped samples. The default inclination is near the
critical inclination, where the expected perigee drift is small.

For additional views, `python examples/plot_orbit.py` draws a Kepler orbit in
3D, and `python examples/plot_ground_track.py` draws a world map. Set
`COMPARE_J2 = True` in the ground-track script to overlay the final orbit with
and without J2. The ground-track calculations use geocentric latitude and
east-positive longitude. Earth's starting angle uses the approximate
[USNO sidereal-time formula](https://aa.usno.navy.mil/faq/GAST), with UTC in place
of UT1 and a constant rotation rate. The inertial axes are the mean equator
and equinox at the start date. The model omits precession, nutation, polar
motion, and ellipsoidal latitude. Lines split at the date line.

## FireSat

The [FireSat study](FireSat/README.md) contains the Finland orbit scripts, tests, and generated results.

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
| `ground_track_coordinates(results, initial_earth_angle=0)` | Latitude and longitude arrays in degrees for propagation results |
| `split_ground_track(latitudes, longitudes)` | Latitude/longitude segment pairs split at longitude jumps over 180 degrees for plotting |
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
python -m pytest tests/ FireSat/tests/ -q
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
FireSat/               Finland wildfire imaging orbit study
tests/                 Automated tests
notebooks/             Notebook experiments
figures/               Generated PNG plots
report/                Scientific report outline and future results
requirements.txt       Dependencies for examples and tests
pyproject.toml         Package configuration
```
