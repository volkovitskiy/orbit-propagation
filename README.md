# Orbit propagation

I built this Python project to learn how to calculate a satellite's position and velocity. I started with Kepler's equation, then compared two numerical methods and studied how Earth's shape affects the orbit. I used the same code in [FireSat](FireSat/README.md) to estimate how often a satellite could observe different parts of Finland.

| One orbit around Earth | FireSat coverage over Finland |
|:---:|:---:|
| [![Satellite orbit in three dimensions, with Earth at one focus](docs/figures/orbit.png)](notebooks/01_kepler_propagation.ipynb) | [![Number of observation opportunities at 171 locations in Finland over 30 days](FireSat/figures/coverage_map.png)](FireSat/README.md) |

## Notebooks

Each notebook includes the equations, the Python functions I used and the results. You can read them on GitHub without installing Python.

| Notebook | Question |
|---|---|
| [1. Keplerian orbit propagation](notebooks/01_kepler_propagation.ipynb) | Where is the satellite four hours after it passes its closest point to Earth? |
| [2. Numerical orbit propagation](notebooks/02_numerical_propagation.ipynb) | How does the time step affect the accuracy of RK4 and RK45? |
| [3. J2 and ground tracks](notebooks/03_j2_and_ground_tracks.ipynb) | How much does Earth's slightly flattened shape change the predicted orbit over seven days? |

## What I found

### Numerical accuracy

I compared both methods with the Kepler solution over five orbits. I used a semi-major axis of 26,600 km and an eccentricity of 0.7. The table shows the distance between the numerical and analytical positions at the end of the fifth orbit.

| Output interval | RK4 position error | RK45 position error |
|---:|---:|---:|
| 10 s | 0.88 m | 0.0025 m |
| 30 s | 92.4 m | 0.47 m |
| 60 s | 1.99 km | 1.81 m |
| 120 s | 48.4 km | 1.94 m |

RK4 took one step between outputs. RK45 could take several smaller steps, which helped keep its error low at longer intervals. I did not compare run times.

![Position and velocity errors over five orbits for four output intervals](docs/figures/propagation_errors.png)

### Earth's shape and the orbit

I ran RK45 twice for seven days, starting from the same position and velocity. In the second run, I included J2, the main correction for Earth's flattened shape.

The orbital plane turned by about 0.8 degrees in seven days. The two models also placed the satellite at different points along the orbit. By the end, the predicted positions were **21,390 km apart**. This measures the difference between the models. I had no tracking data to check either prediction against.

![Changes in five orbital elements and the distance between the two predicted positions over seven days](docs/figures/j2_effects.png)

### FireSat

I compared orbits for a wildfire monitoring satellite using 171 locations in Finland. For the selected 450 km orbit, the camera could see at least one location in every 24-hour window I checked. Yet one location went **13.6 days** between observation opportunities.

The [FireSat study](FireSat/README.md) explains how I estimated camera coverage, compared revisit times and calculated contact times for two ground stations.

## Installation

I tested the project with Python 3.13 on Windows. From the repository root, create a virtual environment and activate it.

```bash
python -m venv .venv
```

- Windows PowerShell - `.\.venv\Scripts\Activate.ps1`
- macOS or Linux - `source .venv/bin/activate`

Install the project, plotting tools, tests and Jupyter in the same environment.

```bash
python -m pip install -r requirements.txt
python -m pip install -e . --no-deps
python -m pip install notebook ipykernel
python -m notebook notebooks/01_kepler_propagation.ipynb
```

Run the cells in order. The first map or Finland coverage calculation may need internet access while Cartopy downloads Natural Earth data.

## Running the examples and tests

```bash
python examples/plot_orbit.py
python examples/compare_propagation.py
python examples/compare_j2_effects.py
python examples/plot_ground_track.py
python -m pytest tests/ FireSat/tests/ -q
```

The scripts save plots in `figures/`. The full numerical comparison runs for 100 orbits, so its results differ from the five-orbit example above. The [usage guide](docs/usage.md) explains how to change the settings and call the functions in [src/orbit](src/orbit/).

## Assumptions and limitations

- The model covers circular and elliptical Earth orbits. It includes Earth's central gravity and optionally J2. It leaves out atmospheric drag and the gravity of the Sun and Moon.
- The ground track uses a spherical Earth, a constant rotation rate and an approximate Greenwich angle. Latitude is measured from Earth's centre and longitude is positive eastwards.
- FireSat estimates when a location falls within the camera's view. Clouds and actual fire detection are outside this calculation.

## AI usage

AI assisted with code refactoring, most of the plotting and automated testing code, and the preparation of the Jupyter notebooks.

## References

My main source for orbital mechanics was Matthew M. Peet's [AEE 462, Spacecraft Dynamics and Control](https://control.asu.edu/MAE462_frame.htm) at Arizona State University. The following lectures cover the topics in this project.

| Topic | ASU lectures |
|---|---|
| Conservation laws and elliptical orbits | 2 and 3 |
| [Kepler's equation](https://control.asu.edu/Classes/MAE462/462Lecture04.pdf), orbital planes and state vectors | 4, 6 and 7 |
| [Orbital perturbations](https://control.asu.edu/Classes/MAE462/462Lecture12.pdf) and Earth's shape | 12 and 13 |

I used the [US Naval Observatory's approximate sidereal time formula](https://aa.usno.navy.mil/faq/GAST) for the initial Greenwich angle, with UTC in place of UT1. The [SciPy documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html) describes the RK45 solver and its settings.

## License

[MIT License](LICENSE).
