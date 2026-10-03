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
from orbit import propagate, period, time_steps, constants

# Calculate orbital period
T = period(constants.a)

# Generate time steps
steps = time_steps(T, step=constants.step)

# Propagate orbit
results = propagate(steps)
```

### Run Tests

```bash
pytest tests/
```

## Orbital Parameters

Default parameters (defined in `src/orbit/constants.py`):
- **a** (semi-major axis): 25,000 km
- **e** (eccentricity): 0.625
- **μ** (Earth's gravitational parameter): 3.986 × 10¹⁴ m³/s²
- **step** (time step): 60 seconds

## Key Functions

- `propagate(time_values, a, e, mu)` - Propagate orbit over time
- `mean_anomaly(time, a, mu)` - Calculate mean anomaly
- `eccentric_anomaly(mean_anomaly, e)` - Solve Kepler's equation
- `true_anomaly(eccentric_anomaly, e)` - Calculate true anomaly
- `distance(a, true_anomaly, e)` - Calculate distance from Earth
- `speed(distance, a, mu)` - Calculate orbital speed
- `period(a, mu)` - Calculate orbital period
