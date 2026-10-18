"""
Example usage of the orbit propagation library.
"""

import sys
from math import pi
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import propagate, period, time_steps, constants

# Calculate orbital period
T = period(constants.a)
print(f"Orbital period: {T:.2f} seconds ({T/3600:.2f} hours)")

# Generate time steps for propagation
steps = time_steps(T, step=constants.step)
print(f"Number of time steps: {len(steps)}")

# Propagate orbit
results = propagate(steps)

# Display results for first few time steps
print("\nFirst 5 propagation results:")
for result in results[:5]:
    print(
        f"  Time: {result['time']:6.0f}s | Distance: {result['distance']/1e6:7.2f} Mm | Speed: {result['speed']:7.0f} m/s"
    )

# Each result also contains the position and velocity vectors in the ECI frame.
print("\nFirst position (meters):", results[0]["r_eci"])
print("First velocity (m/s):", results[0]["v_eci"])

# To start somewhere other than periapsis, provide an initial angle in radians.
# For example, pi / 2 radians is 90 degrees.
initial_state = propagate([0], initial_true_anomaly=pi / 2)[0]
print("\nPosition when starting at 90 degrees (meters):", initial_state["r_eci"])
