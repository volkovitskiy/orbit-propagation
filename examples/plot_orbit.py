"""
Plot a Kepler orbit in the ECI frame.
"""

import sys
from math import pi
from pathlib import Path

import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import initial_conditions

from orbit import propagate_kepl, period, time_steps, constants

# Edit the output interval here; orbital elements are in initial_conditions.py.
TIME_STEP = 60

# Calculate orbital period
T = period(initial_conditions.a)
print(f"Orbital period: {T:.2f} seconds ({T/3600:.2f} hours)")

# Generate time steps for propagation
steps = [0] + time_steps(T, step=TIME_STEP)
print(f"Number of time steps: {len(steps)}")

# propagate_kepl orbit
results = propagate_kepl(steps)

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
initial_state = propagate_kepl([0], initial_true_anomaly=pi / 2)[0]
print("\nPosition when starting at 90 degrees (meters):", initial_state["r_eci"])

# Collect the positions in kilometers for the plot.
x = []
y = []
z = []

for result in results:
    position = result["r_eci"]
    x.append(position[0] / 1000)
    y.append(position[1] / 1000)
    z.append(position[2] / 1000)

fig = plt.figure()
ax = fig.add_subplot(111, projection="3d")
ax.plot(x, y, z, label="Orbit")
ax.scatter(0, 0, 0, color="blue", label="Earth center")

ax.set_xlabel("X (km)")
ax.set_ylabel("Y (km)")
ax.set_zlabel("Z (km)")
ax.set_title("Orbit in the ECI frame")
ax.set_aspect("equal")
ax.legend()
Path("figures").mkdir(exist_ok=True)
fig.savefig("figures/orbit.png", dpi=150)
print("Saved figures/orbit.png")
plt.show()
