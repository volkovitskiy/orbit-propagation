"""Compare RK4 J2 precession with the analytical average drift."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import constants, period, propagate_rk4
from orbit.j2_gravity import argp_dot, raan_dot

# Change these settings to try another orbit.
NUMBER_OF_ORBITS = 100
STEPS_PER_ORBIT = 600
a = 9_000_000.0  # meters
e = 0.2
mu = constants.mu
inclinations = [40, 100]  # degrees: prograde and retrograde
initial_raan = np.radians(30)
initial_argp = np.radians(60)
initial_true_anomaly = np.radians(40)


def main():
    Path("figures").mkdir(exist_ok=True)
    T = period(a, mu)
    times = np.linspace(0, NUMBER_OF_ORBITS * T, NUMBER_OF_ORBITS * STEPS_PER_ORBIT + 1)
    orbits_elapsed = times / T
    print(f"RK4 time step: {T / STEPS_PER_ORBIT:.2f} seconds")

    figure, axes = plt.subplots(2, 2, figsize=(11, 7))

    for row, inclination in enumerate(inclinations):
        inc = np.radians(inclination)
        print(f"Propagating {NUMBER_OF_ORBITS} orbits at i = {inclination} degrees...")
        results = propagate_rk4(
            times,
            a_value=a,
            e_value=e,
            mu_value=mu,
            initial_true_anomaly=initial_true_anomaly,
            inc=inc,
            raan=initial_raan,
            argp=initial_argp,
            include_j2=True,
        )

        raan_values = []
        argp_values = []

        # Recover the angles from each propagated position and velocity.
        for result in results:
            r = result["r_eci"]
            v = result["v_eci"]
            h = np.cross(r, v)
            node = np.cross([0, 0, 1], h)
            e_vector = np.cross(v, h) / mu - r / np.linalg.norm(r)

            raan = np.arctan2(node[1], node[0])
            argp = np.arctan2(
                np.dot(np.cross(node, e_vector), h / np.linalg.norm(h)),
                np.dot(node, e_vector),
            )
            raan_values.append(raan)
            argp_values.append(argp)

        # Keep the angles continuous when they pass through +/- pi.
        raan_values = np.unwrap(raan_values)
        argp_values = np.unwrap(argp_values)
        # Match the chosen starting angles, including values above 180 degrees.
        raan_values = raan_values - raan_values[0] + initial_raan
        argp_values = argp_values - argp_values[0] + initial_argp

        raan_rate = raan_dot(a=a, e=e, mu=mu, inc=inc)
        argp_rate = argp_dot(a=a, e=e, mu=mu, inc=inc)
        predicted_raan = initial_raan + raan_rate * times
        predicted_argp = initial_argp + argp_rate * times

        # Fit a straight line to measure the average drift in the RK4 results.
        measured_raan_rate = np.polyfit(times, raan_values, 1)[0]
        measured_argp_rate = np.polyfit(times, argp_values, 1)[0]
        print("  Average rates in degrees/day (RK4 / analytical):")
        print(
            f"  RAAN: {np.degrees(measured_raan_rate) * 86400:.6f} / "
            f"{np.degrees(raan_rate) * 86400:.6f}"
        )
        print(
            f"  Perigee: {np.degrees(measured_argp_rate) * 86400:.6f} / "
            f"{np.degrees(argp_rate) * 86400:.6f}"
        )

        axes[row, 0].plot(orbits_elapsed, np.degrees(raan_values), label="RK4 + J2")
        axes[row, 0].plot(
            orbits_elapsed, np.degrees(predicted_raan), "--", label="Analytical average"
        )
        axes[row, 0].set_title(f"RAAN, i = {inclination} degrees")
        axes[row, 0].set_ylabel("RAAN (degrees)")

        axes[row, 1].plot(orbits_elapsed, np.degrees(argp_values), label="RK4 + J2")
        axes[row, 1].plot(
            orbits_elapsed, np.degrees(predicted_argp), "--", label="Analytical average"
        )
        axes[row, 1].set_title(f"Argument of perigee, i = {inclination} degrees")
        axes[row, 1].set_ylabel("Argument of perigee (degrees)")

        for axis in axes[row]:
            axis.set_xlabel("Elapsed time (orbits)")
            axis.set_xlim(0, NUMBER_OF_ORBITS)
            axis.grid(True)
            axis.legend()

    figure.suptitle("J2 validation: numerical angles and analytical predictions")
    figure.tight_layout()
    figure.savefig("figures/j2_validation.png", dpi=150)
    print("Saved graph to figures/j2_validation.png")
    plt.show()


if __name__ == "__main__":
    main()
