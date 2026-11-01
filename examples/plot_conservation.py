"""Check two-body energy and angular-momentum conservation with RK4 and RK45."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import constants, period, propagate_rk4, propagate_rk45, time_steps


# Edit these settings. Orbital elements come from constants.py.
NUMBER_OF_ORBITS = 100
TIME_STEP = 60  # seconds; fixed RK4 step and maximum RK45 step


def conservation_errors(results, mu=constants.mu):
    """Return signed relative energy error and absolute relative h error."""
    energies = []
    angular_momenta = []
    for result in results:
        r = result["r_eci"]
        v = result["v_eci"]
        energies.append(np.dot(v, v) / 2 - mu / np.linalg.norm(r))
        angular_momenta.append(np.linalg.norm(np.cross(r, v)))

    energies = np.array(energies)
    angular_momenta = np.array(angular_momenta)
    energy_errors = (energies - energies[0]) / abs(energies[0])
    momentum_errors = abs(angular_momenta - angular_momenta[0]) / angular_momenta[0]
    return energy_errors, momentum_errors


def main():
    if (not np.isfinite(NUMBER_OF_ORBITS) or NUMBER_OF_ORBITS <= 0
            or not np.isfinite(TIME_STEP) or TIME_STEP <= 0):
        raise ValueError("Orbit count and time step must be finite and positive")
    orbital_period = period(constants.a, constants.mu)
    times = np.array([0] + time_steps(NUMBER_OF_ORBITS * orbital_period, step=TIME_STEP))
    orbits_elapsed = times / orbital_period
    figure, axes = plt.subplots(2, 2, figsize=(11, 8), sharey="col", layout="constrained")

    for row, (method, propagate) in enumerate([("RK4", propagate_rk4), ("RK45", propagate_rk45)]):
        print(f"Running two-body {method} for {NUMBER_OF_ORBITS:g} orbits...", flush=True)
        if method == "RK45":
            results = propagate(times, include_j2=False, max_step=TIME_STEP)
        else:
            results = propagate(times, include_j2=False)
        energy_errors, momentum_errors = conservation_errors(results)
        del results

        axes[row, 0].plot(orbits_elapsed, energy_errors, color="tab:blue")
        # Energy error is signed. A symmetric log scale also includes zero.
        axes[row, 0].set_yscale("symlog", linthresh=1e-12)
        axes[row, 0].axhline(0, color="gray", linewidth=0.7, linestyle="--")
        axes[row, 0].set_title(f"{method}: relative energy error (signed)")
        axes[row, 0].set_ylabel("(energy - initial energy) / |initial energy|")

        positive = momentum_errors > 0
        axes[row, 1].semilogy(orbits_elapsed[positive], momentum_errors[positive], color="tab:orange")
        axes[row, 1].set_title(f"{method}: relative angular-momentum error")
        axes[row, 1].set_ylabel("|h - initial h| / initial h")
        for axis in axes[row]:
            axis.set_xlabel("Elapsed time (initial orbital periods)")
            axis.set_xlim(0, NUMBER_OF_ORBITS)
            axis.grid(True)

        print(f"  Final / maximum absolute relative energy error: "
              f"{abs(energy_errors[-1]):.6g} / {max(abs(energy_errors)):.6g}")
        print(f"  Final / maximum relative angular-momentum error: "
              f"{momentum_errors[-1]:.6g} / {max(momentum_errors):.6g}", flush=True)

    figure.suptitle(f"Two-body conservation over {NUMBER_OF_ORBITS:g} orbits, dt = {TIME_STEP:g} s")
    figure.savefig("conservation_errors.png", dpi=150)
    print("Saved conservation_errors.png")
    plt.show()


if __name__ == "__main__":
    main()
