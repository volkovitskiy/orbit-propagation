"""Compare RK4 and RK45 accuracy with and without J2."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import constants, period, propagate_kepl, propagate_rk4, propagate_rk45, time_steps


# Edit these settings to change the experiment.
NUMBER_OF_ORBITS = 100
TIME_STEPS = [10, 30, 60, 120]  # seconds
REFERENCE_MAX_STEP = 10  # seconds; checked against half this step limit
REFERENCE_RTOL = 1e-13
REFERENCE_ATOL = 1e-11


def calculate_errors(results, times, reference_positions, reference_velocities):
    """Calculate vector differences at matching times, in meters and m/s."""
    if len(results) != len(times):
        raise ValueError("Numerical results must match the reference times")
    position_errors = np.empty(len(times))
    velocity_errors = np.empty(len(times))
    for index, result in enumerate(results):
        if result["time"] != times[index]:
            raise ValueError("Numerical results must match the reference times")
        position_errors[index] = np.linalg.norm(
            result["r_eci"] - reference_positions[index]
        )
        velocity_errors[index] = np.linalg.norm(
            result["v_eci"] - reference_velocities[index]
        )
    return position_errors, velocity_errors


def print_summary(method, dt, position_errors, velocity_errors):
    print(
        f"{method:4} {dt:>4} s | "
        f"position final/max: {position_errors[-1]:.6g} / "
        f"{max(position_errors):.6g} m | "
        f"velocity final/max: {velocity_errors[-1]:.6g} / "
        f"{max(velocity_errors):.6g} m/s",
        flush=True,
    )


def plot_errors(orbits_elapsed, errors, reference_stable):
    colors = ["blue", "green", "orange", "red"]
    figures = []
    for method in ["RK4", "RK45"]:
        figure, axes = plt.subplots(2, 2, figsize=(12, 9), sharey="col", layout="constrained")
        # Keep matching quantities on the same automatic scale across figures.
        if figures:
            for column in range(2):
                axes[0, column].sharey(figures[0].axes[column])
        figures.append(figure)
        for row, model in enumerate(["Without J2", "With J2"]):
            for column, quantity in enumerate(["position", "velocity"]):
                axis = axes[row, column]
                for index, dt in enumerate(TIME_STEPS):
                    values = errors[model][method][quantity][index]
                    positive = values > 0  # Omit zeros only from log plots.
                    axis.semilogy(
                        orbits_elapsed[index][positive], values[positive],
                        color=colors[index % len(colors)],
                        label=f"dt = {dt} s",
                    )
                units = "m" if quantity == "position" else "m/s"
                axis.set_title(f"{model}: {quantity}")
                axis.set_xlabel("Elapsed time (initial orbital periods)")
                axis.set_ylabel(f"Difference from reference ({units})")
                axis.set_xlim(0, NUMBER_OF_ORBITS)
                axis.grid(True)
                axis.legend(fontsize=9, loc="lower right")

        title = f"{method}: accuracy with and without J2"
        if not reference_stable:
            title += "\nJ2 reference stability check failed"
        figure.suptitle(title, linespacing=1.5)

    # Save after both plots are complete so their shared scales include all data.
    for method, figure in zip(["RK4", "RK45"], figures):
        filename = f"{method.lower()}_j2_comparison.png"
        figure.savefig(filename, dpi=150)
        print(f"Saved {filename}", flush=True)
    plt.show()


def main():
    if (not np.isfinite(NUMBER_OF_ORBITS) or NUMBER_OF_ORBITS <= 0
            or not TIME_STEPS
            or any(not np.isfinite(dt) or dt <= 0 for dt in TIME_STEPS)):
        raise ValueError("Orbit count and time steps must be finite and positive")
    orbital_period = period(constants.a, constants.mu)
    total_time = NUMBER_OF_ORBITS * orbital_period
    errors = {}
    for model in ["Without J2", "With J2"]:
        errors[model] = {"RK4": {"position": [], "velocity": []},
                         "RK45": {"position": [], "velocity": []}}
    orbits_elapsed = [
        np.array([0] + time_steps(total_time, step=dt)) / orbital_period
        for dt in TIME_STEPS
    ]
    reference_stable = True

    print(f"Comparing propagation over {NUMBER_OF_ORBITS} initial orbital periods.")
    print("Without J2: Kepler reference.")
    print(f"With J2: RK45 reference, rtol={REFERENCE_RTOL}, atol={REFERENCE_ATOL}, "
          f"max_step={REFERENCE_MAX_STEP} s", flush=True)

    for model, include_j2 in [("Without J2", False), ("With J2", True)]:
        print(f"\n--- {model} ---", flush=True)
        for dt in TIME_STEPS:
            times = np.array([0] + time_steps(total_time, step=dt))
            print(f"Running the reference for dt={dt} s output times...", flush=True)
            if include_j2:
                reference = propagate_rk45(
                    times, include_j2=True, max_step=REFERENCE_MAX_STEP,
                    rtol=REFERENCE_RTOL, atol=REFERENCE_ATOL,
                )
            else:
                reference = propagate_kepl(times)
            reference_positions = np.array([result["r_eci"] for result in reference])
            reference_velocities = np.array([result["v_eci"] for result in reference])
            del reference

            for method, propagate in [("RK4", propagate_rk4), ("RK45", propagate_rk45)]:
                print(f"Running {method} {model.lower()}, dt={dt} s...", flush=True)
                if method == "RK45":
                    results = propagate(times, include_j2=include_j2, max_step=dt)
                else:
                    results = propagate(times, include_j2=include_j2)
                position_errors, velocity_errors = calculate_errors(
                    results, times, reference_positions, reference_velocities
                )
                del results
                errors[model][method]["position"].append(position_errors)
                errors[model][method]["velocity"].append(velocity_errors)
                print_summary(method, dt, position_errors, velocity_errors)
                if method == "RK4" and dt == min(TIME_STEPS):
                    smallest_rk4_position_error = max(position_errors)
                    smallest_rk4_velocity_error = max(velocity_errors)

            if include_j2 and dt == min(TIME_STEPS):
                print("Checking J2 reference with half the maximum step...", flush=True)
                refined = propagate_rk45(
                    times, include_j2=True, max_step=REFERENCE_MAX_STEP / 2,
                    rtol=REFERENCE_RTOL, atol=REFERENCE_ATOL,
                )
                position_changes, velocity_changes = calculate_errors(
                    refined, times, reference_positions, reference_velocities
                )
                del refined
                print_summary("Ref", REFERENCE_MAX_STEP / 2, position_changes, velocity_changes)
                reference_stable = (
                    max(position_changes) < 0.01 * smallest_rk4_position_error
                    and max(velocity_changes) < 0.01 * smallest_rk4_velocity_error
                )
                if reference_stable:
                    print("Reference check PASSED: changes are below 1% of the "
                          "smallest-step RK4 maximum differences.", flush=True)
                else:
                    print("Reference check FAILED: changes are too large to resolve "
                          "the smallest-step RK4 differences reliably.", flush=True)
            del reference_positions, reference_velocities
    print("\nRK4 uses fixed steps. For RK45, dt limits the internal step; "
          "its tolerances may require smaller steps.")
    print("With J2, these are differences from a numerical reference, not exact errors.")
    plot_errors(orbits_elapsed, errors, reference_stable)


if __name__ == "__main__":
    main()
