"""Compare numerical orbit propagation with the Keplerian solution."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import constants, period, propagate_kepl, propagate_rk4, propagate_rk45


# Change these values to try a different experiment.
NUMBER_OF_ORBITS = 100
TIME_STEPS = [10, 30, 60, 120]  # seconds
COMPARISON_CHUNK_SIZE = 10_000


def make_times(total_time, dt):
    """Make output times at dt intervals and include the final time."""
    times = np.arange(0, total_time, dt, dtype=float)
    if times[-1] != total_time:
        times = np.append(times, total_time)
    return times


def compare_one_run(method_name, propagate, times, dt, parameters):
    """Run one numerical method and compare its states with Kepler's solution."""
    print(f"Running {method_name} with dt={dt} seconds...")

    if method_name == "RK45":
        numerical_results = propagate(times, max_step=dt, **parameters)
    else:
        numerical_results = propagate(times, **parameters)

    position_errors = np.empty(len(times))
    velocity_errors = np.empty(len(times))

    # Calculate the analytical reference in small groups to use less memory.
    for start in range(0, len(times), COMPARISON_CHUNK_SIZE):
        stop = min(start + COMPARISON_CHUNK_SIZE, len(times))
        kepler_results = propagate_kepl(times[start:stop], **parameters)

        for index in range(start, stop):
            numerical = numerical_results[index]
            kepler = kepler_results[index - start]
            position_errors[index] = np.linalg.norm(
                numerical["r_eci"] - kepler["r_eci"]
            )
            velocity_errors[index] = np.linalg.norm(
                numerical["v_eci"] - kepler["v_eci"]
            )

        del kepler_results

    del numerical_results
    return position_errors, velocity_errors


def print_error_summary(method_name, dt, position_errors, velocity_errors):
    print(
        f"{method_name:4} {dt:>4} s | "
        f"position final/max: {position_errors[-1]:.6g} / "
        f"{np.max(position_errors):.6g} m | "
        f"velocity final/max: {velocity_errors[-1]:.6g} / "
        f"{np.max(velocity_errors):.6g} m/s"
    )


def plot_errors(orbits_elapsed_values, errors):
    # Share each column's vertical scale so RK4 and RK45 are directly comparable.
    figure, axes = plt.subplots(2, 2, figsize=(11, 8), sharey="col")
    colors = ["blue", "green", "orange", "red"]

    for row, method_name in enumerate(["RK4", "RK45"]):
        for column, error_name in enumerate(["position", "velocity"]):
            axis = axes[row, column]
            for color, dt, orbits_elapsed, error_values in zip(
                colors,
                TIME_STEPS,
                orbits_elapsed_values,
                errors[method_name][error_name],
            ):
                # Logarithmic axes cannot display zero, so leave those samples out.
                positive = error_values > 0
                axis.semilogy(
                    orbits_elapsed[positive],
                    error_values[positive],
                    color=color,
                    label=f"dt = {dt} s",
                )

            units = "meters" if error_name == "position" else "m/s"
            axis.set_title(f"{method_name} {error_name} error")
            axis.set_xlabel("Elapsed time (orbits)")
            axis.set_ylabel(f"Error ({units})")
            axis.set_xlim(0, NUMBER_OF_ORBITS)
            axis.grid(True)
            axis.legend()

    figure.suptitle("Numerical propagation error compared with Kepler propagation")
    figure.tight_layout()
    figure.savefig("propagation_errors.png", dpi=150)
    print("Saved graph to propagation_errors.png")
    plt.show()


def main():
    orbital_period = period(constants.a, constants.mu)
    total_time = NUMBER_OF_ORBITS * orbital_period
    parameters = {
        "a_value": constants.a,
        "e_value": constants.e,
        "mu_value": constants.mu,
        "initial_true_anomaly": constants.f0,
        "inc": constants.inc,
        "raan": constants.raan,
        "argp": constants.argp,
    }

    errors = {"RK4": {"position": [], "velocity": []},
              "RK45": {"position": [], "velocity": []}}
    orbits_elapsed_values = []

    print(f"Orbit period: {orbital_period:.2f} seconds")
    print(f"Comparing propagation over {NUMBER_OF_ORBITS} orbits.\n")
    print("Method   dt | position final/max | velocity final/max")

    for dt in TIME_STEPS:
        times = make_times(total_time, dt)
        orbits_elapsed = times / orbital_period
        orbits_elapsed_values.append(orbits_elapsed)

        for method_name, propagate in [
            ("RK4", propagate_rk4),
            ("RK45", propagate_rk45),
        ]:
            position_errors, velocity_errors = compare_one_run(
                method_name, propagate, times, dt, parameters
            )
            errors[method_name]["position"].append(position_errors)
            errors[method_name]["velocity"].append(velocity_errors)
            print_error_summary(
                method_name, dt, position_errors, velocity_errors
            )

    print(
        "\nRK4 uses fixed steps. RK45 chooses its own steps up to the dt limit; "
        "it can take smaller steps when its tolerances require them. "
        "Similar RK45 curves can happen when those tolerances already require "
        "steps smaller than the limit."
    )
    plot_errors(orbits_elapsed_values, errors)


if __name__ == "__main__":
    main()
