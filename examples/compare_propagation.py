"""Compare RK4 and RK45 accuracy and two-body conservation."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import initial_conditions

from orbit import (
    constants,
    period,
    propagate_kepl,
    propagate_rk4,
    propagate_rk45,
    time_steps,
)
from orbit.analysis import calculate_errors, conservation_errors

# Edit these settings to change the experiment.
INCLUDE_J2 = False  # True adds J2 comparisons alongside the two-body results.
NUMBER_OF_ORBITS = 100
TIME_STEPS = [10, 30, 60, 120]  # seconds
CONSERVATION_STEP = 60  # use this comparison run when available
REFERENCE_CHUNK_SIZE = 10_000
REFERENCE_MAX_STEP = 10  # seconds; checked against half this step limit
REFERENCE_RTOL = 1e-13
REFERENCE_ATOL = 1e-11


def print_summary(method, dt, position_errors, velocity_errors):
    print(
        f"{method:4} {dt:>4} s | "
        f"position final/max: {position_errors[-1]:.6g} / "
        f"{max(position_errors):.6g} m | "
        f"velocity final/max: {velocity_errors[-1]:.6g} / "
        f"{max(velocity_errors):.6g} m/s",
        flush=True,
    )


def plot_panel(axis, runs, quantity, model, number_of_orbits):
    colors = ["blue", "green", "orange", "red"]
    for index, run in enumerate(runs):
        values = run[quantity]
        times = run["orbits"]
        positive = values > 0  # Log plots cannot display zero.
        axis.semilogy(
            times[positive],
            values[positive],
            color=colors[index % len(colors)],
            label=f"dt = {run['dt']} s",
        )
    units = "m" if quantity == "position" else "m/s"
    axis.set_title(f"{model}: {quantity}")
    axis.set_xlabel("Elapsed time (initial orbital periods)")
    axis.set_ylabel(f"Difference from reference ({units})")
    axis.set_xlim(0, number_of_orbits)
    axis.grid(True)
    axis.legend(fontsize=9, loc="lower right")


def plot_method(method, without_j2, with_j2, reference_stable, number_of_orbits):
    figure, axes = plt.subplots(
        2, 2, figsize=(12, 9), sharey="col", layout="constrained"
    )
    plot_panel(axes[0, 0], without_j2, "position", "Without J2", number_of_orbits)
    plot_panel(axes[0, 1], without_j2, "velocity", "Without J2", number_of_orbits)
    plot_panel(axes[1, 0], with_j2, "position", "With J2", number_of_orbits)
    plot_panel(axes[1, 1], with_j2, "velocity", "With J2", number_of_orbits)
    title = f"{method}: accuracy with and without J2"
    if not reference_stable:
        title += "\nJ2 reference stability check failed"
    figure.suptitle(title, linespacing=1.5)
    return figure


def plot_conservation(runs, step, number_of_orbits):
    figure, axes = plt.subplots(
        2, 2, figsize=(11, 8), sharex=True, sharey="col", layout="constrained"
    )
    for row, (method, (orbits, energy, momentum)) in enumerate(runs.items()):
        axes[row, 0].plot(orbits, energy, color="tab:blue")
        axes[row, 0].set_yscale("symlog", linthresh=1e-12)
        axes[row, 0].axhline(0, color="gray", linewidth=0.7, linestyle="--")
        axes[row, 0].set_title(f"{method}: specific energy")
        axes[row, 0].set_ylabel("(energy − initial energy) / |initial energy|")

        positive = momentum > 0
        axes[row, 1].semilogy(orbits[positive], momentum[positive], color="tab:orange")
        axes[row, 1].set_title(f"{method}: angular momentum magnitude")
        axes[row, 1].set_ylabel("|h − initial h| / initial h")
        print(f"{method} at {step:g} s: maximum relative energy error "
              f"{np.max(np.abs(energy)):.6g}, angular momentum error {np.max(momentum):.6g}")

    for axis in axes.flat:
        axis.set_xlim(0, number_of_orbits)
        axis.grid(True)
    for axis in axes[-1]:
        axis.set_xlabel("Elapsed time (initial orbital periods)")
    figure.suptitle(f"Two-body conservation, dt = {step:g} s")
    return figure


def kepler_reference(times):
    # Keep only arrays for the full reference; create result dictionaries in chunks.
    positions = np.empty((len(times), 3))
    velocities = np.empty((len(times), 3))
    for start in range(0, len(times), REFERENCE_CHUNK_SIZE):
        stop = min(start + REFERENCE_CHUNK_SIZE, len(times))
        reference = propagate_kepl(times[start:stop])
        for offset, result in enumerate(reference):
            positions[start + offset] = result["r_eci"]
            velocities[start + offset] = result["v_eci"]
        del reference
    return positions, velocities


def main(
    number_of_orbits=NUMBER_OF_ORBITS,
    step_sizes=TIME_STEPS,
    include_j2=INCLUDE_J2,
    show=True,
    output_dir="figures",
):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    if not np.isfinite(number_of_orbits) or number_of_orbits <= 0:
        raise ValueError("Orbit count must be finite and positive")
    if len(step_sizes) == 0:
        raise ValueError("Provide at least one time step")
    for dt in step_sizes:
        if not np.isfinite(dt) or dt <= 0:
            raise ValueError("Time steps must be finite and positive")
    conservation_step = CONSERVATION_STEP if CONSERVATION_STEP in step_sizes else min(step_sizes)
    conservation_runs = {}
    orbital_period = period(initial_conditions.a, constants.mu)
    total_time = number_of_orbits * orbital_period
    comparisons = {method: {False: [], True: []} for method in ("RK4", "RK45")}
    reference_stable = True

    print(f"Comparing propagation over {number_of_orbits} initial orbital periods.")
    print("Without J2: Kepler reference.")
    if include_j2:
        print(
            f"With J2: RK45 reference, rtol={REFERENCE_RTOL}, atol={REFERENCE_ATOL}, "
            f"max_step={REFERENCE_MAX_STEP} s",
            flush=True,
        )

    models = [False]
    if include_j2:
        models.append(True)
    for use_j2 in models:
        model = "With J2" if use_j2 else "Without J2"
        print(f"\n--- {model} ---", flush=True)
        for dt in step_sizes:
            times = np.array([0] + time_steps(total_time, step=dt))
            print(f"Running the reference for dt={dt} s output times...", flush=True)
            if use_j2:
                reference = propagate_rk45(
                    times,
                    include_j2=True,
                    max_step=REFERENCE_MAX_STEP,
                    rtol=REFERENCE_RTOL,
                    atol=REFERENCE_ATOL,
                )
                reference_positions = np.array(
                    [result["r_eci"] for result in reference]
                )
                reference_velocities = np.array(
                    [result["v_eci"] for result in reference]
                )
                del reference
            else:
                reference_positions, reference_velocities = kepler_reference(times)

            for method in comparisons:
                print(f"Running {method} {model.lower()}, dt={dt} s...", flush=True)
                if method == "RK45":
                    results = propagate_rk45(times, include_j2=use_j2, max_step=dt)
                else:
                    results = propagate_rk4(times, include_j2=use_j2)
                position_errors, velocity_errors = calculate_errors(
                    results, times, reference_positions, reference_velocities
                )
                orbits = times / orbital_period
                if not use_j2 and dt == conservation_step:
                    conservation_runs[method] = (orbits, *conservation_errors(results))
                del results
                comparisons[method][use_j2].append({
                    "dt": dt,
                    "orbits": orbits,
                    "position": position_errors,
                    "velocity": velocity_errors,
                })
                print_summary(method, dt, position_errors, velocity_errors)
                if method == "RK4" and dt == min(step_sizes):
                    smallest_rk4_position_error = max(position_errors)
                    smallest_rk4_velocity_error = max(velocity_errors)

            if use_j2 and dt == min(step_sizes):
                print("Checking J2 reference with half the maximum step...", flush=True)
                refined = propagate_rk45(
                    times,
                    include_j2=True,
                    max_step=REFERENCE_MAX_STEP / 2,
                    rtol=REFERENCE_RTOL,
                    atol=REFERENCE_ATOL,
                )
                position_changes, velocity_changes = calculate_errors(
                    refined, times, reference_positions, reference_velocities
                )
                del refined
                print_summary(
                    "Ref", REFERENCE_MAX_STEP / 2, position_changes, velocity_changes
                )
                reference_stable = (
                    max(position_changes) < 0.01 * smallest_rk4_position_error
                    and max(velocity_changes) < 0.01 * smallest_rk4_velocity_error
                )
                if reference_stable:
                    print(
                        "Reference check PASSED: changes are below 1% of the "
                        "smallest-step RK4 maximum differences.",
                        flush=True,
                    )
                else:
                    print(
                        "Reference check FAILED: changes are too large to resolve "
                        "the smallest-step RK4 differences reliably.",
                        flush=True,
                    )
            del reference_positions, reference_velocities
    print(
        "\nRK4 uses fixed steps. For RK45, dt limits the internal step; "
        "its tolerances may require smaller steps."
    )
    if include_j2:
        print(
            "With J2, these are differences from a numerical reference, not exact errors."
        )
        rk4_figure = plot_method(
            "RK4", comparisons["RK4"][False], comparisons["RK4"][True],
            reference_stable, number_of_orbits,
        )
        rk45_figure = plot_method(
            "RK45", comparisons["RK45"][False], comparisons["RK45"][True],
            reference_stable, number_of_orbits,
        )
        # Share position scales across figures, and velocity scales separately.
        rk45_figure.axes[0].sharey(rk4_figure.axes[0])
        rk45_figure.axes[1].sharey(rk4_figure.axes[1])
        rk4_figure.savefig(output_dir / "rk4_j2_comparison.png", dpi=150)
        rk45_figure.savefig(output_dir / "rk45_j2_comparison.png", dpi=150)
        figures = [rk4_figure, rk45_figure]
        print(f"Saved RK4 and RK45 comparison figures in {output_dir}")
    else:
        figure, axes = plt.subplots(
            2, 2, figsize=(11, 8), sharey="col", layout="constrained"
        )
        for row, (method, runs) in enumerate(comparisons.items()):
            plot_panel(axes[row, 0], runs[False], "position", method, number_of_orbits)
            plot_panel(axes[row, 1], runs[False], "velocity", method, number_of_orbits)
        figure.suptitle("Numerical propagation error compared with Kepler propagation")
        figure.savefig(output_dir / "propagation_errors.png", dpi=150)
        figures = [figure]
        print(f"Saved {output_dir / 'propagation_errors.png'}")
    conservation_figure = plot_conservation(conservation_runs, conservation_step, number_of_orbits)
    conservation_figure.savefig(output_dir / "conservation_errors.png", dpi=150)
    figures.append(conservation_figure)
    print(f"Saved {output_dir / 'conservation_errors.png'}")
    if show:
        plt.show()
    return figures


if __name__ == "__main__":
    main()
