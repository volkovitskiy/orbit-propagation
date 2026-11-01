"""Compare instantaneous orbital elements with and without J2."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import constants, propagate_rk45, time_steps


from orbit.analysis import element_history

# Edit these settings. Both runs use the initial elements from initial_conditions.py.
NUMBER_OF_DAYS = 7
TIME_STEP = 60  # seconds; output interval and maximum RK45 step


def plot_element(axis, times, values, title, label, model, color):
    if np.any(np.isfinite(values)):
        axis.plot(times, values, color=color, label=model, linewidth=1)
        axis.legend()
        print(
            f"  {title}: initial={values[0]:.8g}, final={values[-1]:.8g}, "
            f"min={np.nanmin(values):.8g}, max={np.nanmax(values):.8g}"
        )
    elif not axis.texts:
        axis.text(
            0.5,
            0.5,
            "Angle undefined for this orbit",
            ha="center",
            va="center",
            transform=axis.transAxes,
        )
    axis.set_title(title)
    axis.set_ylabel(label)
    axis.set_xlabel("Elapsed time (days)")
    axis.set_xlim(0, NUMBER_OF_DAYS)
    axis.ticklabel_format(axis="y", style="plain", useOffset=False)
    axis.grid(True)


def main():
    Path("figures").mkdir(exist_ok=True)
    if (
        not np.isfinite(NUMBER_OF_DAYS)
        or NUMBER_OF_DAYS <= 0
        or not np.isfinite(TIME_STEP)
        or TIME_STEP <= 0
    ):
        raise ValueError("Duration and time step must be finite and positive")
    times = np.array([0] + time_steps(NUMBER_OF_DAYS * 86400, step=TIME_STEP))
    elapsed_days = times / 86400
    figure, axes = plt.subplots(3, 2, figsize=(12, 10), layout="constrained")
    for include_j2 in [False, True]:
        if include_j2:
            model = "With J2"
            color = "tab:orange"
        else:
            model = "Without J2"
            color = "tab:blue"
        print(
            f"Running RK45 {model.lower()} for {NUMBER_OF_DAYS:g} days...", flush=True
        )
        results = propagate_rk45(times, include_j2=include_j2, max_step=TIME_STEP)
        history = element_history(results)
        del results

        plot_element(
            axes[0, 0],
            elapsed_days,
            history["a"] / 1000,
            "Semi-major axis",
            "a (km)",
            model,
            color,
        )
        plot_element(
            axes[0, 1], elapsed_days, history["e"], "Eccentricity", "e", model, color
        )
        plot_element(
            axes[1, 0],
            elapsed_days,
            np.degrees(history["inc"]),
            "Inclination",
            "i (degrees)",
            model,
            color,
        )
        plot_element(
            axes[1, 1],
            elapsed_days,
            np.degrees(history["raan"]),
            "RAAN",
            "RAAN (degrees)",
            model,
            color,
        )
        plot_element(
            axes[2, 0],
            elapsed_days,
            np.degrees(history["argp"]),
            "Argument of perigee",
            "Argument of perigee (degrees)",
            model,
            color,
        )

    axes[2, 1].axis("off")
    figure.suptitle(
        "Instantaneous orbital elements with and without J2 (RK45 for both)"
    )
    figure.savefig("figures/orbital_elements_j2.png", dpi=150)
    print("Saved figures/orbital_elements_j2.png")
    print(
        "J2 curves include short-period oscillations; they are not averaged elements."
    )
    plt.show()


if __name__ == "__main__":
    main()
