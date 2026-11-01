"""Compare instantaneous orbital elements with and without J2."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import constants, orbital_elements_from_state, propagate_rk45, time_steps


# Edit these settings. Both runs use the initial elements from constants.py.
NUMBER_OF_DAYS = 7
TIME_STEP = 60  # seconds; output interval and maximum RK45 step


def element_history(results, mu=constants.mu):
    """Recover orbital elements from every numerical state."""
    history = {"a": [], "e": [], "inc": [], "raan": [], "argp": []}
    for result in results:
        elements = orbital_elements_from_state(result["r_eci"], result["v_eci"], mu=mu)
        for name in history:
            history[name].append(elements[name])
    for name in history:
        history[name] = np.array(history[name])
    # Prevent artificial angle jumps at the 0/360 degree boundary.
    for name in ["raan", "argp"]:
        defined = np.isfinite(history[name])
        history[name][defined] = np.unwrap(history[name][defined])
    return history


def main():
    if (not np.isfinite(NUMBER_OF_DAYS) or NUMBER_OF_DAYS <= 0
            or not np.isfinite(TIME_STEP) or TIME_STEP <= 0):
        raise ValueError("Duration and time step must be finite and positive")
    times = np.array([0] + time_steps(NUMBER_OF_DAYS * 86400, step=TIME_STEP))
    elapsed_days = times / 86400
    figure, axes = plt.subplots(3, 2, figsize=(12, 10), layout="constrained")
    names = ["a", "e", "inc", "raan", "argp"]
    titles = ["Semi-major axis", "Eccentricity", "Inclination", "RAAN", "Argument of perigee"]
    labels = ["a (km)", "e", "i (degrees)", "RAAN (degrees)", "Argument of perigee (degrees)"]

    for model, include_j2, color in [("Without J2", False, "tab:blue"), ("With J2", True, "tab:orange")]:
        print(f"Running RK45 {model.lower()} for {NUMBER_OF_DAYS:g} days...", flush=True)
        results = propagate_rk45(times, include_j2=include_j2, max_step=TIME_STEP)
        history = element_history(results)
        del results

        for index, name in enumerate(names):
            axis = axes.flat[index]
            values = history[name]
            if name == "a":
                values = values / 1000
            elif name in ["inc", "raan", "argp"]:
                values = np.degrees(values)
            if np.all(np.isnan(values)) and not axis.texts:
                axis.text(0.5, 0.5, "Angle undefined for this orbit",
                          ha="center", va="center", transform=axis.transAxes)
            elif np.any(np.isfinite(values)):
                axis.plot(elapsed_days, values, color=color, label=model, linewidth=1)
                print(f"  {name}: initial={values[0]:.8g}, final={values[-1]:.8g}, "
                      f"min={np.nanmin(values):.8g}, max={np.nanmax(values):.8g}")

    for index, name in enumerate(names):
        axis = axes.flat[index]
        axis.set_title(titles[index])
        axis.set_ylabel(labels[index])
        axis.set_xlabel("Elapsed time (days)")
        axis.set_xlim(0, NUMBER_OF_DAYS)
        axis.ticklabel_format(axis="y", style="plain", useOffset=False)
        axis.grid(True)
        if axis.lines:
            axis.legend()
    axes[2, 1].axis("off")
    figure.suptitle("Instantaneous orbital elements with and without J2 (RK45 for both)")
    figure.savefig("orbital_elements_j2.png", dpi=150)
    print("Saved orbital_elements_j2.png")
    print("J2 curves include short-period oscillations; they are not averaged elements.")
    plt.show()


if __name__ == "__main__":
    main()
