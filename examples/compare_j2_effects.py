"""Compare position and orbital elements from the same orbit with and without J2."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import initial_conditions, propagate_rk45, time_steps
from orbit.analysis import element_history
from orbit.j2_gravity import argp_dot, raan_dot

NUMBER_OF_DAYS = 7
TIME_STEP = 60  # seconds; output interval and maximum RK45 step
SECONDS_PER_DAY = 86400


def plot_elements(axes, elapsed_days, two_body, with_j2):
    rates = {"raan": raan_dot, "argp": argp_dot}
    elements = [
        ("a", "Semi-major axis", "km", 1 / 1000),
        ("e", "Eccentricity", "", 1),
        ("inc", "Inclination", "degrees", 180 / np.pi),
        ("raan", "RAAN", "degrees", 180 / np.pi),
        ("argp", "Argument of perigee", "degrees", 180 / np.pi),
    ]
    for axis, (key, title, unit, scale) in zip(axes, elements):
        base = two_body[key] * scale
        perturbed = with_j2[key] * scale
        if np.any(np.isfinite(base)):
            axis.plot(elapsed_days, base, label="Two-body", color="tab:blue")
        if np.any(np.isfinite(perturbed)):
            axis.plot(elapsed_days, perturbed, label="With J2", color="tab:orange")
        if key in rates and np.isfinite(perturbed[0]):
            theory = rates[key]() * scale * SECONDS_PER_DAY
            axis.plot(elapsed_days, perturbed[0] + theory * elapsed_days,
                      "--", color="0.25", label="First-order J2 trend")
            valid = np.isfinite(perturbed)
            if np.count_nonzero(valid) >= 2:
                measured = np.polyfit(elapsed_days[valid], perturbed[valid], 1)[0]
                print(f"{title} drift (degrees/day): fitted {measured:+.6f}, "
                      f"first-order {theory:+.6f}")
        if axis.lines:
            axis.legend(fontsize="small")
        else:
            axis.text(0.5, 0.5, "Angle undefined for this orbit", ha="center",
                      va="center", transform=axis.transAxes)
        axis.set_title(title)
        axis.set_ylabel(unit)
        axis.ticklabel_format(axis="y", style="plain", useOffset=False)


def main(days=NUMBER_OF_DAYS, step=TIME_STEP, show=True, output_dir="figures"):
    """Use one pair of RK45 runs for the position and element plots."""
    if not np.all(np.isfinite([days, step])) or days <= 0 or step <= 0:
        raise ValueError("Duration and time step must be finite and positive")
    times = np.array([0] + time_steps(days * SECONDS_PER_DAY, step=step))
    elapsed_days = times / SECONDS_PER_DAY

    print(f"Running RK45 with and without J2 for {days:g} days...", flush=True)
    two_body = propagate_rk45(times, max_step=step)
    with_j2 = propagate_rk45(times, max_step=step, include_j2=True)
    base_positions = np.array([result["r_eci"] for result in two_body])
    perturbed_positions = np.array([result["r_eci"] for result in with_j2])
    separation_km = np.linalg.norm(perturbed_positions - base_positions, axis=1) / 1000

    figure, axes = plt.subplots(3, 2, figsize=(12, 9), sharex=True, layout="constrained")
    plot_elements(axes.flat, elapsed_days, element_history(two_body), element_history(with_j2))
    separation_axis = axes[-1, -1]
    separation_axis.plot(elapsed_days, separation_km, color="tab:purple")
    separation_axis.set_title("3D separation between models")
    separation_axis.set_ylabel("km")
    separation_axis.set_ylim(bottom=0)
    for axis in axes.flat:
        axis.set_xlim(0, days)
        axis.grid(True)
    for axis in axes[-1]:
        axis.set_xlabel("Elapsed time (days)")
    figure.suptitle(f"Effects of J2 on the same initial orbit (RK45, "
                    f"inclination {np.degrees(initial_conditions.inc):g}°)")

    maximum_index = np.argmax(separation_km)
    print(f"Final 3D separation: {separation_km[-1]:.3f} km. "
          f"Maximum sampled: {separation_km[maximum_index]:.3f} km "
          f"at {elapsed_days[maximum_index]:.3f} days.")
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / "j2_effects.png"
    figure.savefig(output_path, dpi=150)
    print(f"Saved {output_path}")
    if show:
        plt.show()
    return figure


if __name__ == "__main__":
    main()
