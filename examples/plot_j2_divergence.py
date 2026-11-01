"""Plot the ECI position difference between two-body and J2 propagation."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import propagate_rk45, time_steps

# Edit these settings. Both runs use the initial orbit from initial_conditions.py.
NUMBER_OF_DAYS = 7
TIME_STEP = 60  # seconds; output interval and maximum RK45 step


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

    print("Running RK45 without J2...", flush=True)
    two_body = propagate_rk45(times, include_j2=False, max_step=TIME_STEP)
    print("Running RK45 with J2...", flush=True)
    with_j2 = propagate_rk45(times, include_j2=True, max_step=TIME_STEP)

    position_differences = []
    for result, j2_result in zip(two_body, with_j2):
        difference = np.linalg.norm(j2_result["r_eci"] - result["r_eci"])
        position_differences.append(difference / 1000)  # meters to kilometers

    elapsed_days = times / 86400
    maximum_index = np.argmax(position_differences)
    figure, axis = plt.subplots(figsize=(10, 5), layout="constrained")
    axis.plot(elapsed_days, position_differences, color="tab:purple")
    axis.set_title(
        "ECI position divergence: two-body versus two-body + J2 (RK45)", pad=12
    )
    axis.set_xlabel("Elapsed time (days)")
    axis.set_ylabel("Position difference (km)")
    axis.set_xlim(0, NUMBER_OF_DAYS)
    axis.set_ylim(bottom=0)
    axis.grid(True)
    figure.savefig("figures/j2_position_divergence.png", dpi=150)

    print(
        f"After {NUMBER_OF_DAYS:g} days, the models differ in position by "
        f"{position_differences[-1]:.3f} km."
    )
    print(
        f"Maximum sampled position difference: {position_differences[maximum_index]:.3f} km "
        f"at {elapsed_days[maximum_index]:.5f} days."
    )
    print(
        "This is the 3D separation between model predictions at matching times, "
        "not a ground-surface distance or a numerical error estimate."
    )
    print("Saved figures/j2_position_divergence.png")
    plt.show()


if __name__ == "__main__":
    main()
