"""Compare maximum local gaps for different starting orbital planes."""

import matplotlib.pyplot as plt

from FireSat.compare_finland_orbits import FIGURES_DIR, RESULTS_DIR, evaluate, finland_points, save_table


def main():
    FIGURES_DIR.mkdir(exist_ok=True)
    points = finland_points()
    RESULTS_DIR.mkdir(exist_ok=True)
    rows = []
    for altitude in (450, 500):
        for angle in range(0, 360, 30):
            case = {
                "family": "LEO",
                "altitude_km": altitude,
                "inclination_deg": 75,
                "raan_deg": angle,
            }
            result = evaluate(case, 30, points, sample_step=2)
            rows.append(result)
            # Keep completed cases if the run is interrupted.
            save_table(RESULTS_DIR / "starting_angle_gaps.csv", rows)

    plot_results(rows)


def plot_results(rows):
    fig, ax = plt.subplots(figsize=(7, 4))
    for altitude in (450, 500):
        angles = []
        gaps = []
        for row in rows:
            if row["altitude_km"] == altitude:
                angles.append(row["raan_deg"])
                gaps.append(row["longest_gap_h"])
        ax.plot(angles, gaps, marker="o", label=f"{altitude} km")

    ax.set_xlabel("Starting RAAN (degrees)")
    ax.set_ylabel("Maximum local gap (hours)")
    ax.set_title("Maximum local gap by starting orbital plane")
    ax.axvline(30, color="gray", linestyle="--", alpha=0.7, label="Reference RAAN (30 degrees)")
    ax.set_xticks(range(0, 360, 30))
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "starting_angle_gaps.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
