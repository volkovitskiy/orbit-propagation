"""Export the selected FireSat orbit as a continuous 30-day ground track."""

import csv
from datetime import timedelta

import numpy as np

from FireSat.compare_finland_orbits import (
    FINAL_DAYS, FINAL_TIME_STEP, RESULTS_DIR, START_TIME, constants,
    greenwich_angle, propagate_rk45,
)


def export_ground_track(path, case, days=FINAL_DAYS, step=FINAL_TIME_STEP):
    """Write inclusive, regularly sampled UTC positions above a spherical Earth."""
    duration = days * 86400
    if step <= 0 or duration <= 0 or duration % step:
        raise ValueError("Duration must be positive and divisible by the positive step")
    times = np.arange(0, duration + step, step)
    states = propagate_rk45(
        times, a_value=constants.earth_radius + float(case["altitude_km"]) * 1000,
        e_value=0, inc=np.radians(float(case["inclination_deg"])),
        raan=np.radians(float(case["raan_deg"])), argp=0, initial_true_anomaly=0,
        include_j2=True, max_step=60, return_states=True,
    )
    x, y, z = states[:, :3].T
    latitude = np.degrees(np.arctan2(z, np.hypot(x, y)))
    longitude = (np.degrees(np.arctan2(y, x) - greenwich_angle(START_TIME)
                            - constants.earth_rotation_rate * times) + 180) % 360 - 180
    altitude = np.linalg.norm(states[:, :3], axis=1) - constants.earth_radius
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(("timestamp_utc", "latitude_deg", "longitude_deg", "altitude_m"))
        for t, lat, lon, alt in zip(times, latitude, longitude, altitude):
            timestamp = (START_TIME + timedelta(seconds=int(t))).strftime("%Y-%m-%dT%H:%M:%SZ")
            writer.writerow((timestamp, f"{lat:.8f}", f"{lon:.8f}", f"{alt:.3f}"))


def main():
    with (RESULTS_DIR / "final_comparison.csv").open(encoding="utf-8", newline="") as file:
        case = next(csv.DictReader(file))
    output = RESULTS_DIR / "selected_orbit_ground_track.csv"
    print(f"Exporting {FINAL_DAYS} days to {output}...", flush=True)
    export_ground_track(output, case)
    print("Export complete.")


if __name__ == "__main__":
    main()
