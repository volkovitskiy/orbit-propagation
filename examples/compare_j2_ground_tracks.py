"""Compare ground tracks with and without J2, using RK45 for both."""

import sys
from datetime import datetime, timezone
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import (
    constants, eci_to_lat_lon, greenwich_angle, period,
    propagate_rk45, time_steps,
)


# Edit these settings. Orbital elements come from constants.py.
number_of_days = 7
step = 60  # Output interval and RK45 maximum step, in seconds.
start_time = datetime(2026, 10, 31, 0, 0, tzinfo=timezone.utc)


def main():
    total_time = number_of_days * 86400
    if total_time <= 0 or step <= 0:
        raise ValueError("number_of_days and step must be positive")
    times = [0] + time_steps(total_time, step=step)
    orbital_period = period(constants.a, constants.mu)
    final_orbit_start = max(0, total_time - orbital_period)
    # Include the exact start of the final map interval in both integrations.
    if final_orbit_start not in times:
        times.append(final_orbit_start)
        times.sort()
    initial_earth_angle = greenwich_angle(start_time)
    utc_start = start_time.astimezone(timezone.utc)

    print("Running RK45 without J2...", flush=True)
    two_body = propagate_rk45(times, include_j2=False, max_step=step)
    print("Running RK45 with J2...", flush=True)
    with_j2 = propagate_rk45(times, include_j2=True, max_step=step)

    two_body_latitudes = []
    two_body_longitudes = []
    j2_latitudes = []
    j2_longitudes = []

    for result, j2_result in zip(two_body, with_j2):
        if result["time"] < final_orbit_start:
            continue
        latitude, longitude = eci_to_lat_lon(
            result["r_eci"], result["time"], initial_earth_angle
        )
        j2_latitude, j2_longitude = eci_to_lat_lon(
            j2_result["r_eci"], j2_result["time"], initial_earth_angle
        )
        two_body_latitudes.append(latitude)
        two_body_longitudes.append(longitude)
        j2_latitudes.append(j2_latitude)
        j2_longitudes.append(j2_longitude)

    figure = plt.figure(figsize=(11, 7), layout="constrained")
    map_projection = ccrs.PlateCarree()
    map_axis = figure.add_subplot(111, projection=map_projection)
    map_axis.set_global()
    map_axis.set_facecolor("white")
    map_axis.add_feature(cfeature.LAND.with_scale("110m"), facecolor="lightgray")
    map_axis.coastlines(resolution="110m", linewidth=0.6)
    map_axis.add_feature(cfeature.BORDERS.with_scale("110m"), linewidth=0.4)

    tracks = [
        (two_body_latitudes, two_body_longitudes, "Two-body", "tab:blue", "-"),
        (j2_latitudes, j2_longitudes, "Two-body + J2", "tab:orange", "--"),
    ]
    for latitudes, longitudes, label, color, line_style in tracks:
        # Draw separate lines at longitude jumps, just like the single-track plot.
        start = 0
        for index in range(1, len(longitudes)):
            if abs(longitudes[index] - longitudes[index - 1]) > 180:
                map_axis.plot(
                    longitudes[start:index], latitudes[start:index],
                    color=color, linestyle=line_style, transform=map_projection,
                    zorder=3,
                )
                start = index
        map_axis.plot(
            longitudes[start:], latitudes[start:], label=label,
            color=color, linestyle=line_style, transform=map_projection, zorder=3,
        )
        map_axis.scatter(
            longitudes[-1], latitudes[-1], color=color, s=20,
            transform=map_projection, zorder=4,
        )

    map_axis.set_xticks(np.arange(-180, 181, 60))
    map_axis.set_yticks(np.arange(-90, 91, 30))
    map_axis.set_xlabel("Longitude (degrees, east positive)")
    map_axis.set_ylabel("Latitude (degrees, north positive)")
    map_axis.set_title(
        f"Effect of J2 on the ground track (RK45 for both)\n"
        f"Start: {utc_start:%Y-%m-%d %H:%M:%S} UTC\n"
        f"Final {min(total_time, orbital_period) / 3600:.0f} hours "
        f"of the {number_of_days:g}-day propagation (dots mark endpoints)",
        linespacing=1.5,
        pad=14,
    )
    map_axis.grid(True)
    map_axis.legend(loc="upper right")

    figure.savefig("j2_ground_track_comparison.png", dpi=150)
    print(f"Compared {len(times)} matching times over {number_of_days:g} days.")
    print("This shows the physical effect of J2, rather than numerical error.")
    print("Saved j2_ground_track_comparison.png")
    plt.show()


if __name__ == "__main__":
    main()
