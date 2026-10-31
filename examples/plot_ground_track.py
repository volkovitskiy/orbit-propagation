"""Plot satellite latitude and longitude on a world map."""

import sys
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import cartopy.crs as ccrs
import cartopy.feature as cfeature

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import constants, eci_to_lat_lon, greenwich_angle, period, propagate_rk45, time_steps


# Edit these settings to change the plot. Orbital elements are in constants.py.
number_of_orbits = 3
step = 60  # seconds
include_j2 = True
start_time = datetime(2026, 10, 31, 0, 0, tzinfo=timezone.utc)


def main():
    initial_earth_angle = greenwich_angle(start_time)
    utc_start = start_time.astimezone(timezone.utc)
    total_time = number_of_orbits * period(constants.a, constants.mu)
    times = [0] + time_steps(total_time, step=step)
    results = propagate_rk45(times, include_j2=include_j2, max_step=step)

    latitudes = []
    longitudes = []

    for result in results:
        latitude, longitude = eci_to_lat_lon(
            result["r_eci"], result["time"], initial_earth_angle
        )
        latitudes.append(latitude)
        longitudes.append(longitude)

    # PlateCarree is a rectangular longitude/latitude map.
    map_projection = ccrs.PlateCarree()
    figure = plt.figure(figsize=(11, 6))
    ax = figure.add_subplot(111, projection=map_projection)
    ax.set_global()
    ax.set_facecolor("white")
    ax.add_feature(cfeature.LAND.with_scale("110m"), facecolor="lightgray")
    ax.coastlines(resolution="110m", linewidth=0.6)
    ax.add_feature(cfeature.BORDERS.with_scale("110m"), linewidth=0.4)
    # Draw separate lines at longitude jumps to avoid crossing the whole map.
    start = 0
    for index in range(1, len(longitudes)):
        if abs(longitudes[index] - longitudes[index - 1]) > 180:
            ax.plot(longitudes[start:index], latitudes[start:index], color="tab:blue",
                    transform=map_projection, zorder=3)
            start = index
    ax.plot(longitudes[start:], latitudes[start:], color="tab:blue",
            label="Ground track", transform=map_projection, zorder=3)
    ax.scatter(longitudes[0], latitudes[0], color="green", label="Start",
               transform=map_projection, zorder=4)
    ax.scatter(longitudes[-1], latitudes[-1], color="red", label="End",
               transform=map_projection, zorder=4)
    ax.set_xticks(np.arange(-180, 181, 30))
    ax.set_yticks(np.arange(-90, 91, 30))
    ax.set_xlabel("Longitude (degrees, east positive)")
    ax.set_ylabel("Latitude (degrees, north positive)")
    model = "Two-body + J2" if include_j2 else "Two-body"
    ax.set_title(
        f"{model} ground track - {number_of_orbits} orbits (RK45)\n"
        f"Start: {utc_start:%Y-%m-%d %H:%M:%S} UTC"
    )
    ax.grid(True)
    ax.legend(loc="upper right")
    figure.tight_layout()
    figure.savefig("ground_track.png", dpi=150)
    print(f"Start: {utc_start:%Y-%m-%d %H:%M:%S} UTC")
    print(f"Initial Greenwich angle: {np.degrees(initial_earth_angle):.4f} degrees")
    print(f"Plotted {len(times)} positions over {total_time / 3600:.2f} hours.")
    print("Saved ground_track.png")
    plt.show()


if __name__ == "__main__":
    main()
