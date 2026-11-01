"""Plot one ground track or compare two-body and J2 ground tracks."""

import sys
from datetime import datetime, timezone
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import initial_conditions

from orbit import (
    constants,
    eci_to_lat_lon,
    greenwich_angle,
    period,
    propagate_rk45,
    time_steps,
)

# Single track: show all orbits. Comparison: show the final orbit after several days.
COMPARE_J2 = False
NUMBER_OF_ORBITS = 3
NUMBER_OF_DAYS = 7
TIME_STEP = 60  # seconds; output interval and maximum RK45 step
INCLUDE_J2 = True  # used for the single track
START_TIME = datetime(2026, 10, 31, 0, 0, tzinfo=timezone.utc)


def plot_track(
    axis, results, initial_earth_angle, first_time, label, color, line_style
):
    latitudes = []
    longitudes = []
    for result in results:
        if result["time"] >= first_time:
            latitude, longitude = eci_to_lat_lon(
                result["r_eci"], result["time"], initial_earth_angle
            )
            latitudes.append(latitude)
            longitudes.append(longitude)

    # Break lines at the date line so they do not cross the entire map.
    projection = ccrs.PlateCarree()
    start = 0
    for index in range(1, len(longitudes)):
        if abs(longitudes[index] - longitudes[index - 1]) > 180:
            axis.plot(
                longitudes[start:index],
                latitudes[start:index],
                color=color,
                linestyle=line_style,
                transform=projection,
                zorder=3,
            )
            start = index
    axis.plot(
        longitudes[start:],
        latitudes[start:],
        label=label,
        color=color,
        linestyle=line_style,
        transform=projection,
        zorder=3,
    )
    return longitudes, latitudes


def main(
    compare_j2=COMPARE_J2,
    number_of_orbits=NUMBER_OF_ORBITS,
    number_of_days=NUMBER_OF_DAYS,
    time_step=TIME_STEP,
    include_j2=INCLUDE_J2,
    start_time=START_TIME,
    show=True,
):
    Path("figures").mkdir(exist_ok=True)
    orbital_period = period(initial_conditions.a, constants.mu)
    if compare_j2:
        total_time = number_of_days * 86400
        first_time = max(0, total_time - orbital_period)
    else:
        total_time = number_of_orbits * orbital_period
        first_time = 0
    if not np.isfinite(total_time) or total_time <= 0:
        raise ValueError("Duration must be finite and positive")
    if not np.isfinite(time_step) or time_step <= 0:
        raise ValueError("Time step must be finite and positive")
    times = [0] + time_steps(total_time, step=time_step)
    if first_time not in times:
        times.append(first_time)
        times.sort()
    initial_earth_angle = greenwich_angle(start_time)
    utc_start = start_time.astimezone(timezone.utc)

    projection = ccrs.PlateCarree()
    figure = plt.figure(figsize=(11, 7), layout="constrained")
    axis = figure.add_subplot(111, projection=projection)
    axis.set_global()
    axis.set_facecolor("white")
    axis.add_feature(cfeature.LAND.with_scale("110m"), facecolor="lightgray")
    axis.coastlines(resolution="110m", linewidth=0.6)
    axis.add_feature(cfeature.BORDERS.with_scale("110m"), linewidth=0.4)

    models = [include_j2]
    if compare_j2:
        models = [False, True]
    for use_j2 in models:
        label = "Two-body + J2" if use_j2 else "Two-body"
        color = "tab:blue"
        line_style = "-"
        if compare_j2 and use_j2:
            color = "tab:orange"
            line_style = "--"
        print(f"Running RK45: {label}...", flush=True)
        results = propagate_rk45(times, include_j2=use_j2, max_step=time_step)
        longitudes, latitudes = plot_track(
            axis, results, initial_earth_angle, first_time, label, color, line_style
        )
        del results
        if compare_j2:
            axis.scatter(
                longitudes[-1],
                latitudes[-1],
                color=color,
                transform=projection,
                zorder=4,
            )
        else:
            axis.scatter(
                longitudes[0],
                latitudes[0],
                color="green",
                label="Start",
                transform=projection,
                zorder=4,
            )
            axis.scatter(
                longitudes[-1],
                latitudes[-1],
                color="red",
                label="End",
                transform=projection,
                zorder=4,
            )

    if compare_j2:
        title = (
            f"Effect of J2 on the ground track (RK45 for both)\n"
            f"Start: {utc_start:%Y-%m-%d %H:%M:%S} UTC\n"
            f"Final {(total_time - first_time) / 3600:.0f} hours "
            f"of the {number_of_days:g}-day propagation (dots mark endpoints)"
        )
        filename = "j2_ground_track_comparison.png"
        longitude_spacing = 60
    else:
        title = (
            f"{label} ground track - {number_of_orbits:g} orbits (RK45)\n"
            f"Start: {utc_start:%Y-%m-%d %H:%M:%S} UTC"
        )
        filename = "ground_track.png"
        longitude_spacing = 30
    axis.set_title(title, linespacing=1.5, pad=14)
    axis.set_xticks(np.arange(-180, 181, longitude_spacing))
    axis.set_yticks(np.arange(-90, 91, 30))
    axis.set_xlabel("Longitude (degrees, east positive)")
    axis.set_ylabel("Latitude (degrees, north positive)")
    axis.grid(True)
    axis.legend(loc="upper right")
    figure.savefig(Path("figures") / filename, dpi=150)
    print(f"Saved figures/{filename}")
    if show:
        plt.show()
    return figure


if __name__ == "__main__":
    main()
