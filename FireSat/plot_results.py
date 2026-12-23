"""Plot the best orbit's ground track and visits to the Finland grid."""

import csv

import cartopy.crs as ccrs
from cartopy.io import shapereader
import matplotlib.pyplot as plt
import numpy as np
from pyproj import Transformer
from shapely.geometry import LineString
from shapely.ops import unary_union

from FireSat.compare_finland_orbits import (
    FINAL_DAYS, FIGURES_DIR, RESULTS_DIR, START_TIME, FINAL_TIME_STEP,
    camera_swath_km, constants, distance_km, finland_points, greenwich_angle,
    ground_track_coordinates, pass_summary, propagate_rk45,
)
from orbit import split_ground_track


def main():
    FIGURES_DIR.mkdir(exist_ok=True)
    path = RESULTS_DIR / "final_comparison.csv"
    if not path.exists():
        raise FileNotFoundError("Run python -m FireSat.compare_finland_orbits first")
    with path.open(encoding="utf-8", newline="") as file:
        best = next(csv.DictReader(file))  # The comparison is saved in rank order.

    points = finland_points()
    times = np.arange(0, FINAL_DAYS * 86400 + FINAL_TIME_STEP, FINAL_TIME_STEP)
    print("Propagating the best orbit for the maps...", flush=True)
    results = propagate_rk45(
        times, a_value=constants.earth_radius + float(best["altitude_km"]) * 1000,
        e_value=0, inc=np.radians(float(best["inclination_deg"])),
        raan=np.radians(float(best["raan_deg"])), argp=0, initial_true_anomaly=0,
        include_j2=True, max_step=60, return_states=True,
    )
    x, y, z = results[:, 0], results[:, 1], results[:, 2]
    latitudes = np.degrees(np.arctan2(z, np.hypot(x, y)))
    longitudes = (np.degrees(np.arctan2(y, x) - greenwich_angle(START_TIME)
                             - constants.earth_rotation_rate * times) + 180) % 360 - 180
    del results
    swath = camera_swath_km(float(best["altitude_km"]))
    counts = []
    for latitude, longitude in points:
        distances = distance_km(latitudes, longitudes, latitude, longitude)
        count, _ = pass_summary(times, distances <= swath / 2)
        counts.append(count)

    projection = ccrs.PlateCarree()
    countries = shapereader.Reader(shapereader.natural_earth("110m", "cultural", "admin_0_countries"))
    try:
        finland = next(record.geometry for record in countries.records()
                       if record.attributes["ADMIN"] == "Finland")
    finally:
        countries.close()
    first_day = times <= 86400
    title = (f"{best['family']}, {best['altitude_km']} km, "
             f"inclination {best['inclination_deg']}°, RAAN {best['raan_deg']}°")
    figure, axis = plt.subplots(figsize=(6, 8), subplot_kw={"projection": projection})
    axis.set_extent([19, 32, 59, 71], crs=projection)
    axis.coastlines(resolution="110m")
    axis.add_geometries([finland], projection, facecolor="none", edgecolor="black", linewidth=0.8)
    # Buffer nearby ground-track segments in meters to show the approximate swath.
    near = first_day & (latitudes >= 57) & (latitudes <= 73) & (longitudes >= 15) & (longitudes <= 36)
    indices = np.flatnonzero(near)
    groups = np.split(indices, np.flatnonzero(np.diff(indices) > 1) + 1)
    project = Transformer.from_crs(4326, 3067, always_xy=True)
    corridors = []
    for group in groups:
        if len(group) < 2:
            continue
        x, y = project.transform(longitudes[group], latitudes[group])
        corridors.append(LineString(np.column_stack((x, y))).buffer(swath * 500))
    if corridors:
        axis.add_geometries([unary_union(corridors)], ccrs.epsg(3067),
                            facecolor="tab:blue", edgecolor="none", alpha=0.2)
    for latitude, longitude in split_ground_track(latitudes[first_day], longitudes[first_day]):
        axis.plot(longitude, latitude, color="tab:blue", linewidth=0.7, transform=projection)
    axis.set_title(f"First-day ground track and approximate {swath:.1f} km swath\n{title}")
    figure.savefig(FIGURES_DIR / "ground_track.png", dpi=150, bbox_inches="tight")
    plt.close(figure)

    figure, axis = plt.subplots(figsize=(6, 8), subplot_kw={"projection": projection})
    axis.set_extent([19, 32, 59, 71], crs=projection)
    axis.coastlines(resolution="110m")
    axis.add_geometries([finland], projection, facecolor="none", edgecolor="black", linewidth=0.8)
    site_lat, site_lon = np.array(points).T
    dots = axis.scatter(site_lon, site_lat, c=counts, s=35, cmap="viridis",
                        edgecolors="black", linewidths=0.3, transform=projection)
    figure.colorbar(dots, ax=axis, label="Sampled passes in 30 days", shrink=0.7)
    axis.set_title(f"30-day visits to Finland grid points\n{title}")
    figure.savefig(FIGURES_DIR / "coverage_map.png", dpi=150, bbox_inches="tight")
    plt.close(figure)
    print(f"Saved both maps in {FIGURES_DIR}")


if __name__ == "__main__":
    main()
