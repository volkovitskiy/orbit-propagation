"""Screen nine orbits, then compare the strongest cases over 30 days."""

import csv
from datetime import datetime, timezone
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from orbit import constants, greenwich_angle, ground_track_coordinates, propagate_rk45


START_TIME = datetime(2026, 12, 10, 13, 50, tzinfo=timezone.utc)
TIME_STEP = 10  # seconds between ground-track samples
FINAL_TIME_STEP = 2  # finer sampling for the 30-day finalists
# Camera assumptions: 1024 pixels across track, 14 micrometers per pixel,
# and a 75 mm focal length. These are not verified flight-camera values.
CAMERA_PIXELS = 1024
PIXEL_SIZE_M = 14e-6
FOCAL_LENGTH_M = 0.075
SCREEN_DAYS = 7
FINAL_DAYS = 30
WINDOW_HOURS = (24, 48)
STUDY_DIR = Path(__file__).resolve().parent
RESULTS_DIR = STUDY_DIR / "results"
FIGURES_DIR = STUDY_DIR / "figures"

# The SSO inclinations are approximate and depend on altitude. LEO here means
# an inclined orbit; polar and SSO cases are also physically LEO orbits.
SSO_INCLINATIONS = {450: 97.21, 500: 97.40, 550: 97.59}


def camera_swath_km(altitude_km):
    """Approximate nadir swath across the center of the image on a sphere."""
    half_angle = np.arctan(CAMERA_PIXELS * PIXEL_SIZE_M / (2 * FOCAL_LENGTH_M))
    radius = constants.earth_radius
    ground_angle = np.arcsin((radius + altitude_km * 1000) / radius * np.sin(half_angle)) - half_angle
    return 2 * radius * ground_angle / 1000


def finland_points():
    """Make one point for every grid cell that intersects Finland."""
    from cartopy.io import shapereader

    path = shapereader.natural_earth("110m", "cultural", "admin_0_countries")
    reader = shapereader.Reader(path)
    try:
        finland = next(record.geometry for record in reader.records()
                       if record.attributes["ADMIN"] == "Finland")
    finally:
        reader.close()
    return grid_points(finland)


def grid_points(outline):
    """Place a point inside the Finland part of every intersecting cell."""
    from shapely.geometry import box

    west, south, east, north = outline.bounds
    points = []
    for latitude in np.arange(np.floor(south * 2) / 2, north, 0.5):
        for longitude in np.arange(np.floor(west), east, 1):
            cell = outline.intersection(box(longitude, latitude, longitude + 1, latitude + 0.5))
            if not cell.is_empty and cell.area > 0:
                point = cell.representative_point()
                points.append((point.y, point.x))
    return points


def distance_km(latitude, longitude, site_latitude, site_longitude):
    """Surface distance from ground-track samples to one site."""
    lat = np.radians(latitude)
    lon = np.radians(longitude)
    site_lat = np.radians(site_latitude)
    site_lon = np.radians(site_longitude)
    haversine = (np.sin((lat - site_lat) / 2) ** 2
                 + np.cos(lat) * np.cos(site_lat) * np.sin((lon - site_lon) / 2) ** 2)
    return 2 * constants.earth_radius * np.arcsin(np.sqrt(np.clip(haversine, 0, 1))) / 1000


def pass_summary(times, in_view):
    """Count passes and the longest gap between their starts, including edges."""
    in_view = np.asarray(in_view, dtype=bool)
    starts = times[np.flatnonzero(in_view & ~np.r_[False, in_view[:-1]])]
    boundaries = np.r_[times[0], starts, times[-1]]
    return len(starts), float(np.max(np.diff(boundaries)) / 3600)


def metrics(times, visits):
    """Summarize site coverage, region-wide empty windows and site gaps."""
    coverage = 100 * sum(np.any(site) for site in visits) / len(visits)
    gaps = [pass_summary(times, site)[1] for site in visits]
    observed_gaps = [gap for site, gap in zip(visits, gaps) if np.any(site)]
    result = {"coverage_pct": coverage, "unobserved_points": len(visits) - len(observed_gaps),
              "longest_gap_h": max(gaps),
              "longest_observed_gap_h": max(observed_gaps) if observed_gaps else None}
    duration_hours = int((times[-1] - times[0]) / 3600)
    for width in WINDOW_HOURS:
        # Windows start each hour and must fit completely in the simulation.
        starts = np.arange(0, duration_hours - width + 1) * 3600 + times[0]
        visited_counts = np.zeros(len(starts), dtype=int)
        for site in visits:
            observed_times = times[site]
            indexes = np.searchsorted(observed_times, starts)
            # An observation at the right boundary belongs to the next window.
            found = indexes < len(observed_times)
            found[found] = observed_times[indexes[found]] < starts[found] + width * 3600
            visited_counts += found
        result[f"zero_{width}h"] = int(np.count_nonzero(visited_counts == 0))
        result[f"windows_{width}h"] = len(starts)
        result[f"mean_coverage_{width}h_pct"] = float(100 * visited_counts.mean() / len(visits))
    return result


def baseline_orbits():
    cases = []
    for altitude in (450, 500, 550):
        for family, inclination in (("LEO", 75), ("Polar", 90),
                                    ("SSO", SSO_INCLINATIONS[altitude])):
            cases.append({"family": family, "altitude_km": altitude,
                          "inclination_deg": inclination, "raan_deg": 0})
    return cases


def evaluate(case, days, points, sample_step=None):
    if sample_step is None:
        sample_step = TIME_STEP
    print(f"Running {days} days at {sample_step} seconds: {case}", flush=True)
    times = np.arange(0, days * 86400 + sample_step, sample_step)
    results = propagate_rk45(
        times, a_value=constants.earth_radius + case["altitude_km"] * 1000,
        e_value=0, inc=np.radians(case["inclination_deg"]),
        raan=np.radians(case["raan_deg"]), argp=0, initial_true_anomaly=0,
        include_j2=True, max_step=60, return_states=True,
    )
    x, y, z = results[:, 0], results[:, 1], results[:, 2]
    latitudes = np.degrees(np.arctan2(z, np.hypot(x, y)))
    longitudes = (np.degrees(np.arctan2(y, x) - greenwich_angle(START_TIME)
                             - constants.earth_rotation_rate * times) + 180) % 360 - 180
    del results
    swath = camera_swath_km(case["altitude_km"])
    visits = []
    for latitude, longitude in points:
        distances = distance_km(latitudes, longitudes, latitude, longitude)
        visits.append(distances <= swath / 2)
    return {**case, "swath_km": swath, "days": days, "sample_step_s": sample_step,
            "points": len(points), **metrics(times, visits)}


def rank(row):
    """Prefer fewer empty windows, then more coverage and a shorter worst gap."""
    return (row["zero_24h"], row["zero_48h"], -row["coverage_pct"], row["longest_gap_h"])


def save_table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            rounded = {key: round(value, 2) if isinstance(value, (float, np.floating)) else value
                       for key, value in row.items()}
            writer.writerow(rounded)


def main():
    points = finland_points()
    if not points:
        raise ValueError("The Finland grid is empty")
    RESULTS_DIR.mkdir(exist_ok=True)
    baseline = [evaluate(case, SCREEN_DAYS, points) for case in baseline_orbits()]
    baseline.sort(key=rank)

    # Try two other orbital plane orientations for the three best baselines.
    variations = []
    for row in baseline[:3]:
        for raan in (30, 330):
            case = {key: row[key] for key in ("family", "altitude_km", "inclination_deg")}
            case["raan_deg"] = raan
            variations.append(evaluate(case, SCREEN_DAYS, points))
    screening = sorted(baseline + variations, key=rank)
    save_table(RESULTS_DIR / "screening.csv", screening)

    # Keep the best 450 km inclined LEO in the final comparison too.
    selected = screening[:3]
    leo_450 = next(row for row in screening if row["family"] == "LEO" and row["altitude_km"] == 450)
    if leo_450 not in selected:
        selected.append(leo_450)
    finalists = []
    for row in selected:
        case = {key: row[key] for key in ("family", "altitude_km", "inclination_deg", "raan_deg")}
        finalists.append(evaluate(case, FINAL_DAYS, points, FINAL_TIME_STEP))
    finalists.sort(key=rank)
    save_table(RESULTS_DIR / "final_comparison.csv", finalists)
    print(f"Best by the stated ranking: {finalists[0]}")
    print(f"Saved results in {RESULTS_DIR}")


if __name__ == "__main__":
    main()
