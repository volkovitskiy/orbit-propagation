# FireSat | Wildfire monitoring in Finland

How often could one satellite image the same place in Finland? This study
compares possible orbits using 171 points across the country.

The **450 km orbit at 75° inclination and 30° RAAN** ranked first among the
four finalists. Over 30 days, the camera passed within range of every point.
Every 24-hour window we checked included a visit somewhere in Finland.
Yet the longest wait at a single point was **325.47 hours (13.6 days)**.

![Number of passes at each of the 171 points in Finland over 30 days](figures/coverage_map.png)

Each dot shows how many times the camera came within range of that point.
Even places with similar totals can have different waits between passes.

## The four finalists

| Altitude | Inclination | Starting RAAN | Empty 24 h windows | Mean 24 h coverage | Maximum local gap |
|---|---|---|---:|---:|---:|
| 450 km | 75° | 30° | 0 | 18.80% | 325.47 h |
| 500 km | 75° | 330° | 0 | 20.72% | 452.14 h |
| 550 km | 97.59° | 330° | 70 | 18.91% | 345.48 h |
| 550 km | 97.59° | 0° | 70 | 17.88% | 350.62 h |

[Full comparison](results/final_comparison.csv) · [First day over Finland](figures/ground_track.png)

## How much does the starting angle matter?

RAAN (right ascension of the ascending node) sets the orientation of the
orbital plane. The two leading finalists had different starting angles,
so altitude alone cannot explain the difference in their gaps.

We tested 12 angles at each altitude, keeping the start time, inclination
and initial position within the orbital plane fixed. At **30°**, the
maximum gap was **325.47 hours at 450 km** and **444.05 hours at 500 km**.

![Maximum local gap in hours at 12 starting angles for each altitude. The dashed line marks 30°.](figures/starting_angle_gaps.png)

At 450 km, ten of the twelve angles gave the same gap to two decimal places.
The exceptions were 270° (308.82 hours) and 0° (436.53 hours).
At 500 km, the gap ranged from 419.35 hours at 150° to 624.15 hours at 0°.

## Conclusion

The 500 km finalist covered more of the grid in an average day. Both
inclined finalists tied on empty windows and total coverage, so the shorter
maximum wait at 450 km decided the ranking. The difference was about 5.3 days.

The maps and station study use the original 30° reference. In the separate
[24-run comparison](results/starting_angle_gaps.csv), changing the 450 km
orbit to 270° shortened the maximum wait by another 16.65 hours. That makes
270° a useful candidate to test across other start dates.

## How the comparison works

1. Start with nine circular orbits at 450, 500 and 550 km. At each altitude,
   try a 75° inclined orbit (labelled LEO in the CSV), a polar orbit and an
   approximate Sun-synchronous orbit (SSO). All start at 0° RAAN.
2. [Screen the orbits](results/screening.csv) for seven days at 10-second
   intervals. Test the top three again at 30° and 330° RAAN.
3. Rank all cases and keep the top three. Include the best 450 km inclined
   orbit if it missed the top three. Run these finalists for 30 days at
   2-second intervals and rank them again.

The ranking checks the following measures in order, moving to the next
one when cases tie.

- **Empty windows.** Count 24-hour windows with no visit anywhere on the
  grid, then do the same for 48 hours. Fewer is better. A new window
  starts each hour, so windows overlap. Only complete windows count.
- **Total coverage.** Prefer the orbit that visits more points at least once.
  Mean 24-hour coverage in the table averages the percentage visited in
  each window and is shown for context.
- **Maximum local gap.** For each point, measure the time between consecutive
  pass starts. Include the waits from the simulation start to the first pass
  and from the last pass start to the end. Take the longest wait across all
  points. A point with no visits gets the full simulation duration.
  The CSV also reports the longest gap among visited points only.

### Sampling check

Short passes can fall between samples. In a seven-day check of the 500 km
inclined orbit, coverage rose from 86.55% at 10 seconds to 91.81% at
2 seconds. Finer sampling could change the shortlist.

For the 450 km reference, [1-second and 2-second samples](results/sampling_check.csv)
both gave a maximum gap of 325.47 hours over 30 days. Mean 24-hour coverage
was 18.84% and 18.80%, respectively. Only this orbit was checked at 1 second.

## Run the study

You can browse the [CSV results](results/) and [maps and charts](figures/)
without running the simulations. To reproduce them, follow the
[setup instructions](../README.md#setup) and run the commands from the repository root.
The comparison and angle study can each take several minutes.

| Command | What it produces |
|---|---|
| `python -m FireSat.compare_finland_orbits` | Screening and final comparison CSVs |
| `python -m FireSat.plot_results` | Ground track and coverage maps for the first row of the final comparison |
| `python -m FireSat.starting_angle_study` | Independent 24-case comparison and chart |
| `python -m FireSat.export_ground_track` | Local 75 MB file at `FireSat/results/selected_orbit_ground_track.csv` |
| `python -m FireSat.contact_study` | Station contact times and charts using the local export |

Run the export before the contact study and repeat it whenever the selected
orbit changes. The export contains UTC time, latitude, longitude and altitude
in meters every 2 seconds, including both endpoints.

## Model assumptions

- **Grid.** Each 0.5° latitude by 1° longitude cell that overlaps Finland
  has one point inside the Natural Earth outline, including border cells.
  Each point carries equal weight. Coverage measures the fraction of points
  visited and can miss gaps between them.
- **Camera.** The assumed camera has 1,024 pixels across the image, a 14 µm
  pixel pitch and a 75 mm focal length. At 450 km the estimated swath is
  86 km wide. A visit counts when the ground track comes within half the
  swath width of a point. Clouds, daylight, steering and fire detection
  are outside the model.
- **Orbit.** All runs start on 10 December 2026 at 13:50 UTC with zero
  argument of perigee and initial true anomaly. RK45 includes the J2
  gravity effect from Earth's equatorial bulge. Ground coordinates use a
  rotating sphere of radius 6,378 km, geocentric latitude and east-positive
  longitude. Earth rotation uses approximate Greenwich mean sidereal time
  with UTC in place of UT1.

## Ground-station contacts

With the reference orbit, at least one of the two stations could see the
satellite for **50.3 minutes per day on average**. Aalto alone averaged
29.6 minutes and Sodankylä alone averaged 42.9 minutes.

The model counts time above a 10° elevation threshold at
[Aalto OH2AGS-1](https://network.satnogs.org/stations/2736/)
(60.187° N, 24.818° E, 20 m) and
[FMI Sodankylä](https://nsdc.fmi.fi/data/ground_station)
(67°22′ N, 26°39′ E, assumed altitude 0 m). It treats both latitudes as
geocentric. Contacts start at the first visible sample and end at the
first sample below the threshold or the end of the run.

Overlapping contacts count once. Each day spans 24 hours from the simulation
start. These times describe geometric visibility. Actual data transfer also
depends on station availability, scheduling, handovers and the radio link.

[Contact statistics](results/contact_statistics.csv) · [UTC contact windows](results/station_contact_windows.csv) · [Daily totals](results/daily_contact_time.csv)

[Daily contact chart](figures/daily_contact_time.png) · [Contact durations](figures/contact_duration_distribution.png) · [Station comparison](figures/station_configuration_comparison.png)
