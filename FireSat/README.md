# FireSat orbit comparison

This example compares nine circular orbits: LEO, polar, and approximate
Sun-synchronous (SSO) orbits at 450, 500, and 550 km. Here, LEO means an
inclined 75-degree orbit; polar and SSO orbits are also low Earth orbits.

Run from the repository root after installing the dependencies in the main
README:

```bash
python -m FireSat.compare_finland_orbits
```

The script runs the nine cases for seven days at 10-second sampling, then tries two different RAAN
values for the three best cases. RAAN changes the orientation of the orbital
plane. It runs the three best cases for 30 days at 2-second sampling, plus the best 450 km LEO
if that case is not already in the top three. The files
`figures/screening.csv` and `figures/final_comparison.csv` contain the results.
The run can take several minutes. Settings are at the top of the script.

After the comparison, make maps of the highest-ranked 30-day orbit with:

```bash
python -m FireSat.plot_results
```

This reruns that orbit and saves `figures/ground_track.png` (the first day
over Finland with an approximate shaded swath) and `figures/coverage_map.png` (the number of sampled
passes at each Finland grid point over 30 days). The dots represent grid
points; their colors do not show continuous coverage between the points.

The comparison uses a grid of points inside a simplified Finland outline.
Every latitude/longitude cell that intersects the outline gets a representative
point, including partial cells on the border. This covers the outline with
grid cells, but a single point cannot represent every location in its cell.

- **Coverage** is the percentage of points visited at least once during the run.
- **Zero-visit windows** count 24- or 48-hour periods in which no grid point
  is visited. Each complete window starts one hour after the previous one.
- **Longest gap** is the longest time between pass starts for any point,
  including the waits at the start and end. An unvisited point has a gap
  equal to the full simulation duration.
- **Unobserved points** counts points with no sampled visit. **Longest observed
  gap** uses only points with at least one sampled visit; it is empty if no
  points were observed.
- **Mean window coverage** is the average percentage of points visited in
  each 24- or 48-hour window.

The ranking first prefers fewer zero-visit 24-hour windows, then fewer
48-hour windows, higher total coverage, and a shorter longest gap. This is a
simple choice for this study; different mission priorities could change it.

The camera is assumed to have 1,024 pixels across track, 14 micrometer pixels,
and a 75 mm focal length. These are engineering assumptions, not confirmed
flight-camera specifications. The script calculates the field of view from
those values and the swath from altitude and Earth's curvature. A point is
counted as visited when it is within half the swath of the ground track. This
is a simplified circular approximation of the camera footprint. Points are equally weighted,
so coverage is a percentage of grid points, not an exact land-area percentage.
The 10-second sampling can miss short visits. All cases start at the same
epoch and orbital phase, with the baseline RAAN set to zero; these are example
states, not launch trajectories. RK45 includes J2 and uses a spherical Earth.
Clouds, daylight, steering, actual fire detection, and downlink are not modeled.
The small RAAN search does not establish a globally optimal orbit.

Sampling can miss short visits; use a smaller time step to check the results
before making a final mission decision.

## Provisional reference and checks

The grid has 171 representative points. The union of the grid cells covers
the full simplified Finland outline; this does not mean every location in a
cell was tested. The best screened 450 km LEO was included in the 30-day run.

The provisional reference is the 450 km LEO at 75 degrees inclination and
30 degrees RAAN. At 2-second sampling it visits every point and has no empty
24- or 48-hour windows; its longest point gap is 325.47 hours. The 500 km
LEO also has no empty windows and covers every point, with higher mean 24-hour
coverage (20.72% versus 18.80%) and a longer worst point gap (452.14 hours).
The two 550 km SSO finalists cover every point but have 70 empty 24-hour
windows each. The selection reflects the ranking described above.

A seven-day check of the 500 km LEO at 2 seconds increased coverage from
86.55% at 10 seconds to 91.81%, and reduced unobserved points from 23 to 14.
The longest gap remained 168 hours; mean 24-hour coverage increased from
18.60% to 20.88%. Because the differences were significant, all four 30-day
finalists and the maps were rerun at 2 seconds. The initial screening still
uses 10 seconds, so its shortlist could change at finer sampling.

A further 30-day check of the selected 450 km LEO used the same propagation,
coordinate conversion and grid at 2 and 1 second. Both runs covered all
171 points, had no empty 24- or 48-hour windows, and found a longest gap of
325.47 hours. Mean 24-hour coverage changed from 18.80% to 18.84%; mean
48-hour coverage changed from 35.61% to 35.68%. The 2-second result is
retained for the comparison. The [sampling check CSV](figures/sampling_check.csv)
contains both runs; the other finalists were not checked at 1 second.
