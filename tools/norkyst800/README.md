# tools/norkyst800

Data tooling for boundary current forcing of the multilayer solver from
NorKyst-800m (met.no THREDDS). Work package C of
`multiLayerOcean2/docs/current_forcing_plan.md`.

| file | purpose |
|---|---|
| `fetch_norkyst800.py` | download a small box of `zeta`, `u_eastward`, `v_northward` for a time window, write the compact netCDF4 file the CFDwavemaker `[current data]` reader consumes, print a summary, optional quicklook PNG |
| `make_synthetic_norkyst.py` | write a file with the same layout from analytic fields (uniform or oblique current, vertical shear, sinusoidal tide in level and current, optional land strip) for offline reader tests |
| `LAYOUT.md` | what the server really serves (catalogue, naming, archive dates, full `ncdump -h`, v3 differences) and every difference from the plan's assumed layout |
| `examples/` | the two quicklook PNGs of the worked examples, a tiny real subset (4 x 4 cells, 3 hourly slices, 50 kB) and a small synthetic file |

Requirements. `python3` with numpy, xarray, netCDF4, pyproj, matplotlib.
Network access to `https://thredds.met.no`. Always call the scripts as
`python3 script.py`, never `python`.

## fetch_norkyst800.py

```
python3 fetch_norkyst800.py (--bbox LON0 LON1 LAT0 LAT1 | --utm ZONE XMIN XMAX YMIN YMAX)
        --start YYYY-MM-DDTHH:MM --end YYYY-MM-DDTHH:MM --out file.nc
        [--margin M] [--product zdepths|zdepths-v3] [--plot [PNG]] [--dry-run]
        [--hint-zone Z] [--summary-only] [--aggregate-url URL] [--var-u ...]
```

* The box is given in WGS84 degrees or in UTM metres (northern hemisphere
  zone `ZONE`, easting then northing). `--margin` (default 2000 m) is added
  around it before the index window is computed.
* The box outline is projected with pyproj onto the model's own polar
  stereographic plane (taken from the `grid_mapping` attributes of the
  file) and converted to an index window on the 800 m lattice. Only that
  window is read from the server (OPeNDAP constraint, a few hundred kB for
  a 10 km box and 6 h).
* `--product zdepths` (default) is the v2 archive
  `fou-hi/norkyst800m-1h`, one file per day, 2017-02-20 to 2025-10-05 with
  gaps. The script downloads the catalogue, picks the daily files that cover
  the window, opens each with xarray, subsets and concatenates along time.
  Missing days are reported by date and the script stops.
* `--product zdepths-v3` is the NorKyst v3 best-estimate aggregation
  `fou-hi/norkystv3_800m_m00_be`, 2024-01-01 to today plus five days of
  forecast. One request, same output layout (velocities stay packed shorts,
  15 depth levels down to 300 m, different grid). Use it for dates after
  2025-10-05 and prefer it for 2024 onwards (it is the operational model).
* Times are UTC and inclusive, slices are on the full hour. Ask for at least
  one hour more than the simulation on both ends so that the reader's linear
  time interpolation is always bracketed.
* `--dry-run` prints the sources and the index window and downloads nothing.
* `--plot` writes `<out>_quicklook.png` (or the given name) with the
  time-mean surface current as a quiver over the box, land cells shaded
  with the coastline implied by the mask, the centre cell marked, and the
  zeta time series at that cell.
* `--summary-only` re-prints the summary (and the plot) of an existing file.

The output contains `time`, `depth`, `X`, `Y`, `lon`, `lat`, `h`, `mask`
(derived, 1 water 0 land), `zeta`, `u_eastward`, `v_northward` and the
`projection_stere` grid mapping variable, with all CF attributes of the
source kept, plus global attributes with the source URLs, the request box
(lon/lat and UTM), the server index window, the creation time and the
command line. See `LAYOUT.md` section 5 for the header.

### Worked example 1, Svenner (outer Oslofjord)

Centre 59.0 N, 10.1 E, box about 10 km, 6 h on 2025-09-15.

```
python3 fetch_norkyst800.py --bbox 10.013 10.187 58.955 59.045 \
    --start 2025-09-15T06:00 --end 2025-09-15T12:00 \
    --out svenner_20250915_06_12.nc --plot
```

Result (summary printed by the script)

```
sources (1): .../dodsC/fou-hi/norkyst800m-1h/NorKyst-800m_ZDEPTHS_his.an.2025091500.nc
index window   : Y[144:168] X[401:425]  ->  24 x 24 cells
time coverage  : 2025-09-15 06:00 .. 12:00 UTC, 7 slices, step 3600 s
land cells     : 40.5 % of the box
centre cell    : lon 10.0989 lat 59.0023 h=38.8 m
centre surface current (time mean): u=-0.276 v=0.066 |u|=0.366 m/s
centre zeta    : mean -0.076 m, range 0.247 m (min -0.236 max 0.011)
footprint mean surface current: |u|=0.566 m/s
```

Quicklook `examples/svenner_20250915_06_12_quicklook.png`. A tiny crop
of the same day (4 x 4 cells, 06 to 08 UTC) is
`examples/svenner_tiny_20250915_06_08.nc`, made with

```
python3 fetch_norkyst800.py --bbox 10.09 10.11 58.995 59.005 --margin 0 \
    --start 2025-09-15T06:00 --end 2025-09-15T08:00 \
    --out examples/svenner_tiny_20250915_06_08.nc
```

### Worked example 2, Vestland (outer coast west of Bergen)

Centre 60.4 N, 4.9 E, box about 10 km, same 6 h.

```
python3 fetch_norkyst800.py --bbox 4.809 4.991 60.355 60.445 \
    --start 2025-09-15T06:00 --end 2025-09-15T12:00 \
    --out vestland_20250915_06_12.nc --plot
```

```
index window   : Y[559:583] X[405:429]  ->  24 x 24 cells
time coverage  : 2025-09-15 06:00 .. 12:00 UTC, 7 slices
land cells     : 25.5 % of the box
centre cell    : lon 4.9001 lat 60.4032 h=88.2 m
centre surface current (time mean): u=-0.043 v=0.013 |u|=0.055 m/s
centre zeta    : mean -0.356 m, range 0.362 m (min -0.513 max -0.151)
footprint mean surface current: |u|=0.193 m/s
```

Quicklook `examples/vestland_20250915_06_12_quicklook.png`.

The same box in UTM zone 33 instead of degrees (dry run)

```
python3 fetch_norkyst800.py --utm 33 215000 225000 6545000 6555000 --margin 1000 \
    --start 2025-09-15T06:00 --end 2025-09-15T12:00 --out box.nc --dry-run
```

## make_synthetic_norkyst.py

```
python3 make_synthetic_norkyst.py --utm-zone 33 --utm XMIN XMAX YMIN YMAX \
    --start ... --end ... [--dt 3600] --out file.nc \
    [--speed S --direction D | --u0 U --v0 V] [--grad-u G --grad-v G] [--shear F] \
    [--tide-amp A --tide-current C --tide-period T --tide-phase P] [--level L] \
    [--h H] [--depths ...] [--land east|west|north|south WIDTH]
```

The grid is an 800 m lattice in the real NorKyst v2 projection covering the
given UTM box, with true `lon`/`lat` per cell, so the reader's lon/lat to
UTM conversion is exercised. Fields are defined in the UTM frame of
`--utm-zone` (easting E, northing N, depth z, time t since `--start`)

```
U = (u0 + grad_u (E - Ec) + ut sin(w t + phi)) (1 - shear min(z,h)/h)
V = (v0 + grad_v (N - Nc) + vt sin(w t + phi)) (1 - shear min(z,h)/h)
zeta = level + tide_amp sin(w t + phi),  w = 2 pi / tide_period
```

`--direction` is the direction the current flows towards, degrees clockwise
from north. The tidal current `(ut, vt)` has amplitude `--tide-current`
along the mean direction. Below `h` and on land the fill values are written
exactly as in the real files. All parameters are stored as `synthetic_*`
global attributes so a test can recompute the expected value at any point.

Example (the file in `examples/synthetic_oblique_tide.nc`)

```
python3 make_synthetic_norkyst.py --utm-zone 33 --utm 216000 221000 6548000 6553000 \
    --start 2025-09-15T06:00 --end 2025-09-15T12:00 --dt 3600 \
    --speed 0.5 --direction 30 --tide-current 0.2 --tide-amp 0.4 --tide-period 44714 \
    --h 60 --shear 0.5 --land east 1500 --out examples/synthetic_oblique_tide.nc
```

Checked values at the surface are u = 0.250, v = 0.433 m/s at t = 0 (tide
phase 0), u = 0.198 at 25 m depth, zeta = 0.399 m at t = 3 h, and the land
strip starts at easting 223000 to within one cell.

## From the fetched file to the solver's `[current data]` keywords

1. **Pick the simulation window first.** Decide the UTC instant that is
   `t = 0` of the simulation and its duration. Fetch at least one hour more
   on both sides. The archive limits which events can be forced at all. The
   v2 hourly archive starts on 2017-02-20 (with a 70 day gap in summer 2017
   and a 21 day gap in summer 2018) and ends on 2025-10-05. The v3
   aggregate starts on 2024-01-01 and runs to the present. Nothing earlier
   than 2017-02-20 exists at 800 m hourly resolution, so older storms
   cannot be forced from NorKyst-800m. A case that is not tied to a real
   event can use any date in the archive, and the existing Vestland and
   Svenner setups can be given a date from the archive for that purpose.
2. **Choose the box.** The box must cover the whole solver domain plus a
   margin (default 2 km). The solver domain is a rectangle in the domain
   frame, so project its four corners to UTM (or lon/lat) and take their
   extent. `--utm ZONE ...` is the natural choice when the domain is
   already defined in UTM (STL seabed, `[seabed]` section).
3. **utm_zone.** Any zone works mathematically because the reader maps the
   file's lon/lat into the zone you name. Use the zone of your seabed and
   domain definition (the Norwegian cases in this project use zone 33). The
   natural zone is 32 for the Oslofjord and 31 or 32 for Bergen. The
   further the domain is from the zone's central meridian, the larger the
   angle between UTM grid north and true north (meridian convergence,
   `(lon - lon0) sin(lat)`, -4.2 degrees at Svenner in zone 33, -8.8
   degrees at Vestland in zone 33). The fetched velocities are true
   east/north components, so this angle has to be applied somewhere. The
   reader is expected to do it (see `LAYOUT.md` item 7). Until that is
   confirmed, add the convergence to `rotation` by hand.
4. **x_shift, y_shift.** The domain frame is `x = easting - x_shift`,
   `y = northing - y_shift`. Set them to the UTM coordinates (in
   `utm_zone`) of the point that is `(0, 0)` in the solver, which is the
   domain origin used when the seabed STL or the `[general input data]`
   grid was set up. The summary printed by the fetch tool lists the
   south-west corner and the centre of the box in the natural zone and in
   `--hint-zone` (default 33), as a starting point when a new domain is
   placed on the box. For Svenner centred at 59.0 N 10.1 E the centre is
   easting 218645, northing 6550374 in zone 33 (563196 / 6540572 in zone
   32). For Vestland at 60.4 N 4.9 E it is 274177 / 6702989 in zone 32 and
   -55054 / 6738662 in zone 33 (a negative easting is legal but a sign that
   zone 32 fits better).
5. **rotation.** Angle of the domain x-axis measured from UTM grid east,
   counter-clockwise, degrees. 0 when the domain is east/north aligned.
   Must match the rotation used for the wave kinematics and the seabed.
6. **time_t0.** `yyyymmddHHMMSS` in UTC of simulation `t = 0`. It must lie
   inside the fetched window and `time_t0 + duration` must stay before the
   last slice. The summary prints the first and last slice in this format.
   The file's `time` axis is `seconds since 1970-01-01 00:00:00` UTC, which
   is what the reader parses.
7. **Other keywords.** The current velocity is ramped by the `[ramps]`
   section (`time_rampup_current t0 t1`, or the plain `time_rampup`; the
   level is never ramped). `level_shift` corrects the datum of `zeta`. NorKyst `zeta`
   is relative to the model geoid, not to chart datum or to the mean of the
   fetched window. If the solver's still water level is meant to be the
   mean level of the window, set `level_shift` to minus the mean zeta
   printed in the summary (0.076 for the Svenner example, 0.356 for
   Vestland). `horizontal_fill nearest` and `vertical_fill nearest` are the
   right defaults for boundaries that touch the coast or lie deeper than
   the last valid level.

A complete section for the Svenner example, domain origin placed 2 km
inside the south-west corner of the fetched box in zone 33 (corner 213281 /
6545742 from the summary), run starting 07:00 UTC

```
[ramps]
time_rampup_current 0. 60.

[current data]
filename          svenner_20250915_06_12.nc
time_t0           20250915070000
utm_zone          33
x_shift           215300.
y_shift           6547700.
rotation          0.
level_shift       0.076
use_level         1
horizontal_fill   nearest
vertical_fill     nearest
preserve          velocity
dispersion        none
```

## Notes

* Downloaded data are treated as data. The scripts never execute anything
  from the download directory. Keep real downloads out of the repository
  (scratch directory), only the small examples live under `examples/`.
* The v2 server files are 5.3 GB each. Never download whole files, the
  OPeNDAP subset used here is a few hundred kB.
* The THREDDS catalogue is fetched on every run (1 MB). Without network
  only `--summary-only` and the synthetic generator work.
