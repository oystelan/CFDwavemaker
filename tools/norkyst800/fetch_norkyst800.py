#!/usr/bin/env python3
"""
fetch_norkyst800.py  --  download a small box of NorKyst-800m (ZDEPTHS) current
and sea level data from the met.no THREDDS server and write it as a compact
netCDF4 file for the CFDwavemaker [current data] reader.

Two archives are supported (see LAYOUT.md for what was found on the server):

  --product zdepths     NorKyst-800m v2 hourly analysis files, one file per day,
                        catalogue fou-hi/norkyst800m-1h, 2017-02-20 .. 2025-10-05.
                        No aggregated endpoint exists, so the per-day files are
                        opened with xarray over OPeNDAP, subset by index on the
                        server and concatenated along time.
  --product zdepths-v3  NorKyst v3 800 m best-estimate aggregation
                        fou-hi/norkystv3_800m_m00_be (one OPeNDAP endpoint,
                        2024-01 onwards, different grid, 15 depth levels).

The output keeps the source layout (1D X/Y projection coordinates, 2D lon/lat,
polar stereographic grid_mapping variable, packed shorts where the source uses
them, _FillValue on land) and adds a derived land mask, plus global attributes
with the source URLs, the request box and the creation time.

Examples
  python3 fetch_norkyst800.py --bbox 10.0 10.2 58.95 59.05 \
      --start 2025-09-15T06:00 --end 2025-09-15T12:00 --out svenner.nc --plot
  python3 fetch_norkyst800.py --utm 33 -30000 -20000 6700000 6710000 \
      --start 2025-09-15T06:00 --end 2025-09-15T12:00 --out box.nc --dry-run
"""

import argparse
import datetime as dt
import math
import os
import re
import sys
import urllib.request
import warnings

import numpy as np

# all-NaN columns (land) are expected when averaging the box
warnings.filterwarnings("ignore", message="Mean of empty slice")
warnings.filterwarnings("ignore", message="All-NaN slice encountered")

THREDDS = "https://thredds.met.no/thredds"

PRODUCTS = {
    "zdepths": dict(
        catalog=THREDDS + "/catalog/fou-hi/norkyst800m-1h/catalog.xml",
        dods_base=THREDDS + "/dodsC/fou-hi/norkyst800m-1h/",
        file_re=re.compile(r"NorKyst-800m_ZDEPTHS_his\.(an|fc)\.(\d{10})\.nc"),
        aggregate=None,
        description="NorKyst-800m v2 ZDEPTHS hourly analysis files",
    ),
    "zdepths-v3": dict(
        catalog=None,
        dods_base=None,
        file_re=None,
        aggregate=THREDDS + "/dodsC/fou-hi/norkystv3_800m_m00_be",
        description="NorKyst v3 800 m ZDEPTHS hourly best-estimate aggregation",
    ),
}

# Variables copied to the output (in this order). Missing ones are skipped
# with a warning so a slightly different source layout still produces a file.
STATIC_VARS = ["X", "Y", "depth", "lon", "lat", "h"]
TIME_VARS = ["zeta", "u_eastward", "v_northward"]
DROP_ATTRS = {"_ChunkSizes", "DODS_EXTRA.Unlimited_Dimension", "_Unsigned"}

# Quicklook colours (dataviz reference palette, slot 1 blue plus neutrals)
C_SERIES = "#2a78d6"
C_LAND = "#d8d6cf"
C_TEXT = "#0b0b0b"
C_GRID = "#e6e4de"


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
def parse_time(s):
    for fmt in ("%Y-%m-%dT%H:%M", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M",
                "%Y-%m-%dT%H", "%Y-%m-%d", "%Y%m%d%H%M%S", "%Y%m%d%H"):
        try:
            return dt.datetime.strptime(s, fmt)
        except ValueError:
            pass
    raise argparse.ArgumentTypeError(
        "time '%s' not understood, use YYYY-MM-DDTHH:MM (UTC)" % s)


def epoch(t):
    return (t - dt.datetime(1970, 1, 1)).total_seconds()


def utm_epsg(zone, north=True):
    return "EPSG:%d" % ((32600 if north else 32700) + int(zone))


def utm_zone_from_lon(lon):
    return int(math.floor((lon + 180.0) / 6.0)) + 1


def fetch_text(url, timeout=120):
    with urllib.request.urlopen(url, timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")


def list_catalog_files(product):
    """Return {date: {'an': name, 'fc': name}} from the THREDDS catalogue."""
    p = PRODUCTS[product]
    txt = fetch_text(p["catalog"])
    files = {}
    for m in p["file_re"].finditer(txt):
        kind, stamp = m.group(1), m.group(2)
        day = dt.date(int(stamp[0:4]), int(stamp[4:6]), int(stamp[6:8]))
        files.setdefault(day, {})[kind] = m.group(0)
    if not files:
        raise RuntimeError("no files matched in catalogue " + p["catalog"])
    return files


def crs_from_grid_mapping(attrs):
    """Build a pyproj CRS from the grid_mapping attributes (proj4 preferred)."""
    from pyproj import CRS
    if "proj4" in attrs:
        return CRS.from_proj4(str(attrs["proj4"]))
    if attrs.get("grid_mapping_name") == "polar_stereographic":
        s = ("+proj=stere +lat_0=%g +lat_ts=%g +lon_0=%g +x_0=%g +y_0=%g "
             "+a=%g +b=%g +units=m +no_defs" % (
                 attrs.get("latitude_of_projection_origin", 90.0),
                 attrs.get("standard_parallel", 60.0),
                 attrs.get("straight_vertical_longitude_from_pole", 70.0),
                 attrs.get("false_easting", 0.0),
                 attrs.get("false_northing", 0.0),
                 attrs.get("semi_major_axis", 6378137.0),
                 attrs.get("semi_minor_axis", 6356752.3142)))
        return CRS.from_proj4(s)
    raise RuntimeError("grid_mapping not understood: %s" % attrs)


def box_corners_lonlat(args):
    """Return (lon, lat) arrays sampling the outline of the request box, plus
    a dict describing the box for the global attributes."""
    from pyproj import Transformer
    n = 25
    if args.bbox:
        lon0, lon1, lat0, lat1 = args.bbox
        s = np.linspace(0.0, 1.0, n)
        lons = np.r_[lon0 + (lon1 - lon0) * s, np.full(n, lon1),
                     lon1 - (lon1 - lon0) * s, np.full(n, lon0)]
        lats = np.r_[np.full(n, lat0), lat0 + (lat1 - lat0) * s,
                     np.full(n, lat1), lat1 - (lat1 - lat0) * s]
        info = dict(kind="lonlat", lon0=lon0, lon1=lon1, lat0=lat0, lat1=lat1)
        zone = utm_zone_from_lon(0.5 * (lon0 + lon1))
        tr = Transformer.from_crs("EPSG:4326", utm_epsg(zone), always_xy=True)
        ex, ny = tr.transform(lons, lats)
        info.update(utm_zone=zone, xmin=float(ex.min()), xmax=float(ex.max()),
                    ymin=float(ny.min()), ymax=float(ny.max()))
        return lons, lats, info
    zone, xmin, xmax, ymin, ymax = args.utm
    zone = int(zone)
    s = np.linspace(0.0, 1.0, n)
    xs = np.r_[xmin + (xmax - xmin) * s, np.full(n, xmax),
               xmax - (xmax - xmin) * s, np.full(n, xmin)]
    ys = np.r_[np.full(n, ymin), ymin + (ymax - ymin) * s,
               np.full(n, ymax), ymax - (ymax - ymin) * s]
    tr = Transformer.from_crs(utm_epsg(zone), "EPSG:4326", always_xy=True)
    lons, lats = tr.transform(xs, ys)
    info = dict(kind="utm", utm_zone=zone, xmin=xmin, xmax=xmax,
                ymin=ymin, ymax=ymax, lon0=float(lons.min()),
                lon1=float(lons.max()), lat0=float(lats.min()),
                lat1=float(lats.max()))
    return lons, lats, info


def index_window(lons, lats, margin, X, Y, crs):
    """Project the box outline to the model grid plane and return the index
    slices (jy, ix) covering it with the margin, clamped to the grid."""
    from pyproj import Transformer
    tr = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    px, py = tr.transform(lons, lats)
    dx = float(np.median(np.diff(X)))
    dy = float(np.median(np.diff(Y)))
    x0, x1 = px.min() - margin, px.max() + margin
    y0, y1 = py.min() - margin, py.max() + margin
    i0 = int(np.floor((x0 - X[0]) / dx))
    i1 = int(np.ceil((x1 - X[0]) / dx))
    j0 = int(np.floor((y0 - Y[0]) / dy))
    j1 = int(np.ceil((y1 - Y[0]) / dy))
    nx, ny = len(X), len(Y)
    if i1 < 0 or j1 < 0 or i0 >= nx or j0 >= ny:
        raise RuntimeError("request box lies outside the model grid "
                           "(grid x %g..%g, y %g..%g, box x %g..%g y %g..%g)"
                           % (X[0], X[-1], Y[0], Y[-1], x0, x1, y0, y1))
    clipped = i0 < 0 or j0 < 0 or i1 >= nx or j1 >= ny
    i0, j0 = max(i0, 0), max(j0, 0)
    i1, j1 = min(i1, nx - 1), min(j1, ny - 1)
    if clipped:
        print("WARNING: box clipped to the model grid edge", file=sys.stderr)
    return slice(j0, j1 + 1), slice(i0, i1 + 1), (px, py)


def raw_to_phys(var_attrs, raw):
    """Apply CF packing and _FillValue, returning a float array with NaN."""
    a = np.asarray(raw).astype("f8")
    fill = var_attrs.get("_FillValue", None)
    if fill is not None:
        a[np.asarray(raw) == np.asarray(raw).dtype.type(fill)] = np.nan
    sf = float(var_attrs.get("scale_factor", 1.0))
    ao = float(var_attrs.get("add_offset", 0.0))
    return a * sf + ao


# ----------------------------------------------------------------------------
# source access
# ----------------------------------------------------------------------------
def open_raw(url):
    import xarray as xr
    # decode_cf=False keeps the packed integers and the CF attributes
    # (_FillValue, scale_factor, add_offset) exactly as stored, so the output
    # can reproduce the source layout byte for byte.
    return xr.open_dataset(url, decode_cf=False, engine="netcdf4",
                           cache=False)


def plan_sources(product, t0, t1, aggregate_url=None):
    """Return a list of (url, time_selector) to read, in time order.
    time_selector is None for 'select by value later' (aggregate) or a
    (kind, name) tag for per-day files."""
    p = PRODUCTS[product]
    agg = aggregate_url or p["aggregate"]
    if agg:
        return [(agg, "aggregate")], None
    files = list_catalog_files(product)
    days = sorted(files)
    missing = []
    plan = []
    d = t0.date()
    while d <= t1.date():
        if d in files:
            kinds = files[d]
            name = kinds.get("an") or kinds.get("fc")
            plan.append((p["dods_base"] + name, "file"))
        else:
            missing.append(d)
        d += dt.timedelta(days=1)
    if missing:
        raise RuntimeError(
            "catalogue has no file for %d day(s) in the window: %s\n"
            "archive covers %s .. %s (with gaps), see LAYOUT.md"
            % (len(missing), ", ".join(str(m) for m in missing),
               days[0], days[-1]))
    return plan, (days[0], days[-1])


# ----------------------------------------------------------------------------
# main fetch
# ----------------------------------------------------------------------------
def fetch(args):
    import xarray as xr

    t0, t1 = args.start, args.end
    if t1 <= t0:
        raise SystemExit("--end must be after --start")

    plan, archive_range = plan_sources(args.product, t0, t1, args.aggregate_url)
    print("product        : %s (%s)" % (args.product,
                                        PRODUCTS[args.product]["description"]))
    if archive_range:
        print("archive range  : %s .. %s (daily files, gaps possible)"
              % archive_range)
    print("sources (%d):" % len(plan))
    for url, _ in plan:
        print("   " + url)

    # --- open the first source for grid metadata -------------------------
    first = open_raw(plan[0][0])
    names = {}
    for key, cands in (("u", [args.var_u, "u_eastward"]),
                       ("v", [args.var_v, "v_northward"]),
                       ("zeta", [args.var_zeta, "zeta"]),
                       ("h", [args.var_h, "h"]),
                       ("depth", [args.var_depth, "depth"])):
        for c in cands:
            if c and c in first.variables:
                names[key] = c
                break
        else:
            raise SystemExit("variable for %s not found (tried %s); file has %s"
                             % (key, cands, list(first.variables)))
    uvar = first[names["u"]]
    gm_name = uvar.attrs.get("grid_mapping")
    if gm_name is None or gm_name not in first.variables:
        raise SystemExit("no grid_mapping on %s" % names["u"])
    gm_attrs = dict(first[gm_name].attrs)
    crs = crs_from_grid_mapping(gm_attrs)
    xdim, ydim = uvar.dims[-1], uvar.dims[-2]
    X = np.asarray(first[xdim].values, dtype="f8")
    Y = np.asarray(first[ydim].values, dtype="f8")

    lons, lats, box = box_corners_lonlat(args)
    jsl, isl, _ = index_window(lons, lats, args.margin, X, Y, crs)
    nyb, nxb = jsl.stop - jsl.start, isl.stop - isl.start
    print("grid mapping   : %s (%s)" % (gm_name, gm_attrs.get("grid_mapping_name")))
    print("grid           : %s=%d %s=%d, spacing %.0f m, %d depth levels"
          % (xdim, len(X), ydim, len(Y), np.median(np.diff(X)),
             first.sizes.get(names["depth"], 0)))
    print("request box    : lon %.4f..%.4f lat %.4f..%.4f, margin %.0f m"
          % (box["lon0"], box["lon1"], box["lat0"], box["lat1"], args.margin))
    print("index window   : %s[%d:%d] %s[%d:%d]  ->  %d x %d cells"
          % (ydim, jsl.start, jsl.stop, xdim, isl.start, isl.stop, nxb, nyb))

    if args.dry_run:
        print("dry run, nothing downloaded")
        return None

    # --- read the time-dependent variables, subset server-side ------------
    e0, e1 = epoch(t0), epoch(t1)
    parts = []
    tunits = None
    for url, kind in plan:
        ds = first if url == plan[0][0] else open_raw(url)
        tv = ds["time"]
        tunits = tunits or tv.attrs.get("units", "")
        tsec = time_to_epoch(np.asarray(tv.values, dtype="f8"), tunits)
        sel = np.where((tsec >= e0 - 1.0) & (tsec <= e1 + 1.0))[0]
        if sel.size == 0:
            continue
        tsl = slice(int(sel[0]), int(sel[-1]) + 1)
        sub = ds[[names["zeta"], names["u"], names["v"]]].isel(
            {"time": tsl, ydim: jsl, xdim: isl})
        print("reading %s  time[%d:%d]" % (os.path.basename(url), tsl.start, tsl.stop))
        sub = sub.load()
        parts.append(sub)
        if ds is not first:
            ds.close()
    if not parts:
        raise SystemExit("no time slices found between %s and %s" % (t0, t1))
    data = xr.concat(parts, dim="time")
    tsec = time_to_epoch(np.asarray(data["time"].values, dtype="f8"), tunits)
    if tsec[0] > e0 + 1800 or tsec[-1] < e1 - 1800:
        print("WARNING: file time axis %s .. %s does not cover the full request"
              % (dt.datetime.utcfromtimestamp(tsec[0]),
                 dt.datetime.utcfromtimestamp(tsec[-1])), file=sys.stderr)

    # --- static fields ----------------------------------------------------
    static = {}
    for v in STATIC_VARS:
        name = names.get(v, v)
        if name not in first.variables:
            print("WARNING: static variable %s not in source, skipped" % name,
                  file=sys.stderr)
            continue
        da = first[name]
        sl = {}
        if ydim in da.dims:
            sl[ydim] = jsl
        if xdim in da.dims:
            sl[xdim] = isl
        static[v] = da.isel(sl).load()
    gm = first[gm_name].load()

    # --- derived land mask (from the zeta fill value at the first slice) --
    zraw = data[names["zeta"]].values
    zfill = data[names["zeta"]].attrs.get("_FillValue")
    if zfill is not None:
        land = np.all(zraw == zraw.dtype.type(zfill), axis=0)
    else:
        land = np.all(~np.isfinite(zraw), axis=0)
    mask = (~land).astype("i1")

    # --- write ------------------------------------------------------------
    write_output(args, data, static, gm, gm_name, names, mask, xdim, ydim,
                 [u for u, _ in plan], box, jsl, isl, tunits)
    first.close()

    # --- summary ----------------------------------------------------------
    summary = summarize(args.out, box, crs, args.hint_zone)
    if args.plot:
        png = args.plot if isinstance(args.plot, str) else \
            os.path.splitext(args.out)[0] + "_quicklook.png"
        quicklook(args.out, png, summary)
        print("quicklook      : " + png)
    return summary


def time_to_epoch(vals, units):
    """Convert a CF time axis ('<unit> since <date>') to seconds since 1970."""
    m = re.match(r"\s*(\w+)\s+since\s+(.*)", units or "")
    if not m:
        return vals
    unit = m.group(1).lower()
    ref = m.group(2).strip()
    ref = re.sub(r"\s*(\+00:?00|Z|UTC)$", "", ref)
    for fmt in ("%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M",
                "%Y-%m-%d", "%Y-%m-%d %H:%M:%S.%f"):
        try:
            r = dt.datetime.strptime(ref, fmt)
            break
        except ValueError:
            r = None
    if r is None:
        raise RuntimeError("time units '%s' not understood" % units)
    f = {"seconds": 1.0, "second": 1.0, "s": 1.0, "minutes": 60.0,
         "hours": 3600.0, "hour": 3600.0, "days": 86400.0, "day": 86400.0}
    if unit not in f:
        raise RuntimeError("time unit '%s' not understood" % unit)
    return epoch(r) + vals * f[unit]


def write_output(args, data, static, gm, gm_name, names, mask, xdim, ydim,
                 urls, box, jsl, isl, tunits):
    import netCDF4
    out = netCDF4.Dataset(args.out, "w", format="NETCDF4")
    nt = data.sizes["time"]
    ndep = data[names["u"]].sizes.get(names["depth"], 0)
    out.createDimension("time", nt)
    out.createDimension("depth", ndep)
    out.createDimension("Y", mask.shape[0])
    out.createDimension("X", mask.shape[1])
    dimmap = {"time": "time", names["depth"]: "depth", ydim: "Y", xdim: "X"}

    def put(name, da, dims, zlib=False):
        attrs = {k: v for k, v in da.attrs.items() if k not in DROP_ATTRS}
        fill = attrs.pop("_FillValue", None)
        kw = dict(zlib=zlib, complevel=4) if zlib else {}
        if fill is not None:
            kw["fill_value"] = np.asarray(fill, dtype=da.dtype)
        var = out.createVariable(name, da.dtype, dims, **kw)
        var.set_auto_maskandscale(False)
        for k, v in attrs.items():
            if k == "coordinates":
                v = "lon lat"
            var.setncattr(k, v)
        var[...] = np.asarray(da.values)
        return var

    # time
    tda = data["time"]
    put("time", tda, ("time",))
    # depth and X, Y
    for v, std in (("depth", names["depth"]), ("X", xdim), ("Y", ydim)):
        if v in static:
            put(v, static[v], (v,))
    for v in ("lon", "lat", "h"):
        if v in static:
            put(v, static[v], ("Y", "X"))
    mv = out.createVariable("mask", "i1", ("Y", "X"))
    mv.long_name = "land-sea mask derived from the zeta fill value"
    mv.flag_values = np.array([0, 1], dtype="i1")
    mv.flag_meanings = "land water"
    mv.comment = ("added by fetch_norkyst800.py, not present in the source "
                  "files; 0 where zeta is _FillValue at every time step")
    mv.coordinates = "lon lat"
    mv.grid_mapping = gm_name
    mv[...] = mask
    put(names["zeta"], data[names["zeta"]], ("time", "Y", "X"), zlib=True)
    for v in (names["u"], names["v"]):
        put(v, data[v], tuple(dimmap[d] for d in data[v].dims), zlib=True)
    gmv = out.createVariable(gm_name, "i4")
    for k, v in gm.attrs.items():
        if k not in DROP_ATTRS:
            gmv.setncattr(k, v)
    gmv[...] = 0

    # global attributes
    now = dt.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ")
    out.title = "NorKyst-800m subset for CFDwavemaker [current data]"
    out.source_product = args.product
    out.source_urls = "\n".join(urls)
    out.source_time_units = tunits or ""
    out.request_start = args.start.strftime("%Y-%m-%dT%H:%M:%SZ")
    out.request_end = args.end.strftime("%Y-%m-%dT%H:%M:%SZ")
    out.request_box_kind = box["kind"]
    out.request_lon_min = box["lon0"]
    out.request_lon_max = box["lon1"]
    out.request_lat_min = box["lat0"]
    out.request_lat_max = box["lat1"]
    out.request_utm_zone = int(box["utm_zone"])
    out.request_utm_xmin = float(box["xmin"])
    out.request_utm_xmax = float(box["xmax"])
    out.request_utm_ymin = float(box["ymin"])
    out.request_utm_ymax = float(box["ymax"])
    out.request_margin_m = float(args.margin)
    out.source_index_window = "%s[%d:%d] %s[%d:%d]" % (
        ydim, jsl.start, jsl.stop, xdim, isl.start, isl.stop)
    out.date_created = now
    out.history = "%s fetch_norkyst800.py %s" % (now, " ".join(sys.argv[1:]))
    out.Conventions = "CF-1.8"
    out.institution_source = ("Norwegian Meteorological Institute (MET Norway), "
                              "NorKyst-800m, CC-BY-4.0")
    out.close()
    print("written        : %s" % args.out)


# ----------------------------------------------------------------------------
# summary and quicklook (read back the written file)
# ----------------------------------------------------------------------------
def load_file(path):
    import netCDF4
    ds = netCDF4.Dataset(path)
    ds.set_auto_maskandscale(True)
    d = {}
    for v in ("time", "depth", "X", "Y", "lon", "lat", "h", "mask"):
        if v in ds.variables:
            d[v] = np.ma.filled(ds[v][:].astype("f8"), np.nan)
    for v in ("zeta", "u_eastward", "v_northward"):
        d[v] = np.ma.filled(ds[v][:].astype("f8"), np.nan)
    d["time_units"] = ds["time"].units
    d["attrs"] = {k: ds.getncattr(k) for k in ds.ncattrs()}
    ds.close()
    return d


def summarize(path, box=None, crs=None, hint_zone=33):
    d = load_file(path)
    tsec = time_to_epoch(d["time"], d["time_units"])
    ta = dt.datetime.utcfromtimestamp(tsec[0])
    tb = dt.datetime.utcfromtimestamp(tsec[-1])
    ny, nx = d["mask"].shape
    wet = d["mask"] > 0.5
    # centre of the box in lon/lat: nearest wet cell
    a = d["attrs"]
    clon = 0.5 * (a["request_lon_min"] + a["request_lon_max"])
    clat = 0.5 * (a["request_lat_min"] + a["request_lat_max"])
    dist = (np.cos(np.radians(clat)) * (d["lon"] - clon)) ** 2 + (d["lat"] - clat) ** 2
    dist = np.where(wet, dist, np.inf)
    j, i = np.unravel_index(int(np.argmin(dist)), dist.shape)
    u0 = d["u_eastward"][:, 0, j, i]
    v0 = d["v_northward"][:, 0, j, i]
    z0 = d["zeta"][:, j, i]
    speed = np.hypot(u0, v0)
    # footprint mean surface current
    us = d["u_eastward"][:, 0]
    vs = d["v_northward"][:, 0]
    s = dict(path=path, t0=ta, t1=tb, nt=len(tsec), dt=float(np.median(np.diff(tsec))) if len(tsec) > 1 else 0.0,
             nx=nx, ny=ny, land_fraction=float(1.0 - wet.mean()),
             centre_ji=(int(j), int(i)), centre_lon=float(d["lon"][j, i]),
             centre_lat=float(d["lat"][j, i]), centre_h=float(d["h"][j, i]),
             centre_mean_u=float(np.nanmean(u0)), centre_mean_v=float(np.nanmean(v0)),
             centre_mean_speed=float(np.nanmean(speed)),
             centre_mean_zeta=float(np.nanmean(z0)),
             centre_zeta_range=float(np.nanmax(z0) - np.nanmin(z0)),
             footprint_mean_speed=float(np.nanmean(np.hypot(us, vs))),
             footprint_mean_u=float(np.nanmean(us)), footprint_mean_v=float(np.nanmean(vs)),
             depth=d["depth"])
    print("---- summary ----")
    print("file           : %s" % path)
    print("time coverage  : %s .. %s UTC, %d slices, step %.0f s"
          % (ta, tb, s["nt"], s["dt"]))
    print("box            : %d x %d cells (X x Y), %d depth levels (%g .. %g m)"
          % (nx, ny, len(d["depth"]), d["depth"][0], d["depth"][-1]))
    print("land cells     : %.1f %% of the box" % (100.0 * s["land_fraction"]))
    print("centre cell    : j=%d i=%d lon %.4f lat %.4f depth h=%.1f m"
          % (j, i, s["centre_lon"], s["centre_lat"], s["centre_h"]))
    print("centre surface current (time mean): u=%.3f v=%.3f |u|=%.3f m/s"
          % (s["centre_mean_u"], s["centre_mean_v"], s["centre_mean_speed"]))
    print("centre zeta    : mean %.3f m, range %.3f m (min %.3f max %.3f)"
          % (s["centre_mean_zeta"], s["centre_zeta_range"], np.nanmin(z0), np.nanmax(z0)))
    print("footprint mean surface current: u=%.3f v=%.3f |u|=%.3f m/s"
          % (s["footprint_mean_u"], s["footprint_mean_v"], s["footprint_mean_speed"]))
    # keyword suggestion for the solver
    from pyproj import Transformer
    print("---- [current data] hints ----")
    print("time_t0 must lie in %s .. %s (yyyymmddHHMMSS, UTC) and the run must end"
          " before the last slice" % (ta.strftime("%Y%m%d%H%M%S"), tb.strftime("%Y%m%d%H%M%S")))
    zones = []
    for z in (int(a.get("request_utm_zone", 33)), int(hint_zone)):
        if z not in zones:
            zones.append(z)
    for z in zones:
        tr = Transformer.from_crs("EPSG:4326", utm_epsg(z), always_xy=True)
        ex, ny_ = tr.transform(np.array([a["request_lon_min"], a["request_lon_max"], clon]),
                               np.array([a["request_lat_min"], a["request_lat_max"], clat]))
        conv = (clon - (6.0 * z - 183.0)) * math.sin(math.radians(clat))
        print("utm_zone %d: box corner (SW) easting %.0f northing %.0f, centre %.0f %.0f,"
              " grid convergence %.2f deg" % (z, ex[0], ny_[0], ex[2], ny_[2], conv))
    print("x_shift/y_shift = UTM easting/northing of the solver domain origin in the chosen"
          " zone (see README.md)")
    return s


def quicklook(path, png, s):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    d = load_file(path)
    tsec = time_to_epoch(d["time"], d["time_units"])
    hours = (tsec - tsec[0]) / 3600.0
    um = np.nanmean(d["u_eastward"][:, 0], axis=0)
    vm = np.nanmean(d["v_northward"][:, 0], axis=0)
    lon, lat = d["lon"], d["lat"]
    j, i = s["centre_ji"]
    zc = d["zeta"][:, j, i]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6),
                                   gridspec_kw=dict(width_ratios=[1.15, 1]))
    fig.patch.set_facecolor("white")
    # land shading and coastline implied by the mask
    cmap = ListedColormap([C_LAND, "white"])
    ax1.pcolormesh(lon, lat, d["mask"], cmap=cmap, vmin=0, vmax=1,
                   shading="nearest", edgecolors="none")
    ax1.contour(lon, lat, d["mask"], levels=[0.5], colors="#7a7870", linewidths=0.8)
    sp = np.hypot(um, vm)
    scale = max(np.nanmax(sp), 0.05) * 12.0
    q = ax1.quiver(lon, lat, um, vm, color=C_SERIES, angles="uv", scale=scale,
                   scale_units="width", width=0.004, pivot="mid")
    ax1.quiverkey(q, 0.86, 0.06, 0.2, "0.2 m/s", labelpos="E", coordinates="axes",
                  color=C_SERIES, labelcolor=C_TEXT, fontproperties=dict(size=8))
    ax1.plot(s["centre_lon"], s["centre_lat"], "o", mfc="none", mec=C_TEXT, ms=8, mew=1.2)
    ax1.set_aspect(1.0 / np.cos(np.radians(np.nanmean(lat))))
    ax1.set_xlabel("longitude (deg E)")
    ax1.set_ylabel("latitude (deg N)")
    ax1.set_title("time-mean surface current %s .. %s UTC"
                  % (s["t0"].strftime("%Y-%m-%d %H:%M"), s["t1"].strftime("%H:%M")),
                  fontsize=10, loc="left")
    ax1.grid(True, color=C_GRID, linewidth=0.6)
    ax1.set_axisbelow(True)

    ax2.plot(hours, zc, "-", color=C_SERIES, lw=2, marker="o", ms=4)
    ax2.set_xlabel("hours since %s UTC" % s["t0"].strftime("%Y-%m-%d %H:%M"))
    ax2.set_ylabel("zeta (m)")
    ax2.set_title("sea level at the centre cell (lon %.3f, lat %.3f)"
                  % (s["centre_lon"], s["centre_lat"]), fontsize=10, loc="left")
    ax2.grid(True, color=C_GRID, linewidth=0.6)
    ax2.set_axisbelow(True)
    for ax in (ax1, ax2):
        for sp_ in ("top", "right"):
            ax.spines[sp_].set_visible(False)
        ax.tick_params(colors=C_TEXT, labelsize=8)
    fig.suptitle(os.path.basename(path), fontsize=9, color="#52514e", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(png, dpi=130)
    plt.close(fig)


# ----------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--bbox", nargs=4, type=float, metavar=("LON0", "LON1", "LAT0", "LAT1"),
                   help="box in geographic degrees (WGS84)")
    g.add_argument("--utm", nargs=5, type=float, metavar=("ZONE", "XMIN", "XMAX", "YMIN", "YMAX"),
                   help="box in UTM metres (northern hemisphere), easting then northing")
    ap.add_argument("--margin", type=float, default=2000.0,
                    help="extra margin around the box, metres (default 2000)")
    ap.add_argument("--start", type=parse_time, required=True, help="UTC, YYYY-MM-DDTHH:MM")
    ap.add_argument("--end", type=parse_time, required=True, help="UTC, YYYY-MM-DDTHH:MM (inclusive)")
    ap.add_argument("--out", required=True, help="output netCDF4 file")
    ap.add_argument("--product", choices=sorted(PRODUCTS), default="zdepths")
    ap.add_argument("--aggregate-url", default=None,
                    help="override: read everything from this OPeNDAP aggregate")
    ap.add_argument("--plot", nargs="?", const=True, default=False, metavar="PNG",
                    help="write a quicklook PNG (default <out>_quicklook.png)")
    ap.add_argument("--dry-run", action="store_true", help="list sources and the index window only")
    ap.add_argument("--summary-only", action="store_true",
                    help="do not download, only print the summary of an existing --out file")
    ap.add_argument("--hint-zone", type=int, default=33,
                    help="UTM zone used in the [current data] keyword hints (default 33)")
    ap.add_argument("--var-u", default=None)
    ap.add_argument("--var-v", default=None)
    ap.add_argument("--var-zeta", default=None)
    ap.add_argument("--var-h", default=None)
    ap.add_argument("--var-depth", default=None)
    args = ap.parse_args(argv)
    if args.summary_only:
        s = summarize(args.out, hint_zone=args.hint_zone)
        if args.plot:
            png = args.plot if isinstance(args.plot, str) else \
                os.path.splitext(args.out)[0] + "_quicklook.png"
            quicklook(args.out, png, s)
            print("quicklook      : " + png)
        return 0
    fetch(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
