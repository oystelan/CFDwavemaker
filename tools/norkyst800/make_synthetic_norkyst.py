#!/usr/bin/env python3
"""
make_synthetic_norkyst.py  --  write a netCDF4 file with the SAME layout as a
NorKyst-800m ZDEPTHS subset produced by fetch_norkyst800.py, but filled with
analytic fields. Used for offline tests of the CFDwavemaker [current data]
reader, where the expected answer at any (x, y, z, t) is known exactly.

Layout (identical to the real v2 archive subset, see LAYOUT.md):
  dims   time, depth, Y, X
  time   double, "seconds since 1970-01-01 00:00:00", gregorian
  depth  double, positive down (NorKyst v2 levels by default)
  X, Y   double, polar stereographic metres (projection_stere, 800 m lattice)
  lon, lat  double (Y, X)
  h      double (Y, X), 5 m on land like the source
  mask   byte (Y, X), 1 water 0 land (added by the fetch tool as well)
  zeta   short (time, Y, X), scale_factor 0.001, _FillValue -32767
  u_eastward, v_northward  float (time, depth, Y, X), _FillValue 1e37
  projection_stere  int scalar with the CF polar_stereographic attributes

Analytic fields, defined in the UTM frame (easting E, northing N, zone
--utm-zone) so that the reader's own lon/lat -> UTM conversion is tested:

  U(E, N, z, t) = (u0 + ut sin(2 pi (t - t0)/T + phi)) * S(z)
  V(E, N, z, t) = (v0 + vt sin(2 pi (t - t0)/T + phi)) * S(z)
  zeta(t)       = z0 + za sin(2 pi (t - t0)/T + phi)
  S(z)          = 1 - shear * min(z, h)/h          (vertical shear, 0 = none)

where (u0, v0) comes from --speed/--direction (direction is the direction the
current flows TOWARDS, degrees clockwise from north, oceanographic convention)
or from --u0/--v0, and the tidal current amplitude (ut, vt) is --tide-current
along the same direction. Optional linear gradient --grad-u / --grad-v in
1/s applied as u0 + grad_u * (E - Ec) etc., to test bilinear interpolation.

A land strip can be placed along one side of the box in the UTM frame:
  --land east 2000   -> cells with E > Emax - 2000 are land.
Cells deeper than the water depth (depth level > h) carry the fill value
exactly like the source files do.

Example
  python3 make_synthetic_norkyst.py --utm-zone 33 --utm 215000 227000 6545000 6557000 \
      --start 2025-09-15T06:00 --end 2025-09-15T12:00 --dt 3600 \
      --speed 0.5 --direction 30 --tide-current 0.2 --tide-amp 0.4 --tide-period 44714 \
      --h 60 --land east 2000 --out synthetic_svenner.nc
"""

import argparse
import datetime as dt
import math
import sys

import numpy as np

NORKYST_V2_DEPTHS = [0., 3., 10., 15., 25., 50., 75., 100., 150., 200., 250.,
                     300., 500., 1000., 2000., 3000.]

# grid mapping of the NorKyst-800m v2 ZDEPTHS files (copied from the server)
PROJECTION_STERE = {
    "grid_mapping_name": "polar_stereographic",
    "straight_vertical_longitude_from_pole": 70.0,
    "latitude_of_projection_origin": 90.0,
    "standard_parallel": 60.0,
    "false_easting": 3192800.0,
    "false_northing": 1784000.0,
    "semi_major_axis": 6378137.0,
    "semi_minor_axis": 6356752.3142,
    "proj4": ("+proj=stere +lat_0=90 +lat_ts=60 +lon_0=70 +x_0=3192800 "
              "+y_0=1784000 +a=6378137 +b=6356752.3142 +units=m +no_defs +type=crs"),
}

ZETA_FILL = np.int16(-32767)
VEL_FILL = np.float32(1.0e37)


def parse_time(s):
    for fmt in ("%Y-%m-%dT%H:%M", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d", "%Y%m%d%H%M%S"):
        try:
            return dt.datetime.strptime(s, fmt)
        except ValueError:
            pass
    raise argparse.ArgumentTypeError("time '%s' not understood" % s)


def epoch(t):
    return (t - dt.datetime(1970, 1, 1)).total_seconds()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--utm-zone", type=int, default=33)
    ap.add_argument("--utm", nargs=4, type=float, required=True,
                    metavar=("XMIN", "XMAX", "YMIN", "YMAX"),
                    help="area in UTM metres (easting, northing) that must be covered")
    ap.add_argument("--dx", type=float, default=800.0, help="grid spacing, m (default 800)")
    ap.add_argument("--start", type=parse_time, required=True, help="UTC, YYYY-MM-DDTHH:MM")
    ap.add_argument("--end", type=parse_time, required=True, help="UTC, inclusive")
    ap.add_argument("--dt", type=float, default=3600.0, help="time step, s (default 3600)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--speed", type=float, default=None, help="mean current speed, m/s")
    ap.add_argument("--direction", type=float, default=0.0,
                    help="direction the current flows towards, deg clockwise from north")
    ap.add_argument("--u0", type=float, default=None, help="mean eastward current, m/s")
    ap.add_argument("--v0", type=float, default=None, help="mean northward current, m/s")
    ap.add_argument("--grad-u", type=float, default=0.0, help="du0/dE, 1/s (linear in easting)")
    ap.add_argument("--grad-v", type=float, default=0.0, help="dv0/dN, 1/s (linear in northing)")
    ap.add_argument("--shear", type=float, default=0.0,
                    help="S(z) = 1 - shear*min(z,h)/h, 0 = uniform profile (default)")
    ap.add_argument("--tide-amp", type=float, default=0.0, help="zeta amplitude, m")
    ap.add_argument("--tide-current", type=float, default=0.0,
                    help="tidal current amplitude along the mean direction, m/s")
    ap.add_argument("--tide-period", type=float, default=44714.0, help="s (default M2)")
    ap.add_argument("--tide-phase", type=float, default=0.0, help="phase at --start, degrees")
    ap.add_argument("--tide-slope", action="store_true",
                    help="add the surface slope that makes (u, zeta) a dynamically consistent "
                         "pair for a uniformly accelerating basin, zeta += -(dU/dt (E-Ec) + dV/dt (N-Nc))/g. "
                         "Positions are UTM, the components true east/north, so place the box near the "
                         "zone's central meridian (easting ~500000) where the two frames coincide")
    ap.add_argument("--level", type=float, default=0.0, help="mean zeta, m")
    ap.add_argument("--h", type=float, default=100.0, help="water depth, m (uniform)")
    ap.add_argument("--depths", type=float, nargs="+", default=NORKYST_V2_DEPTHS,
                    help="depth levels, m (default NorKyst v2 16 levels)")
    ap.add_argument("--land", nargs=2, default=None, metavar=("SIDE", "WIDTH"),
                    help="land strip on side east|west|north|south of WIDTH m (UTM frame)")
    args = ap.parse_args(argv)

    from pyproj import CRS, Transformer
    crs_st = CRS.from_proj4(PROJECTION_STERE["proj4"])
    crs_utm = CRS.from_epsg(32600 + args.utm_zone)
    utm2st = Transformer.from_crs(crs_utm, crs_st, always_xy=True)
    st2utm = Transformer.from_crs(crs_st, crs_utm, always_xy=True)
    st2ll = Transformer.from_crs(crs_st, "EPSG:4326", always_xy=True)

    # lattice in the projection plane covering the UTM box plus one cell
    xmin, xmax, ymin, ymax = args.utm
    s = np.linspace(0, 1, 41)
    ex = np.r_[xmin + (xmax - xmin) * s, np.full(41, xmax), xmax - (xmax - xmin) * s, np.full(41, xmin)]
    ny_ = np.r_[np.full(41, ymin), ymin + (ymax - ymin) * s, np.full(41, ymax), ymax - (ymax - ymin) * s]
    px, py = utm2st.transform(ex, ny_)
    dx = args.dx
    i0 = math.floor(px.min() / dx) - 1
    i1 = math.ceil(px.max() / dx) + 1
    j0 = math.floor(py.min() / dx) - 1
    j1 = math.ceil(py.max() / dx) + 1
    X = np.arange(i0, i1 + 1) * dx
    Y = np.arange(j0, j1 + 1) * dx
    XX, YY = np.meshgrid(X, Y)
    lon, lat = st2ll.transform(XX, YY)
    E, N = st2utm.transform(XX, YY)
    ny, nx = XX.shape

    # time axis
    t0, t1 = epoch(args.start), epoch(args.end)
    time = np.arange(t0, t1 + 0.5 * args.dt, args.dt)
    nt = len(time)

    # land mask and depth
    wet = np.ones((ny, nx), dtype=bool)
    if args.land:
        side, width = args.land[0].lower(), float(args.land[1])
        if side == "east":
            wet &= E <= xmax - width
        elif side == "west":
            wet &= E >= xmin + width
        elif side == "north":
            wet &= N <= ymax - width
        elif side == "south":
            wet &= N >= ymin + width
        else:
            raise SystemExit("--land side must be east|west|north|south")
    h = np.where(wet, args.h, 5.0)
    depth = np.asarray(args.depths, dtype="f8")

    # mean current
    if args.speed is not None:
        th = math.radians(args.direction)
        u0, v0 = args.speed * math.sin(th), args.speed * math.cos(th)
        ut, vt = args.tide_current * math.sin(th), args.tide_current * math.cos(th)
    else:
        u0 = args.u0 or 0.0
        v0 = args.v0 or 0.0
        sp = math.hypot(u0, v0)
        ut, vt = (args.tide_current * u0 / sp, args.tide_current * v0 / sp) if sp > 0 else (0.0, 0.0)
    Ec, Nc = 0.5 * (xmin + xmax), 0.5 * (ymin + ymax)
    U0 = u0 + args.grad_u * (E - Ec)
    V0 = v0 + args.grad_v * (N - Nc)

    omega = 2.0 * math.pi / args.tide_period
    phi = math.radians(args.tide_phase)
    tide = np.sin(omega * (time - t0) + phi)                       # (nt,)
    S = 1.0 - args.shear * np.minimum(depth, args.h) / args.h      # (ndep,)

    u = np.empty((nt, len(depth), ny, nx), dtype="f4")
    v = np.empty_like(u)
    for k in range(nt):
        for m in range(len(depth)):
            u[k, m] = (U0 + ut * tide[k]) * S[m]
            v[k, m] = (V0 + vt * tide[k]) * S[m]
    below = depth[None, :, None, None] > h[None, None, :, :]
    dry = ~wet[None, None, :, :]
    u[np.broadcast_to(below | dry, u.shape)] = VEL_FILL
    v[np.broadcast_to(below | dry, v.shape)] = VEL_FILL
    zeta_phys = args.level + args.tide_amp * tide[:, None, None] + 0.0 * h[None]
    if args.tide_slope:
        # d/dt of the tidal current, times the position relative to the box centre
        dtide = omega * np.cos(omega * (time - t0) + phi)                  # (nt,)
        zeta_phys = zeta_phys - dtide[:, None, None] * (ut * (E - Ec) + vt * (N - Nc))[None] / 9.81
    zeta = np.round(zeta_phys / 0.001).astype("i2")
    zeta[np.broadcast_to(~wet[None], zeta.shape)] = ZETA_FILL

    # ---- write ---------------------------------------------------------
    import netCDF4
    out = netCDF4.Dataset(args.out, "w", format="NETCDF4")
    out.createDimension("time", nt)
    out.createDimension("depth", len(depth))
    out.createDimension("Y", ny)
    out.createDimension("X", nx)

    tv = out.createVariable("time", "f8", ("time",))
    tv.setncatts(dict(long_name="time since initialization",
                      units="seconds since 1970-01-01 00:00:00", calendar="gregorian",
                      field="time, scalar, series", axis="T", standard_name="time"))
    tv[:] = time
    dv = out.createVariable("depth", "f8", ("depth",))
    dv.setncatts(dict(units="m", positive="down", axis="Z", standard_name="depth"))
    dv[:] = depth
    xv = out.createVariable("X", "f8", ("X",))
    xv.setncatts(dict(units="m", axis="X", standard_name="projection_x_coordinate"))
    xv[:] = X
    yv = out.createVariable("Y", "f8", ("Y",))
    yv.setncatts(dict(units="m", axis="Y", standard_name="projection_y_coordinate"))
    yv[:] = Y
    lv = out.createVariable("lon", "f8", ("Y", "X"))
    lv.setncatts(dict(units="degree_east", long_name="longitude", standard_name="longitude"))
    lv[:] = lon
    av = out.createVariable("lat", "f8", ("Y", "X"))
    av.setncatts(dict(units="degree_north", long_name="latitude", standard_name="latitude"))
    av[:] = lat
    hv = out.createVariable("h", "f8", ("Y", "X"))
    hv.setncatts(dict(units="meter", grid="grid", location="face", field="bath, scalar",
                      coordinates="lon lat", grid_mapping="projection_stere",
                      long_name="sea_floor_depth_below_sea_level",
                      standard_name="sea_floor_depth_below_sea_level"))
    hv[:] = h
    mv = out.createVariable("mask", "i1", ("Y", "X"))
    mv.setncatts(dict(long_name="land-sea mask derived from the zeta fill value",
                      flag_values=np.array([0, 1], dtype="i1"), flag_meanings="land water",
                      comment="synthetic; 0 where zeta is _FillValue at every time step",
                      coordinates="lon lat", grid_mapping="projection_stere"))
    mv[:] = wet.astype("i1")
    zv = out.createVariable("zeta", "i2", ("time", "Y", "X"), fill_value=ZETA_FILL, zlib=True)
    zv.set_auto_maskandscale(False)
    zv.setncatts(dict(units="meter", time="ocean_time", grid="grid", location="face",
                      field="free-surface, scalar, series", coordinates="lon lat",
                      grid_mapping="projection_stere", add_offset=np.float32(0.0),
                      scale_factor=np.float32(0.001),
                      long_name="Sea surface height above geoid",
                      standard_name="sea_surface_elevation"))
    zv[:] = zeta
    for name, arr, ln, sn in (("u_eastward", u, "eastward momentum component at RHO-points",
                               "eastward_sea_water_velocity"),
                              ("v_northward", v, "northward momentum component at RHO-points",
                               "northward_sea_water_velocity")):
        vv = out.createVariable(name, "f4", ("time", "depth", "Y", "X"), fill_value=VEL_FILL, zlib=True)
        vv.set_auto_maskandscale(False)
        vv.setncatts(dict(long_name=ln, units="meter second-1", time="ocean_time",
                          standard_name=sn, grid="grid", location="face",
                          field="%s, scalar, series" % name, grid_mapping="projection_stere",
                          coordinates="lon lat"))
        vv[:] = arr
    gv = out.createVariable("projection_stere", "i4")
    gv.setncatts(PROJECTION_STERE)
    gv[...] = 0

    now = dt.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ")
    out.title = "Synthetic NorKyst-800m-layout file for CFDwavemaker [current data] tests"
    out.source_product = "synthetic"
    out.source_urls = "none (analytic fields, make_synthetic_norkyst.py)"
    out.source_time_units = "seconds since 1970-01-01 00:00:00"
    out.request_start = args.start.strftime("%Y-%m-%dT%H:%M:%SZ")
    out.request_end = args.end.strftime("%Y-%m-%dT%H:%M:%SZ")
    out.request_box_kind = "utm"
    out.request_utm_zone = args.utm_zone
    out.request_utm_xmin, out.request_utm_xmax = xmin, xmax
    out.request_utm_ymin, out.request_utm_ymax = ymin, ymax
    out.request_lon_min, out.request_lon_max = float(lon.min()), float(lon.max())
    out.request_lat_min, out.request_lat_max = float(lat.min()), float(lat.max())
    out.request_margin_m = dx
    out.synthetic_u0 = u0
    out.synthetic_v0 = v0
    out.synthetic_grad_u = args.grad_u
    out.synthetic_grad_v = args.grad_v
    out.synthetic_centre_easting = Ec
    out.synthetic_centre_northing = Nc
    out.synthetic_tide_current_u = ut
    out.synthetic_tide_current_v = vt
    out.synthetic_tide_amp = args.tide_amp
    out.synthetic_tide_period = args.tide_period
    out.synthetic_tide_phase_deg = args.tide_phase
    out.synthetic_level = args.level
    out.synthetic_shear = args.shear
    out.synthetic_h = args.h
    out.synthetic_formula = ("U=(u0+grad_u*(E-Ec)+ut*sin(w(t-t0)+phi))*(1-shear*min(z,h)/h); "
                             "V likewise; zeta=level+tide_amp*sin(w(t-t0)+phi); t0=request_start")
    out.date_created = now
    out.history = "%s make_synthetic_norkyst.py %s" % (now, " ".join(sys.argv[1:]))
    out.Conventions = "CF-1.8"
    out.close()

    print("written %s: %d x %d cells, %d levels, %d times, %.1f%% land, u0=%.3f v0=%.3f"
          % (args.out, nx, ny, len(depth), nt, 100.0 * (1 - wet.mean()), u0, v0))
    print("lon %.4f..%.4f lat %.4f..%.4f, X %.0f..%.0f Y %.0f..%.0f"
          % (lon.min(), lon.max(), lat.min(), lat.max(), X[0], X[-1], Y[0], Y[-1]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
