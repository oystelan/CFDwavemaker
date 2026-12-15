#!/usr/bin/env python3
"""Write a small NorKyst800-ZDEPTHS-like netCDF file from analytic fields,
for testing the [current data] reader (src/current.cpp) offline.

Layout (what the reader expects from a met.no ZDEPTHS subset):
    dims        time, depth, Y, X
    time        seconds since 1970-01-01 00:00:00
    depth       positive down, [0, 3, 10, 15, 25, 50, 75, 100] m
    X, Y        projection coordinates [m] of a grid rotated ALPHA degrees
                relative to UTM zone 33 east
    lon, lat    WGS84 degrees on (Y, X), the arrays the reader projects
    h           bottom depth (Y, X), fill on land
    zeta        (time, Y, X), float32 with _FillValue
    u_eastward  (time, depth, Y, X), int16 packed (scale_factor) with _FillValue
    v_northward idem
    projection_stere  grid_mapping variable with a proj4 attribute; the data
                variables carry grid_mapping and coordinates attributes.

Fields: a uniform oblique current U0 at 30 degrees from east with a linear
vertical shear and a 20 % tidal modulation of period 1 h, a sinusoidal tide
of period 1 h in zeta plus a weak linear spatial gradient, a land strip on
the west side (i < NLAND) and a shoal (h = 20 m) on the three northern rows
where the deeper levels are fill.

    python3 make_synthetic.py --out synthetic.nc [--srho]

--srho names the vertical dimension s_rho (the reader must refuse it).
The analytic functions are importable by run_test.py.
"""
import argparse
import datetime as dt
import math

import numpy as np

# ---- geometry ------------------------------------------------------------
NX, NY = 24, 20
DX = 800.0                     # node spacing [m]
ALPHA_DEG = 12.0               # grid rotation relative to UTM east
E0, N0 = 300000.0, 6700000.0   # UTM zone 33 easting/northing of the grid centre
ZONE = 33
NLAND = 3                      # columns i < NLAND are land
NSHOAL = 3                     # rows j >= NY - NSHOAL have h = H_SHOAL
H_DEEP, H_SHOAL = 120.0, 20.0
DEPTHS = np.array([0., 3., 10., 15., 25., 50., 75., 100.])

# ---- time ----------------------------------------------------------------
T0 = dt.datetime(2015, 8, 10, 12, 0, 0)   # first slice (UTC)
T0_STR = "20150810120000"
NT, DT = 7, 600.0                          # 7 slices, 10 min apart (1 h window)
EPOCH0 = (T0 - dt.datetime(1970, 1, 1)).total_seconds()

# ---- fields --------------------------------------------------------------
U0 = 0.5                       # surface speed [m/s]
DIR_DEG = 30.0                 # direction from east, CCW
TIDE_T = 3600.0                # period of the tidal modulation [s]
TIDE_A = 0.3                   # zeta amplitude [m]
ZETA_GRAD = 0.02 / (NX * DX)   # weak linear gradient of zeta along grid X [m/m]


def shear(d):
    """vertical profile factor at depth d (positive down), linear in d"""
    return 1.0 - 0.5 * d / 100.0


def tide_factor(t):
    """time modulation of the current speed, t in s from the first slice"""
    return 1.0 + 0.2 * math.sin(2.0 * math.pi * t / TIDE_T)


def analytic_uv(d, t):
    """(u_east, v_north) at depth d and time t"""
    f = U0 * shear(d) * tide_factor(t)
    a = math.radians(DIR_DEG)
    return f * math.cos(a), f * math.sin(a)


def grid_xy_from_en(E, N):
    """UTM easting/northing -> grid X, Y (metres along the rotated axes)"""
    a = math.radians(ALPHA_DEG)
    dx, dy = E - E0, N - N0
    return dx * math.cos(a) + dy * math.sin(a), -dx * math.sin(a) + dy * math.cos(a)


def en_from_grid_xy(X, Y):
    a = math.radians(ALPHA_DEG)
    return E0 + X * math.cos(a) - Y * math.sin(a), N0 + X * math.sin(a) + Y * math.cos(a)


def analytic_zeta(E, N, t):
    X, _ = grid_xy_from_en(E, N)
    return TIDE_A * math.sin(2.0 * math.pi * t / TIDE_T) + ZETA_GRAD * X


def grid_index_xy(i, j):
    """grid X, Y of node (i, j)"""
    return (i - NX / 2) * DX, (j - NY / 2) * DX


def is_land_ij(i, j):
    return i < NLAND


def is_shoal_ij(i, j):
    return j >= NY - NSHOAL


# ---- UTM inverse (WGS84), so the file does not depend on pyproj ----------
def utm_inverse(E, N, zone, north=True):
    a = 6378137.0
    f = 1.0 / 298.257223563
    k0 = 0.9996
    e2 = f * (2 - f)
    ep2 = e2 / (1 - e2)
    e1 = (1 - math.sqrt(1 - e2)) / (1 + math.sqrt(1 - e2))
    x = E - 500000.0
    y = N if north else N - 10000000.0
    lon0 = math.radians((zone - 1) * 6 - 180 + 3)
    M = y / k0
    mu = M / (a * (1 - e2 / 4 - 3 * e2 ** 2 / 64 - 5 * e2 ** 3 / 256))
    phi1 = (mu + (3 * e1 / 2 - 27 * e1 ** 3 / 32) * math.sin(2 * mu)
            + (21 * e1 ** 2 / 16 - 55 * e1 ** 4 / 32) * math.sin(4 * mu)
            + (151 * e1 ** 3 / 96) * math.sin(6 * mu)
            + (1097 * e1 ** 4 / 512) * math.sin(8 * mu))
    s1, c1 = math.sin(phi1), math.cos(phi1)
    N1 = a / math.sqrt(1 - e2 * s1 ** 2)
    T1 = math.tan(phi1) ** 2
    C1 = ep2 * c1 ** 2
    R1 = a * (1 - e2) / (1 - e2 * s1 ** 2) ** 1.5
    D = x / (N1 * k0)
    lat = phi1 - (N1 * math.tan(phi1) / R1) * (
        D ** 2 / 2 - (5 + 3 * T1 + 10 * C1 - 4 * C1 ** 2 - 9 * ep2) * D ** 4 / 24
        + (61 + 90 * T1 + 298 * C1 + 45 * T1 ** 2 - 252 * ep2 - 3 * C1 ** 2) * D ** 6 / 720)
    lon = lon0 + (D - (1 + 2 * T1 + C1) * D ** 3 / 6
                  + (5 - 2 * C1 + 28 * T1 - 3 * C1 ** 2 + 8 * ep2 + 24 * T1 ** 2)
                  * D ** 5 / 120) / c1
    return math.degrees(lat), math.degrees(lon)


def write(path, srho=False):
    from netCDF4 import Dataset

    zdim = "s_rho" if srho else "depth"
    ds = Dataset(path, "w", format="NETCDF4")
    ds.createDimension("time", None)
    ds.createDimension(zdim, len(DEPTHS))
    ds.createDimension("Y", NY)
    ds.createDimension("X", NX)
    ds.title = "synthetic NorKyst800-ZDEPTHS-like test file (CFDwavemaker t011)"

    v = ds.createVariable("time", "f8", ("time",))
    v.units = "seconds since 1970-01-01 00:00:00"
    v.calendar = "gregorian"
    v[:] = EPOCH0 + DT * np.arange(NT)

    v = ds.createVariable(zdim, "f8", (zdim,))
    if srho:
        v.long_name = "S-coordinate at RHO-points"
        v[:] = -np.linspace(0.95, 0.05, len(DEPTHS))
    else:
        v.units = "m"
        v.positive = "down"
        v[:] = DEPTHS

    X = np.array([grid_index_xy(i, 0)[0] for i in range(NX)])
    Y = np.array([grid_index_xy(0, j)[1] for j in range(NY)])
    v = ds.createVariable("X", "f8", ("X",))
    v.units = "m"
    v.standard_name = "projection_x_coordinate"
    v[:] = X
    v = ds.createVariable("Y", "f8", ("Y",))
    v.units = "m"
    v.standard_name = "projection_y_coordinate"
    v[:] = Y

    lon = np.zeros((NY, NX))
    lat = np.zeros((NY, NX))
    for j in range(NY):
        for i in range(NX):
            E, N = en_from_grid_xy(X[i], Y[j])
            lat[j, i], lon[j, i] = utm_inverse(E, N, ZONE)
    v = ds.createVariable("lon", "f8", ("Y", "X"))
    v.units = "degrees_east"
    v.standard_name = "longitude"
    v[:] = lon
    v = ds.createVariable("lat", "f8", ("Y", "X"))
    v.units = "degrees_north"
    v.standard_name = "latitude"
    v[:] = lat

    gm = ds.createVariable("projection_stere", "i4")
    gm.grid_mapping_name = "polar_stereographic"
    gm.straight_vertical_longitude_from_pole = 70.0
    gm.latitude_of_projection_origin = 90.0
    gm.standard_parallel = 60.0
    gm.earth_radius = 6371000.0
    gm.proj4 = "+proj=stere +lat_0=90 +lon_0=70 +lat_ts=60 +R=6371000 +units=m +no_defs"

    land = np.zeros((NY, NX), bool)
    shoal = np.zeros((NY, NX), bool)
    for j in range(NY):
        for i in range(NX):
            land[j, i] = is_land_ij(i, j)
            shoal[j, i] = is_shoal_ij(i, j)
    h = np.where(shoal, H_SHOAL, H_DEEP)
    hv = ds.createVariable("h", "f8", ("Y", "X"), fill_value=1.0e37)
    hv.units = "m"
    hv.grid_mapping = "projection_stere"
    hv.coordinates = "lon lat"
    hv[:] = np.where(land, 1.0e37, h)
    mv = ds.createVariable("mask_rho", "f8", ("Y", "X"))
    mv.long_name = "mask on RHO-points"
    mv[:] = np.where(land, 0.0, 1.0)

    zv = ds.createVariable("zeta", "f4", ("time", "Y", "X"), fill_value=np.float32(1.0e37))
    zv.units = "m"
    zv.grid_mapping = "projection_stere"
    zv.coordinates = "lon lat"
    SCALE = 1.0e-4
    uv_ = ds.createVariable("u_eastward", "i2", ("time", zdim, "Y", "X"),
                            fill_value=np.int16(-32767))
    uv_.units = "meter second-1"
    uv_.scale_factor = SCALE
    uv_.add_offset = 0.0
    uv_.grid_mapping = "projection_stere"
    uv_.coordinates = "lon lat"
    vv_ = ds.createVariable("v_northward", "i2", ("time", zdim, "Y", "X"),
                            fill_value=np.int16(-32767))
    vv_.units = "meter second-1"
    vv_.scale_factor = SCALE
    vv_.add_offset = 0.0
    vv_.grid_mapping = "projection_stere"
    vv_.coordinates = "lon lat"
    # netCDF4-python applies scale_factor on write; disable to pack ourselves
    uv_.set_auto_maskandscale(False)
    vv_.set_auto_maskandscale(False)
    zv.set_auto_maskandscale(False)

    for n in range(NT):
        t = n * DT
        zeta = np.zeros((NY, NX), np.float32)
        for j in range(NY):
            for i in range(NX):
                E, N = en_from_grid_xy(X[i], Y[j])
                zeta[j, i] = analytic_zeta(E, N, t)
        zeta[land] = 1.0e37
        zv[n, :, :] = zeta
        ub = np.zeros((len(DEPTHS), NY, NX), np.int16)
        vb = np.zeros((len(DEPTHS), NY, NX), np.int16)
        for k, d in enumerate(DEPTHS):
            ue, vn = analytic_uv(d, t)
            ub[k, :, :] = np.int16(round(ue / SCALE))
            vb[k, :, :] = np.int16(round(vn / SCALE))
            below = (d > h) | land
            ub[k][below] = -32767
            vb[k][below] = -32767
        uv_[n, :, :, :] = ub
        vv_[n, :, :, :] = vb
    ds.close()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default="synthetic.nc")
    ap.add_argument("--srho", action="store_true",
                    help="name the vertical dimension s_rho (reader must refuse)")
    a = ap.parse_args()
    write(a.out, a.srho)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
