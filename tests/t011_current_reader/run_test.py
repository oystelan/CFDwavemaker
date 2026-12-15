#!/usr/bin/env python3
"""[current data] reader tests (src/current.cpp, v3.8.0).

A synthetic NorKyst800-ZDEPTHS-like file (make_synthetic.py) with known
analytic fields is read through the public API via the C++ probe, and the
answers are compared with the analytic values. The expected values are
computed independently here (pyproj for UTM and the meridian convergence,
slice-linear time interpolation of the analytic fields).

Checks:
  1  wave_CurrentU/V reproduce the analytic field inside the wet region
  2  vertical: linear between levels, 'nearest' / 'zero' beyond the range
  3  below-bottom levels on a shoal follow vertical_fill
  4  land strip: horizontal_fill nearest / zero / extrapolate, zeta nearest
  5  time: linear between slices, via wave_force_update and lazily
  6  rotation keyword (domain x-axis 30 deg from grid east)
  7  preserve transport with a flat [general input data] depth
  8  ramp on the velocity only
  9  level_shift and use_level 0
 10  wave_CurrentMean
 11  wave_VeloX/Y/SurfElev == wave + current for a regular wave type,
     wave_VeloZ unchanged
 12  current-only run with wave type none
 13  s_rho vertical axis refused
 14  time coverage refused (start before the file, run past its end)
 15  missing utm_zone refused
 16  real NorKyst800 subset (tools/norkyst800/examples): float fill,
     packed short zeta, per-column valid levels, meridian convergence,
     '+00:00' time-unit suffix
 17  the data tool's synthetic file (tools/norkyst800/examples)

Run from this directory:  python3 run_test.py
(the probe is compiled here from probe.cpp against the openmp library)
"""
import math
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_synthetic as syn  # noqa: E402

PROBE = os.path.join(HERE, 'probe')
SRC = os.path.join(HERE, '..', '..', 'src')
LIB = os.path.join(HERE, '..', '..', 'builds', 'linux64', 'libCFDwavemaker_openmp.a')
TOOLS = os.path.join(HERE, '..', '..', 'tools', 'norkyst800', 'examples')
SVENNER = os.path.join(TOOLS, 'svenner_tiny_20250915_06_08.nc')
TOOLSYN = os.path.join(TOOLS, 'synthetic_oblique_tide.nc')

try:
    import pyproj
    HAVE_PYPROJ = True
except ImportError:
    HAVE_PYPROJ = False

ZONE = syn.ZONE
XS, YS = 290000.0, 6690000.0      # x_shift / y_shift of the domain frame
T0 = syn.T0_STR


# ---------------------------------------------------------------- helpers
def build_probe():
    cmd = ['g++', '-std=c++11', '-O2', '-fopenmp', os.path.join(HERE, 'probe.cpp'),
           '-I' + SRC, LIB, '-lgfortran', '-lnetcdf', '-o', PROBE]
    log = open(os.path.join(HERE, 'probe_build.log'), 'w')
    log.write(' '.join(cmd) + '\n')
    r = subprocess.run(cmd, capture_output=True, text=True)
    log.write(r.stdout + r.stderr)
    if r.returncode != 0:
        cmd2 = cmd[:-2] + ['-lfftw3', '-o', PROBE]
        log.write('\nretry: ' + ' '.join(cmd2) + '\n')
        r = subprocess.run(cmd2, capture_output=True, text=True)
        log.write(r.stdout + r.stderr)
    log.close()
    if r.returncode != 0:
        print(r.stderr[-3000:])
        raise RuntimeError('probe build failed (see probe_build.log)')


def run(sections, cmds, expect_fail=False):
    """write waveinput.dat, run the probe with the commands on stdin"""
    with tempfile.TemporaryDirectory() as td:
        with open(os.path.join(td, 'waveinput.dat'), 'w') as fh:
            fh.write('@v310\n' + '\n'.join(sections) + '\n')
        r = subprocess.run([PROBE], cwd=td, input='\n'.join(cmds) + '\n',
                           capture_output=True, text=True, timeout=300)
        out = r.stdout + r.stderr
        if expect_fail:
            return r.returncode, out
        vals = []
        for ln in r.stdout.splitlines():
            tok = ln.split()
            if tok and tok[0] in ('A', 'U', 'V', 'E', 'M', 'X', 'Y', 'Z', 'S', 'F', 'D'):
                vals.append([float(x) for x in tok[1:]])
        if r.returncode != 0 or len(vals) != len(cmds):
            print(out[-4000:])
            raise RuntimeError(f'probe failed (exit {r.returncode}, {len(vals)} of '
                               f'{len(cmds)} answers)')
        return vals, out


def general(depth):
    return f'[general input data]\ndepth {depth}\n'


def current(path, extra=''):
    return (f'[current data]\nfilename {path}\ntime_t0 {T0}\nutm_zone {ZONE}\n'
            f'x_shift {XS}\ny_shift {YS}\n' + extra)


NONE = '[wave type]\nnone\n'
REGULAR = '[wave type]\nregular\n[wave input regular]\nwave_height 2.0\nwave_period 8.0\n'

P_UTM = pyproj.Proj(proj='utm', zone=ZONE, ellps='WGS84') if HAVE_PYPROJ else None


def convergence(lon, lat):
    """true north -> UTM grid north angle [rad], by finite differences in
    pyproj: true north in the grid frame is (-sin g, cos g)"""
    E, N = P_UTM(lon, lat)
    E2, N2 = P_UTM(lon, lat + 1e-5)
    return math.atan2(-(E2 - E), N2 - N)


def to_domain(E, N, rot_deg=0.0):
    r = math.radians(rot_deg)
    dx, dy = E - XS, N - YS
    return dx * math.cos(r) + dy * math.sin(r), -dx * math.sin(r) + dy * math.cos(r)


def rotate_to_domain(ue, vn, g, rot_deg=0.0):
    r = math.radians(rot_deg)
    ug = ue * math.cos(g) - vn * math.sin(g)
    vg = ue * math.sin(g) + vn * math.cos(g)
    return ug * math.cos(r) + vg * math.sin(r), -ug * math.sin(r) + vg * math.cos(r)


def slice_linear(f, t):
    """linear interpolation between the synthetic file's slices of f(t)"""
    n0 = min(int(math.floor(t / syn.DT)), syn.NT - 2)
    w = (t - n0 * syn.DT) / syn.DT
    return f(n0 * syn.DT) * (1 - w) + f((n0 + 1) * syn.DT) * w


def expected_uv(X, Y, d, t, rot_deg=0.0):
    """domain-frame current at grid point (X, Y), depth d, time t (slice-
    linear in time, analytic in z)"""
    E, N = syn.en_from_grid_xy(X, Y)
    lat, lon = syn.utm_inverse(E, N, ZONE)
    g = convergence(lon, lat)
    ue = slice_linear(lambda tt: syn.analytic_uv(d, tt)[0], t)
    vn = slice_linear(lambda tt: syn.analytic_uv(d, tt)[1], t)
    return rotate_to_domain(ue, vn, g, rot_deg)


def expected_zeta(X, Y, t):
    E, N = syn.en_from_grid_xy(X, Y)
    return slice_linear(lambda tt: syn.analytic_zeta(E, N, tt), t)


def close(a, b, tol):
    return abs(a - b) <= tol


class Tally:
    def __init__(self):
        self.nfail = 0

    def check(self, label, ok, detail=''):
        print(f'[{label}] ' + ('OK' if ok else 'FAIL') + (f'  {detail}' if detail else ''))
        if not ok:
            self.nfail += 1


# ------------------------------------------------------------------ main
def main():
    if not HAVE_PYPROJ:
        print('pyproj is required for the independent reference values')
        return 2
    build_probe()
    T = Tally()
    td = tempfile.mkdtemp(prefix='t011_')
    nc = os.path.join(td, 'synthetic.nc')
    nc_srho = os.path.join(td, 'synthetic_srho.nc')
    syn.write(nc)
    syn.write(nc_srho, srho=True)
    TOL = 2.5e-4      # int16 packing (1e-4 m/s steps) plus UTM round trip

    # points (grid X, Y in metres): centre, two wet points, a shoal point,
    # a land point
    pts_wet = [(0.0, 0.0), (2000.0, -1500.0), (-3000.0, 2500.0)]
    shoal = (0.0, 6400.0)           # row j = 18 (h = 20 m)
    land = (-8800.0, 0.0)           # column i = 1 (land strip i < 3)
    land_nearest_wet = (-7200.0, 0.0)  # column i = 3

    def dom(p, rot=0.0):
        E, N = syn.en_from_grid_xy(*p)
        return to_domain(E, N, rot)

    # ---- 1. wet-region field, surface and sheared ----
    cmds, exp = [], []
    for p in pts_wet:
        x, y = dom(p)
        for d in (0.0, 5.0, 12.0):
            cmds += [f'U {x} {y} {-d} 0', f'V {x} {y} {-d} 0']
            u, v = expected_uv(p[0], p[1], d, 0.0)
            exp += [u, v]
    vals, out = run([NONE, general(120.0), current(nc)], ['A'] + cmds)
    err = max(abs(vals[i + 1][0] - exp[i]) for i in range(len(exp)))
    T.check('1 analytic field in the wet region', vals[0][0] == 1 and err < TOL,
            f'{len(exp)} values, max |err| = {err:.2e} m/s (tol {TOL})')
    T.check('1b startup report', 'meridian convergence' in out and 'footprint corners' in out
            and 'projection_stere (polar_stereographic)' in out)

    # ---- 2. vertical fill beyond the level range ----
    x, y = dom(pts_wet[0])
    cmds = [f'U {x} {y} -150 0', f'U {x} {y} 1.0 0', f'U {x} {y} -100 0']
    vals, _ = run([NONE, general(300.0), current(nc)], cmds)
    u100 = expected_uv(0.0, 0.0, 100.0, 0.0)[0]
    u0 = expected_uv(0.0, 0.0, 0.0, 0.0)[0]
    ok = close(vals[0][0], u100, TOL) and close(vals[1][0], u0, TOL) and close(vals[2][0], u100, TOL)
    vals0, _ = run([NONE, general(300.0), current(nc, 'vertical_fill zero\n')], cmds)
    ok0 = vals0[0][0] == 0.0 and vals0[1][0] == 0.0 and close(vals0[2][0], u100, TOL)
    T.check('2 vertical nearest / zero beyond the level range', ok and ok0,
            f'nearest: {vals[0][0]:.5f} (exp {u100:.5f}), zero: {vals0[0][0]}')

    # ---- 3. shoal: levels below the local bottom ----
    x, y = dom(shoal)
    cmds = [f'U {x} {y} -50 0', f'U {x} {y} -17 0', f'U {x} {y} -12 0']
    vals, _ = run([NONE, general(300.0), current(nc)], cmds)
    u15 = expected_uv(shoal[0], shoal[1], 15.0, 0.0)[0]
    u12 = expected_uv(shoal[0], shoal[1], 12.0, 0.0)[0]
    ok = close(vals[0][0], u15, TOL) and close(vals[1][0], u15, TOL) and close(vals[2][0], u12, TOL)
    vals0, _ = run([NONE, general(300.0), current(nc, 'vertical_fill zero\n')], cmds)
    ok0 = vals0[0][0] == 0.0 and vals0[1][0] == 0.0 and close(vals0[2][0], u12, TOL)
    T.check('3 shoal: below the deepest valid level', ok and ok0,
            f'z=-50 nearest {vals[0][0]:.5f} (exp {u15:.5f}), zero {vals0[0][0]}')

    # ---- 4. land strip ----
    x, y = dom(land)
    cmds = [f'U {x} {y} 0 0', f'V {x} {y} 0 0', f'E {x} {y} 0']
    uL, vL = expected_uv(land[0], land[1], 0.0, 0.0)   # uniform field, convergence at the point
    zL = expected_zeta(*land_nearest_wet, 0.0)         # zeta of the nearest wet column
    res = {}
    for fill in ('nearest', 'zero', 'extrapolate'):
        vals, _ = run([NONE, general(120.0), current(nc, f'horizontal_fill {fill}\n')], cmds)
        res[fill] = vals
    ok_n = close(res['nearest'][0][0], uL, TOL) and close(res['nearest'][1][0], vL, TOL)
    ok_z = res['zero'][0][0] == 0.0 and res['zero'][1][0] == 0.0
    ok_x = close(res['extrapolate'][0][0], uL, TOL) and close(res['extrapolate'][1][0], vL, TOL)
    ok_e = all(close(res[f][2][0], zL, 1e-3) for f in res)   # zeta always nearest
    T.check('4 land strip: nearest / zero / extrapolate, zeta nearest',
            ok_n and ok_z and ok_x and ok_e,
            f'nearest u {res["nearest"][0][0]:.5f} (exp {uL:.5f}), zeta {res["nearest"][2][0]:.5f} '
            f'(exp {zL:.5f}), zero {res["zero"][0][0]}')

    # ---- 5. time interpolation ----
    x, y = dom(pts_wet[0])
    cmds = [f'U {x} {y} 0 300', f'E {x} {y} 300', 'F 1800', f'U {x} {y} 0 1800',
            f'E {x} {y} 1800', f'U {x} {y} -5 2700', f'E {x} {y} 2700', f'U {x} {y} 0 0']
    vals, _ = run([NONE, general(120.0), current(nc)], cmds)
    e = [expected_uv(0, 0, 0, 300)[0], expected_zeta(0, 0, 300), None,
         expected_uv(0, 0, 0, 1800)[0], expected_zeta(0, 0, 1800),
         expected_uv(0, 0, 5, 2700)[0], expected_zeta(0, 0, 2700), expected_uv(0, 0, 0, 0)[0]]
    errs = [abs(vals[i][0] - e[i]) for i in range(len(e)) if e[i] is not None]
    # the analytic (non slice-linear) value at t=300 must differ, or the
    # test would not see the interpolation at all
    distinct = abs(syn.analytic_zeta(*syn.en_from_grid_xy(0, 0), 300) - e[1]) > 1e-3
    T.check('5 time: linear between slices (hook and lazy), back in time',
            max(errs) < 1e-3 and distinct,
            f'max |err| = {max(errs):.2e} (u tol 2.5e-4, zeta float32)')

    # ---- 6. rotation ----
    x, y = dom(pts_wet[1], 30.0)
    cmds = [f'U {x} {y} -5 0', f'V {x} {y} -5 0']
    vals, _ = run([NONE, general(120.0), current(nc, 'rotation 30.\n')], cmds)
    u, v = expected_uv(pts_wet[1][0], pts_wet[1][1], 5.0, 0.0, 30.0)
    T.check('6 rotation 30 deg', close(vals[0][0], u, TOL) and close(vals[1][0], v, TOL),
            f'({vals[0][0]:.5f}, {vals[1][0]:.5f}) exp ({u:.5f}, {v:.5f})')

    # ---- 7. preserve transport ----
    x, y = dom(pts_wet[0])
    xs, ys = dom(shoal)
    cmds = [f'U {x} {y} 0 0', f'U {xs} {ys} 0 0']
    vals, _ = run([NONE, general(60.0), current(nc, 'preserve transport\n')], cmds)
    u_c = expected_uv(0, 0, 0, 0)[0] * syn.H_DEEP / 60.0
    u_s = expected_uv(shoal[0], shoal[1], 0, 0)[0] * syn.H_SHOAL / 60.0
    T.check('7 preserve transport (h_source / h_local)',
            close(vals[0][0], u_c, 2 * TOL) and close(vals[1][0], u_s, TOL),
            f'deep {vals[0][0]:.5f} (exp {u_c:.5f}), shoal {vals[1][0]:.5f} (exp {u_s:.5f})')

    # ---- 8. ramp (velocity only): [ramps] time_rampup_current (v3.8.2) ----
    cmds = [f'U {x} {y} 0 50', f'E {x} {y} 50', 'M 50', f'U {x} {y} 0 200',
            f'U {x} {y} 0 10']
    vals, _ = run([NONE, general(120.0), current(nc, ''),
                   '[ramps]\ntime_rampup_current 20. 120.\n'], cmds)
    u50 = 0.3 * expected_uv(0, 0, 0, 50)[0]
    u200 = expected_uv(0, 0, 0, 200)[0]
    ok = (close(vals[0][0], u50, TOL) and close(vals[1][0], expected_zeta(0, 0, 50), 1e-3)
          and close(vals[2][1], u50, 2e-3) and close(vals[3][0], u200, TOL)
          and vals[4][0] == 0.0)
    T.check('8 [ramps] time_rampup_current on the velocity only', ok,
            f'u(50 s) {vals[0][0]:.5f} (exp {u50:.5f}), mean {vals[2][1]:.5f}, '
            f'u(10 s) {vals[4][0]:.1e} (before the start), zeta unramped')
    # the plain time_rampup ramps the current too; the old [current data]
    # 'ramp' keyword is refused with a pointer to the new one
    vals, _ = run([NONE, general(120.0), current(nc, ''),
                   '[ramps]\ntime_rampup 0. 100.\n'], [f'U {x} {y} 0 50'])
    ok2 = close(vals[0][0], 0.5 * expected_uv(0, 0, 0, 50)[0], TOL)
    _, out = run([NONE, general(120.0), current(nc, 'ramp 100.\n')],
                 [f'U {x} {y} 0 50'], expect_fail=True)
    ok2 = ok2 and 'time_rampup_current' in out
    T.check('8b plain time_rampup ramps the current; old ramp keyword refused', ok2,
            f'u(50 s) {vals[0][0]:.5f}, refusal message found={"time_rampup_current" in out}')

    # ---- 9. level_shift / use_level ----
    cmds = [f'E {x} {y} 0', f'S {x} {y} 0']
    vals, _ = run([NONE, general(120.0), current(nc, 'level_shift 0.1\n')], cmds)
    vals0, _ = run([NONE, general(120.0), current(nc, 'use_level 0\n')], cmds)
    z0 = expected_zeta(0, 0, 0)
    ok = (close(vals[0][0], z0 + 0.1, 1e-3) and close(vals[1][0], z0 + 0.1, 1e-3)
          and vals0[0][0] == 0.0 and vals0[1][0] == 0.0)
    T.check('9 level_shift and use_level 0', ok, f'{vals[0][0]:.4f} / {vals0[0][0]}')

    # ---- 10. footprint mean ----
    vals, _ = run([NONE, general(120.0), current(nc)], ['M 0', 'M 300'])
    u, v = expected_uv(0, 0, 0, 0)
    u3, v3 = expected_uv(0, 0, 0, 300)
    ok = (vals[0][0] == 1 and close(vals[0][1], u, 2e-3) and close(vals[0][2], v, 2e-3)
          and close(vals[1][1], u3, 2e-3) and close(vals[1][2], v3, 2e-3))
    T.check('10 wave_CurrentMean', ok,
            f'({vals[0][1]:.4f}, {vals[0][2]:.4f}) exp ({u:.4f}, {v:.4f})')

    # ---- 11. combined kinematics with a regular wave ----
    q = [f'X {x} {y} -3 4.2', f'Y {x} {y} -3 4.2', f'Z {x} {y} -3 4.2', f'S {x} {y} 4.2']
    wc, _ = run([REGULAR, general(120.0), current(nc)], q)
    w, _ = run([REGULAR, general(120.0)], q)
    c, _ = run([NONE, general(120.0), current(nc)],
               [f'U {x} {y} -3 4.2', f'V {x} {y} -3 4.2', f'E {x} {y} 4.2'])
    ok = (close(wc[0][0] - w[0][0], c[0][0], 1e-9) and close(wc[1][0] - w[1][0], c[1][0], 1e-9)
          and wc[2][0] == w[2][0] and close(wc[3][0] - w[3][0], c[2][0], 1e-9)
          and abs(w[0][0]) > 0.05 and abs(c[0][0]) > 0.1)
    T.check('11 wave_VeloX/Y/SurfElev = wave + current, VeloZ unchanged', ok,
            f'X: {wc[0][0]:.5f} = {w[0][0]:.5f} + {c[0][0]:.5f}')

    # ---- 12. current only (wave type none) ----
    vals, _ = run([NONE, general(120.0), current(nc)],
                  [f'X {x} {y} -3 100', f'U {x} {y} -3 100', f'S {x} {y} 100', f'E {x} {y} 100',
                   f'Z {x} {y} -3 100'])
    ok = vals[0][0] == vals[1][0] and vals[2][0] == vals[3][0] and vals[4][0] == 0.0 and vals[1][0] != 0.0
    T.check('12 current-only run with wave type none', ok)

    # ---- 13. s_rho refused ----
    rc, out = run([NONE, general(120.0), current(nc_srho)], ['A'], expect_fail=True)
    T.check('13 s_rho vertical axis refused', rc != 0 and 's_rho' in out and 'ZDEPTHS' in out)

    # ---- 14. time coverage ----
    early = current(nc).replace(f'time_t0 {T0}', 'time_t0 20150810110000')
    rc, out = run([NONE, general(120.0), early], ['A'], expect_fail=True)
    ok1 = rc != 0 and 'before the first slice' in out
    rc, out = run([NONE, general(120.0), current(nc)], ['A', 'F 7200'], expect_fail=True)
    ok2 = rc != 0 and 'after the last slice' in out
    T.check('14 time coverage refused (start before / run past the file)', ok1 and ok2)

    # ---- 15. utm_zone required ----
    nozone = current(nc).replace(f'utm_zone {ZONE}\n', '')
    rc, out = run([NONE, general(120.0), nozone], ['A'], expect_fail=True)
    T.check('15 missing utm_zone refused', rc != 0 and 'utm_zone' in out)

    # ---- 16. real NorKyst800 subset ----
    if os.path.exists(SVENNER):
        from netCDF4 import Dataset
        ds = Dataset(SVENNER)
        for v in ('u_eastward', 'v_northward', 'zeta'):
            ds[v].set_auto_maskandscale(False)
        U = ds['u_eastward'][:]; V = ds['v_northward'][:]; Zr = ds['zeta'][:]
        lon = ds['lon'][:]; lat = ds['lat'][:]; dep = ds['depth'][:]
        ds.close()
        j, i = 1, 1
        E, N = P_UTM(lon[j, i], lat[j, i])
        g = convergence(lon[j, i], lat[j, i])
        kmax = max(k for k in range(len(dep)) if U[0, k, j, i] < 1e30)
        cur = (f'[current data]\nfilename {SVENNER}\ntime_t0 20250915060000\nutm_zone {ZONE}\n')
        cmds = [f'U {E} {N} 0 0', f'V {E} {N} 0 0', f'U {E} {N} {-dep[kmax]} 0',
                f'U {E} {N} {-(dep[kmax] + 20)} 0', f'E {E} {N} 0', f'E {E} {N} 1800',
                f'U {E} {N} 0 1800']
        vals, out = run([NONE, general(60.0), cur], cmds)
        u0, v0 = rotate_to_domain(U[0, 0, j, i], V[0, 0, j, i], g)
        uk, _ = rotate_to_domain(U[0, kmax, j, i], V[0, kmax, j, i], g)
        z0 = Zr[0, j, i] * 0.001
        z1 = 0.5 * (Zr[0, j, i] + Zr[1, j, i]) * 0.001
        u18 = 0.5 * (rotate_to_domain(U[0, 0, j, i], V[0, 0, j, i], g)[0]
                     + rotate_to_domain(U[1, 0, j, i], V[1, 0, j, i], g)[0])
        # 5e-6 m/s: float32 data, and the reader's series convergence
        # against pyproj's exact one (1e-5 deg)
        ok = (close(vals[0][0], u0, 5e-6) and close(vals[1][0], v0, 5e-6)
              and close(vals[2][0], uk, 5e-6) and close(vals[3][0], uk, 5e-6)
              and close(vals[4][0], z0, 1e-6) and close(vals[5][0], z1, 1e-6)
              and close(vals[6][0], u18, 5e-6))
        T.check('16 real NorKyst800 subset: float fill, packed zeta, deepest valid level, convergence',
                ok, f'u {vals[0][0]:.6f} (exp {u0:.6f}, convergence {math.degrees(g):.2f} deg), '
                    f'zeta {vals[4][0]:.4f} (exp {z0:.4f}), {kmax + 1} valid levels')
        # a copy with the "+00:00" suffix on the time units
        nc_tz = os.path.join(td, 'svenner_tz.nc')
        shutil.copy(SVENNER, nc_tz)
        d2 = Dataset(nc_tz, 'a')
        d2['time'].units = 'seconds since 1970-01-01 00:00:00 +00:00'
        d2.close()
        vals2, _ = run([NONE, general(60.0), cur.replace(SVENNER, nc_tz)], cmds[:1])
        T.check('16b time units with a +00:00 suffix', close(vals2[0][0], u0, 5e-6))
    else:
        print('[16] skipped (no tools/norkyst800/examples/svenner_tiny file)')

    # ---- 17. the data tool's synthetic file ----
    if os.path.exists(TOOLSYN):
        from netCDF4 import Dataset
        ds = Dataset(TOOLSYN)
        a = {k: ds.getncattr(k) for k in ds.ncattrs() if k.startswith('synthetic_')}
        mask = ds['mask'][:]; lon = ds['lon'][:]; lat = ds['lat'][:]
        tfile = ds['time'][:]
        depf = ds['depth'][:]
        ds.close()
        w = 2 * math.pi / a['synthetic_tide_period']
        phi = math.radians(a['synthetic_tide_phase_deg'])
        h = a['synthetic_h']

        def uv_true(d, t):
            s = 1 - a['synthetic_shear'] * min(d, h) / h
            return ((a['synthetic_u0'] + a['synthetic_tide_current_u'] * math.sin(w * t + phi)) * s,
                    (a['synthetic_v0'] + a['synthetic_tide_current_v'] * math.sin(w * t + phi)) * s)

        def zeta_true(t):
            return a['synthetic_level'] + a['synthetic_tide_amp'] * math.sin(w * t + phi)

        dtf = tfile[1] - tfile[0]

        def sl(f, t):
            n0 = min(int(t // dtf), len(tfile) - 2)
            ww = (t - n0 * dtf) / dtf
            return f(n0 * dtf) * (1 - ww) + f((n0 + 1) * dtf) * ww

        Ec, Nc = a['synthetic_centre_easting'], a['synthetic_centre_northing']
        lonc, latc = P_UTM(Ec, Nc, inverse=True)
        g = convergence(lonc, latc)
        jl, il = [(jj, ii) for jj in range(mask.shape[0]) for ii in range(mask.shape[1])
                  if mask[jj, ii] == 0][0]
        El, Nl = P_UTM(lon[jl, il], lat[jl, il])
        gl = convergence(lon[jl, il], lat[jl, il])
        cur = (f'[current data]\nfilename {TOOLSYN}\ntime_t0 20250915060000\nutm_zone {ZONE}\n')
        cmds = [f'U {Ec} {Nc} 0 0', f'V {Ec} {Nc} 0 0', f'U {Ec} {Nc} -30 1800', f'E {Ec} {Nc} 1800',
                f'U {El} {Nl} 0 0', f'U {Ec} {Nc} -200 0']
        vals, out = run([NONE, general(60.0), cur], cmds)
        e0 = rotate_to_domain(*uv_true(0, 0), g)
        e30 = (sl(lambda t: rotate_to_domain(*uv_true(30, t), g)[0], 1800))
        ez = sl(zeta_true, 1800)
        el = rotate_to_domain(*uv_true(0, 0), gl)[0]
        # z = -200 lies below the deepest VALID level (levels deeper than h
        # are fill in the file), which vertical_fill nearest holds
        d_valid = max(d for d in depf if d <= h)
        e200 = rotate_to_domain(*uv_true(d_valid, 0), g)[0]
        ok = (close(vals[0][0], e0[0], 5e-6) and close(vals[1][0], e0[1], 5e-6)
              and close(vals[2][0], e30, 5e-6) and close(vals[3][0], ez, 1.5e-3)
              and close(vals[4][0], el, 5e-6) and close(vals[5][0], e200, 5e-6))
        T.check('17 data-tool synthetic file (oblique tide, land east)', ok,
                f'u {vals[0][0]:.6f} (exp {e0[0]:.6f}), u(z=-30,t=1800) {vals[2][0]:.6f} '
                f'(exp {e30:.6f}), zeta {vals[3][0]:.4f} (exp {ez:.4f}), land {vals[4][0]:.6f} '
                f'(exp {el:.6f}), z=-200 {vals[5][0]:.6f} (exp {e200:.6f})')
    else:
        print('[17] skipped (no tools/norkyst800/examples/synthetic_oblique_tide file)')

    shutil.rmtree(td, ignore_errors=True)
    print('all current-reader tests passed' if T.nfail == 0
          else f'{T.nfail} CURRENT-READER TEST(S) FAILED')
    return 1 if T.nfail else 0


if __name__ == '__main__':
    sys.exit(main())
