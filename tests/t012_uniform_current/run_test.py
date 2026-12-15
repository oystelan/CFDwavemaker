#!/usr/bin/env python3
"""Uniform current (Doppler shift) tests, 'current' under [wave input
irregular] (v3.8.1).

A uniform, depth-independent current U is a Galilean transformation of the
second-order solution: the wave field with U at (x, t) equals the field
without U at x - U (t - tofmax), plus U in the horizontal velocity. In the
component phase this is the Doppler shift omega_abs = sigma + k.U with the
intrinsic sigma from the still-water dispersion relation. The library keeps
omega[] intrinsic and adds -k.U (t - tofmax) to every phase, in the direct
path and in the sigma-FFT fill, so these checks exercise both.

Checks:
  1  Galilean invariance, direct Sharma & Dean path, short-crested
     (eta, u, v, w, p at random points, relative 1e-10)
  2  Galilean invariance, direct Smit sigma path, same points
  3  OMEGA column read as absolute frequency: a monochromatic wave on a
     following and on an opposing current has period 2 pi / omega_abs at a
     fixed point and the wavelength of the Doppler-shifted dispersion
     relation solved here independently
  4  wave blocking (opposing current faster than the group velocity) is
     refused at initialization
  5  sigma-FFT lsgrid fill with U != 0 equals the direct Smit evaluation at
     the lattice nodes and stored time levels (1D lattice, long-crested)
  6  the same on a 2D short-crested lattice
  7  epsilon-scaling consistency Smit versus Sharma & Dean (slope 3 in u
     and w) is unchanged by the current (with sum_interaction_limit off:
     the default limit drops the bichromatic sum pair on the S&D path)
  8  wave_CurrentActive / wave_CurrentU / wave_CurrentMean report U, and
     wave_VeloX minus wave_CurrentU is the pure wave velocity
  9  'dispersion mean' under [current data] (synthetic NorKyst file from
     tools/norkyst800/examples): the pure wave part is the Galilean shift
     of the 'dispersion none' run by X(t) = int U_dop dtau, with U_dop the
     time-varying boundary-mean current reported by wave_DopplerCurrent
     (v3.8.2), unramped and ramped by [ramps] time_rampup_current
 10  uniform 'current' ramped by time_rampup_current: Galilean shift by the
     closed-form X(t); the wave ramp (time_rampup_wave) is separate
 11  lsgrid path with a late wave start (time_rampup_wave 60 90): zero
     before the start, the stored window jumps there instead of filling
     every slice, exact collocation afterwards

Run from anywhere:  python3 run_test.py      (writes runs/ next to this file)
"""
import ctypes
import glob
import json
import os
import re
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, 'runs')
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
G = 9.81


def lib_path():
    with open(os.path.join(ROOT, 'src', 'VERSION')) as f:
        ver = f.read().strip()
    p = os.path.join(ROOT, 'builds', 'linux64',
                     f'libCFDwavemaker_v{ver}_openmp.so')
    if not os.path.exists(p):
        cands = sorted(glob.glob(os.path.join(ROOT, 'builds', 'linux64',
                                              'libCFDwavemaker_v*_openmp.so')),
                       key=os.path.getmtime)
        p = cands[-1]
    return p


# ----------------------------------------------------------------- helpers

def solve_k_still(om, h):
    k = om * om / G
    for _ in range(200):
        k = om * om / (G * np.tanh(k * h))
    return k


def solve_k_doppler(om_abs, Up, h):
    """(om_abs - k Up)^2 = g k tanh(k h), positive-intrinsic branch."""
    k = solve_k_still(om_abs, h)
    for _ in range(200):
        sig = om_abs - k * Up
        th = np.tanh(k * h)
        f = sig * sig - G * k * th
        df = -2 * sig * Up - G * th - G * k * h * (1 - th * th)
        k -= f / df
    return k


def write_input(path, rows, k_first, theory, order=2, depth=60.0,
                current=None, current_omega=None, tofmax=0.0,
                lsgrid=None, mtheta=0.0, ramps=None, extra=None):
    """rows: list of (omega, k, A, phase, theta[rad]). k_first writes the
    K column (equal_dk 1), else the OMEGA column (equal_dk 0)."""
    lines = ['@v301', '[wave type]', 'irregular', '',
             '[general input data]', f'depth {depth}', f'mtheta {mtheta}',
             f'gravity {G}', 'rho 1025.0', '',
             '[wave reference point]', f'time {tofmax}', 'x 0.0', 'y 0.0', '',
             '[wave input irregular]',
             f'equal_dk {1 if k_first else 0}',
             f'vertical_theory {theory}',
             f'kinematics_surf_extrap {order}']
    if current is not None:
        lines.append(f'current {current[0]} {current[1]}')
    if current_omega is not None:
        lines.append(f'current_omega {current_omega}')
    if extra:
        lines += list(extra)
    lines += [f'nfreq {len(rows)}', 'ndir 0',
              '# ' + ('K' if k_first else 'OMEGA') + ' A PHASE THETA']
    for om, k, a, ph, th in rows:
        lines.append(f'{(k if k_first else om):.15e} {a:.15e} {ph:.15e} '
                     f'{th:.15e}')
    if lsgrid is not None:
        b = lsgrid['bounds']
        lines += ['', '[lsgrid]',
                  f'bounds {b[0]} {b[1]} {b[2]} {b[3]}',
                  f"nx {lsgrid['nx']}", f"ny {lsgrid['ny']}",
                  f"nl {lsgrid['nl']}", f"t0 {lsgrid['t0']}",
                  f"dt {lsgrid['dt']}"]
    if ramps:
        lines += ['', '[ramps]'] + list(ramps)
    lines.append('')
    os.makedirs(path, exist_ok=True)
    with open(os.path.join(path, 'waveinput.dat'), 'w') as f:
        f.write('\n'.join(lines))


def evaluate(path, queries):
    """Run the library in a fresh process in `path`. queries: list of
    (fn, x, y, z, t). Returns (returncode, values or None, log)."""
    qf = os.path.join(path, 'queries.json')
    rf = os.path.join(path, 'results.json')
    with open(qf, 'w') as f:
        json.dump(queries, f)
    if os.path.exists(rf):
        os.remove(rf)
    r = subprocess.run([sys.executable, os.path.abspath(__file__),
                        '--worker', path, qf, rf],
                       cwd=path, capture_output=True, text=True)
    log = r.stdout + r.stderr
    with open(os.path.join(path, 'run.log'), 'w') as f:
        f.write(log)
    vals = None
    if r.returncode == 0 and os.path.exists(rf):
        with open(rf) as f:
            vals = np.array(json.load(f))
    return r.returncode, vals, log


def worker(path, qf, rf):
    os.chdir(path)
    lib = ctypes.CDLL(lib_path())
    for fn in ('wave_VeloX', 'wave_VeloY', 'wave_VeloZ', 'wave_DynPres',
               'wave_CurrentU', 'wave_CurrentV'):
        f = getattr(lib, fn)
        f.restype = ctypes.c_double
        f.argtypes = [ctypes.c_double] * 4
    lib.wave_SurfElev.restype = ctypes.c_double
    lib.wave_SurfElev.argtypes = [ctypes.c_double] * 3
    lib.wave_CurrentActive.restype = ctypes.c_int
    lib.wave_CurrentMean.restype = ctypes.c_int
    lib.wave_CurrentMean.argtypes = [ctypes.c_double,
                                     ctypes.POINTER(ctypes.c_double),
                                     ctypes.POINTER(ctypes.c_double)]
    lib.wave_DopplerCurrent.restype = ctypes.c_int
    lib.wave_DopplerCurrent.argtypes = lib.wave_CurrentMean.argtypes
    lib.wave_CurrentRamp.restype = ctypes.c_double
    lib.wave_CurrentRamp.argtypes = [ctypes.c_double]
    lib.wave_force_update.argtypes = [ctypes.c_double]
    if lib.wave_Initialize() != 0:
        sys.exit(3)
    with open(qf) as f:
        queries = json.load(f)
    out = [None] * len(queries)
    t_last = None
    # lsgrid mode stores two time levels at a time and only moves forward:
    # evaluate in time order (a no-op for the direct path) and advance the
    # grid before querying a new time
    order = sorted(range(len(queries)), key=lambda i: queries[i][4])
    for idx in order:
        q = queries[idx]
        fn = q[0]
        if fn not in ('active', 'dopU', 'dopV', 'ramp') and q[4] != t_last:
            lib.wave_force_update(q[4])
            t_last = q[4]
        if fn == 'eta':
            out[idx] = lib.wave_SurfElev(q[1], q[2], q[4])
        elif fn == 'active':
            out[idx] = float(lib.wave_CurrentActive())
        elif fn in ('meanU', 'meanV'):
            U = ctypes.c_double(0.0)
            V = ctypes.c_double(0.0)
            lib.wave_CurrentMean(q[4], ctypes.byref(U), ctypes.byref(V))
            out[idx] = U.value if fn == 'meanU' else V.value
        elif fn in ('dopU', 'dopV'):
            U = ctypes.c_double(0.0)
            V = ctypes.c_double(0.0)
            lib.wave_DopplerCurrent(q[4], ctypes.byref(U), ctypes.byref(V))
            out[idx] = U.value if fn == 'dopU' else V.value
        elif fn == 'ramp':
            out[idx] = lib.wave_CurrentRamp(q[4])
        else:
            name = {'u': 'wave_VeloX', 'v': 'wave_VeloY', 'w': 'wave_VeloZ',
                    'p': 'wave_DynPres', 'cu': 'wave_CurrentU',
                    'cv': 'wave_CurrentV'}[fn]
            out[idx] = getattr(lib, name)(q[1], q[2], q[3], q[4])
    with open(rf, 'w') as f:
        json.dump(out, f)
    sys.stdout.flush()
    os._exit(0)   # skip the library's static destructors


# ----------------------------------------------------------------- cases

PASS = []


def report(name, ok, detail=''):
    PASS.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f'  ({detail})' if detail else ''))


def jonswap_rows(n, om0, om1, hs, tp, depth, dirs, seed, k_first=False,
                 dk=None):
    rng = np.random.default_rng(seed)
    if k_first:
        k = (np.arange(n) + 5) * dk
        om = np.sqrt(G * k * np.tanh(k * depth))
    else:
        om = np.linspace(om0, om1, n)
        k = solve_k_still(om, depth)
    omp = 2 * np.pi / tp
    S = om ** -5 * np.exp(-1.25 * (omp / om) ** 4)
    a = np.sqrt(S)
    a *= (hs / 4.0) / np.sqrt(np.sum(a ** 2 / 2))
    ph = rng.uniform(0, 2 * np.pi, n)
    th = np.array([dirs[i % len(dirs)] for i in range(n)])
    return [(om[i], k[i], a[i], ph[i], th[i]) for i in range(n)]


def galilean(theory, label):
    depth = 60.0
    tofmax = 30.0
    U = (0.8, -0.4)
    rows = jonswap_rows(18, 0.45, 1.2, 4.0, 10.0, depth,
                        dirs=np.radians([-20.0, 0.0, 25.0]), seed=3)
    rng = np.random.default_rng(11)
    pts = [(rng.uniform(-100, 100), rng.uniform(-60, 60),
            rng.uniform(-50, -4.5), rng.uniform(0, 80)) for _ in range(10)]
    fields = ('eta', 'u', 'v', 'w', 'p')
    qU = [(f, x, y, z, t) for (x, y, z, t) in pts for f in fields]
    q0 = [(f, x - U[0] * (t - tofmax), y - U[1] * (t - tofmax), z, t)
          for (x, y, z, t) in pts for f in fields]
    dU = os.path.join(RUNS, f'gal_{label}_U')
    d0 = os.path.join(RUNS, f'gal_{label}_0')
    # omega-primary input with 'current_omega intrinsic' keeps the same
    # component set in both runs (the frames differ only by the shift)
    write_input(dU, rows, False, theory, current=U,
                current_omega='intrinsic', tofmax=tofmax, depth=depth)
    write_input(d0, rows, False, theory, tofmax=tofmax, depth=depth)
    rcU, vU, logU = evaluate(dU, qU)
    rc0, v0, log0 = evaluate(d0, q0)
    if rcU or rc0:
        report(f'Galilean invariance, {label}', False,
               f'run failed rc={rcU},{rc0}; see runs/gal_{label}_*/run.log')
        return
    vU = vU.reshape(len(pts), len(fields))
    v0 = v0.reshape(len(pts), len(fields))
    vU[:, 1] -= U[0]
    vU[:, 2] -= U[1]
    scale = np.maximum(np.abs(v0).max(axis=0), 1e-12)
    err = np.abs(vU - v0).max(axis=0) / scale
    report(f'Galilean invariance, {label} direct path', bool(np.all(err < 1e-10)),
           'max rel err ' + ' '.join(f'{f}={e:.1e}' for f, e in zip(fields, err)))


def absolute_omega():
    depth = 40.0
    om = 0.8
    a = 0.5
    ok_all = True
    details = []
    for U in (0.9, -0.9):
        rows = [(om, solve_k_still(om, depth), a, 0.3, 0.0)]
        d = os.path.join(RUNS, f'abs_omega_U{U:+.1f}')
        write_input(d, rows, False, 'sharma', order=0, depth=depth,
                    current=(U, 0.0))
        T = 2 * np.pi / om
        kd = solve_k_doppler(om, U, depth)
        Ld = 2 * np.pi / kd
        x0, t0 = 12.3, 4.7
        q = [('eta', x0, 0.0, 0.0, t0), ('eta', x0, 0.0, 0.0, t0 + T),
             ('eta', x0 + Ld, 0.0, 0.0, t0), ('eta', x0 - 0.37 * Ld, 0.0, 0.0, t0),
             ('eta', x0, 0.0, 0.0, t0 + 0.37 * T)]
        rc, v, log = evaluate(d, q)
        if rc:
            ok_all = False
            details.append(f'U={U}: run failed')
            continue
        e_t = abs(v[1] - v[0]) / a
        e_x = abs(v[2] - v[0]) / a
        # the phase advance of 0.37 period at fixed x equals that of a
        # backward displacement of 0.37 wavelengths (wave travels +x)
        e_prop = abs(v[4] - v[3]) / a
        ok = e_t < 1e-10 and e_x < 1e-10 and e_prop < 1e-10
        ok_all &= ok
        details.append(f'U={U:+.1f}: k_still={solve_k_still(om, depth):.5f} '
                       f'k_doppler={kd:.5f} errs {e_t:.1e} {e_x:.1e} {e_prop:.1e}')
    report('OMEGA column is the absolute frequency with a current', ok_all,
           '; '.join(details))


def blocking():
    depth = 40.0
    om = 3.0          # deep-water blocking at U = -g/(4 om) = -0.8175 m/s
    rows = [(om, solve_k_still(om, depth), 0.05, 0.0, 0.0)]
    d = os.path.join(RUNS, 'blocking')
    write_input(d, rows, False, 'sharma', order=0, depth=depth,
                current=(-1.0, 0.0))
    rc, v, log = evaluate(d, [('eta', 0.0, 0.0, 0.0, 0.0)])
    report('wave blocking refused at initialization',
           rc != 0 and 'wave blocking' in log,
           f'rc={rc}, message found={"wave blocking" in log}')


def fft_vs_direct(twodim):
    """FFT lsgrid fill (U != 0) against the direct Smit evaluation at the
    lattice nodes and the stored time levels: the stored values are exact
    collocation values, so the two must agree to round-off. The vertical
    nodes used are the top layer (s = 0, z = eta) and the bottom layer
    (s = -1, z = -depth), which need no knowledge of the layer grading."""
    depth = 60.0
    tofmax = 20.0
    U = (0.7, 0.4)
    if twodim:
        dkx, dky = 0.01, 0.02
        rows = []
        rng = np.random.default_rng(5)
        for jx in range(6, 15):
            for jy in range(-2, 3):
                kx, ky = jx * dkx, jy * dky
                k = np.hypot(kx, ky)
                om = np.sqrt(G * k * np.tanh(k * depth))
                rows.append((om, k, 0.0, rng.uniform(0, 2 * np.pi),
                             np.arctan2(ky, kx)))
        oms = np.array([r[0] for r in rows])
        S = oms ** -5 * np.exp(-1.25 * (2 * np.pi / 10.0 / oms) ** 4)
        a = np.sqrt(S)
        a *= 1.0 / np.sqrt(np.sum(a ** 2 / 2))     # Hs = 4 m
        rows = [(r[0], r[1], a[i], r[3], r[4]) for i, r in enumerate(rows)]
        lsg = {'bounds': (0.0, 600.0, -150.0, 150.0), 'nx': 128, 'ny': 32,
               'nl': 12, 't0': 0.0, 'dt': 0.5}
        label = '2D short-crested lattice'
    else:
        rows = jonswap_rows(40, 0, 0, 4.0, 10.0, depth, dirs=[0.0], seed=7,
                            k_first=True, dk=0.0025)
        lsg = {'bounds': (0.0, 500.0, -5.0, 5.0), 'nx': 128, 'ny': 3,
               'nl': 12, 't0': 0.0, 'dt': 0.5}
        label = '1D long-crested lattice'
    tag = '2d' if twodim else '1d'
    dF = os.path.join(RUNS, f'fft_{tag}_lsgrid')
    dD = os.path.join(RUNS, f'fft_{tag}_direct')
    write_input(dF, rows, True, 'smit', current=U, tofmax=tofmax,
                depth=depth, lsgrid=lsg)
    write_input(dD, rows, True, 'smit', current=U, tofmax=tofmax,
                depth=depth)
    # first pass: the surface at the nodes (needed for the top-layer z)
    rcF, _, logF = evaluate(dF, [('eta', 0.0, 0.0, 0.0, 0.0)])
    m = re.search(r'node spacing dx=([0-9.eE+-]+) m', logF)
    m2 = re.search(r'Lx=([0-9.eE+-]+) m(?:, Ly=([0-9.eE+-]+) m)?, (\d+) layers',
                   logF)
    g = re.search(r'(\d+)x(\d+) grid', logF)
    if rcF or not (m and g):
        report(f'sigma-FFT fill with current, {label}', False,
               f'FFT path not set up (rc={rcF}); see runs/fft_{tag}_lsgrid/run.log')
        return
    # exact node spacing: the lattice period 2 pi / dk over the FFT size
    # (the log prints dx rounded, which is not good enough at node 100)
    nfftx, nffty = int(g.group(1)), int(g.group(2))
    dx = 2 * np.pi / (dkx if twodim else 0.0025) / nfftx
    dy = 2 * np.pi / dky / nffty if twodim else 0.0
    nwin = int((lsg['bounds'][1] - lsg['bounds'][0]) / dx)
    xs = [lsg['bounds'][0] + i * dx
          for i in (0, 7, int(0.4 * nwin), int(0.9 * nwin))]
    ys = [lsg['bounds'][2] + j * dy for j in (0, 9, 20)] if twodim else [0.0]
    ts = [lsg['t0'] + j * lsg['dt'] for j in (0, 1, 3)]
    nodes = [(x, y, t) for x in xs for y in ys for t in ts]
    qeta = [('eta', x, y, 0.0, t) for (x, y, t) in nodes]
    rcF, etaF, logF = evaluate(dF, qeta)
    rcD, etaD, logD = evaluate(dD, qeta)
    if rcF or rcD:
        report(f'sigma-FFT fill with current, {label}', False,
               f'run failed rc={rcF},{rcD}')
        return
    fields = ('u', 'v', 'w')
    q = []
    for (x, y, t), e in zip(nodes, etaD):
        for z in (e - 1e-9, -depth + 1e-9):
            q += [(f, x, y, z, t) for f in fields]
    rcF, vF, logF = evaluate(dF, q)
    rcD, vD, logD = evaluate(dD, q)
    if rcF or rcD:
        report(f'sigma-FFT fill with current, {label}', False,
               f'run failed rc={rcF},{rcD}')
        return
    vF = vF.reshape(-1, len(fields))
    vD = vD.reshape(-1, len(fields))
    err_eta = np.abs(etaF - etaD).max() / np.abs(etaD).max()
    err = np.abs(vF - vD).max(axis=0) / np.maximum(np.abs(vD).max(axis=0), 1e-12)
    ok = err_eta < 1e-9 and bool(np.all(err < 1e-8))
    report(f'sigma-FFT fill with current equals direct Smit at the nodes, {label}',
           ok, f'{len(nodes)} nodes x 2 layers x 3 levels, max rel err eta={err_eta:.1e} '
           + ' '.join(f'{f}={e:.1e}' for f, e in zip(fields, err)))


def eps_scaling():
    depth = 10.0
    om1, om2 = 0.7854, 0.8796
    a1, a2 = 0.75, 0.60
    eps = 2.0 ** -np.arange(0, 4)
    pts = [(x, z) for x in (3.1, 17.9, 41.3) for z in (-3.0, -6.5)]
    t = 7.3
    fields = ('u', 'w', 'p')
    slopes = {}
    for U in (0.0, 0.5):
        res = {th: [] for th in ('sharma', 'smit')}
        for e in eps:
            rows = [(om1, solve_k_still(om1, depth), a1 * e, 0.0, 0.0),
                    (om2, solve_k_still(om2, depth), a2 * e, 1.1, 0.0)]
            for th in ('sharma', 'smit'):
                d = os.path.join(RUNS, f'eps_U{U:.1f}_{th}_{e:.4f}')
                # every pair: the two-component sum harmonic is the second
                # order field, which the default sum-interaction limit
                # (k_i + k_m <= max k of the set) would drop on the S&D path
                # while the smit path keeps it (3.8.2)
                write_input(d, rows, False, th, depth=depth,
                            current=(U, 0.0) if U else None,
                            current_omega='intrinsic' if U else None,
                            extra=['sum_interaction_limit off'])
                q = [(f, x, 0.0, z, t) for (x, z) in pts for f in fields]
                rc, v, log = evaluate(d, q)
                if rc:
                    report('epsilon scaling with current', False,
                           f'run failed: {d}')
                    return
                res[th].append(v.reshape(len(pts), len(fields)))
        diff = np.array([np.abs(s - m).max(axis=0)
                         for s, m in zip(res['sharma'], res['smit'])])
        sl = [np.polyfit(np.log(eps), np.log(diff[:, j]), 1)[0]
              for j in range(len(fields))]
        slopes[U] = sl
    s0, s1 = slopes[0.0], slopes[0.5]
    ok = all(abs(a - b) < 0.3 for a, b in zip(s0, s1)) \
        and all(s > 2.8 for s in s1)
    report('epsilon-scaling slope 3 (u, w, p) holds with the current', ok,
           'U=0: ' + ' '.join(f'{f}={s:.2f}' for f, s in zip(fields, s0))
           + ' | U=0.5: ' + ' '.join(f'{f}={s:.2f}' for f, s in zip(fields, s1)))


def api_report():
    depth = 60.0
    U = (0.6, -0.2)
    rows = jonswap_rows(8, 0.5, 1.0, 2.0, 9.0, depth, dirs=[0.0], seed=1)
    d = os.path.join(RUNS, 'api')
    write_input(d, rows, False, 'sharma', current=U, depth=depth)
    d0 = os.path.join(RUNS, 'api_nocurrent')
    write_input(d0, rows, False, 'sharma', depth=depth)
    x, y, z, t = 5.0, 2.0, -10.0, 3.0
    q = [('active', 0, 0, 0, 0), ('cu', x, y, z, t), ('cv', x, y, z, t),
         ('meanU', 0, 0, 0, t), ('meanV', 0, 0, 0, t),
         ('u', x, y, z, t), ('v', x, y, z, t)]
    rc, v, log = evaluate(d, q)
    rc0, v0, log0 = evaluate(d0, [('active', 0, 0, 0, 0)])
    if rc or rc0:
        report('current API', False, 'run failed')
        return
    ok = (v[0] == 1.0 and abs(v[1] - U[0]) < 1e-14 and abs(v[2] - U[1]) < 1e-14
          and abs(v[3] - U[0]) < 1e-14 and abs(v[4] - U[1]) < 1e-14
          and v0[0] == 0.0 and abs(v[5] - v[1]) < 10.0 and abs(v[6] - v[2]) < 10.0)
    report('wave_CurrentActive/U/V/Mean report the uniform current', ok,
           f'active={v[0]:.0f} U=({v[1]:.3f},{v[2]:.3f}) mean=({v[3]:.3f},{v[4]:.3f}), '
           f'inactive without current={v0[0]:.0f}')


def ramp_displacement(ts, Us, t_ref, t):
    """int_{t_ref}^{t} U(tau) dtau from samples (ts, Us) on a fine uniform
    grid, trapezoid (exact for the library's piecewise-linear table when the
    nodes are included; here the error is bounded by the sampling)."""
    tt = np.linspace(min(t_ref, t), max(t_ref, t), 4001)
    uu = np.interp(tt, ts, Us)
    X = np.trapz(uu, tt)
    return X if t >= t_ref else -X


def dispersion_mean(ramped):
    """'dispersion mean' under [current data]: the components are Doppler
    shifted with the BOUNDARY-mean surface current of the ocean-model file
    (v3.8.2): the wavenumbers from its unramped value at the reference time,
    the phase advance from the integral of its ramped, time-varying value
    (wave_DopplerCurrent). Checked as a Galilean shift of the pure wave part
    (wave_VeloX minus wave_CurrentU) by the displacement X(t) = int U dtau
    against a run with 'dispersion none'. With ramped=True the current is
    ramped by [ramps] time_rampup_current, which the displacement follows."""
    name = "'dispersion mean' Doppler shift, boundary mean" + (
        ', current ramped 20-80 s' if ramped else ', unramped')
    syn = os.path.join(ROOT, 'tools', 'norkyst800', 'examples',
                       'synthetic_oblique_tide.nc')
    if not os.path.exists(syn):
        report(name, False, 'example file missing')
        return
    depth = 60.0
    tofmax = 40.0
    rows = jonswap_rows(12, 0.5, 1.1, 3.0, 9.0, depth,
                        dirs=np.radians([-15.0, 0.0, 30.0]), seed=21)
    cur = ('[current data]\n'
           f'filename {syn}\n'
           'time_t0 20250915060000\n'
           'utm_zone 33\n'
           'x_shift 218500.0\n'
           'y_shift 6550500.0\n')
    ramps = ['time_rampup_current 20. 80.'] if ramped else None
    tag = 'ramped' if ramped else 'flat'
    dA = os.path.join(RUNS, f'dispmean_{tag}_mean')
    dB = os.path.join(RUNS, f'dispmean_{tag}_none')
    for d, disp in ((dA, 'mean'), (dB, 'none')):
        # intrinsic: the same component set in both runs (by default the
        # OMEGA column is absolute and the Doppler run solves other k)
        write_input(d, rows, False, 'sharma', tofmax=tofmax, depth=depth,
                    current_omega='intrinsic', ramps=ramps)
        with open(os.path.join(d, 'waveinput.dat'), 'a') as f:
            f.write('\n' + cur + f'dispersion {disp}\n')
    # the Doppler current against time, as the library uses it
    ts = np.linspace(0.0, 130.0, 1301)
    qd = [('dopU', 0, 0, 0, t) for t in ts] + [('dopV', 0, 0, 0, t) for t in ts] \
        + [('meanU', 0, 0, 0, 200.0), ('meanV', 0, 0, 0, 200.0),
           ('ramp', 0, 0, 0, 50.0)]   # area mean after the ramp (slow tide)
    rcA, vd, logA = evaluate(dA, qd)
    if rcA or 'dispersion mean:' not in logA or 'Doppler current table' not in logA:
        report(name, False,
               f'init failed (rc={rcA}) or no report; see runs/dispmean_{tag}_mean/run.log')
        return
    n = len(ts)
    Us, Vs = vd[:n], vd[n:2 * n]
    Um_area, Vm_area, r50 = float(vd[2 * n]), float(vd[2 * n + 1]), float(vd[2 * n + 2])
    m = re.search(r'reference time t = [0-9.]+ s, U = \(([-0-9.e]+), ([-0-9.e]+)\)', logA)
    Uref = (float(m.group(1)), float(m.group(2))) if m else (np.nan, np.nan)
    rng = np.random.default_rng(31)
    pts = [(rng.uniform(-300, 300), rng.uniform(-300, 300),
            rng.uniform(-40, -4), rng.uniform(0, 120)) for _ in range(8)]
    qA, qB = [], []
    for (x, y, z, t) in pts:
        X = ramp_displacement(ts, Us, tofmax, t)
        Y = ramp_displacement(ts, Vs, tofmax, t)
        xs, ys = x - X, y - Y
        qA += [('u', x, y, z, t), ('cu', x, y, z, t), ('v', x, y, z, t),
               ('cv', x, y, z, t), ('w', x, y, z, t)]
        qB += [('u', xs, ys, z, t), ('cu', xs, ys, z, t), ('v', xs, ys, z, t),
               ('cv', xs, ys, z, t), ('w', xs, ys, z, t)]
    rcA, vA, logA = evaluate(dA, qA)
    rcB, vB, logB = evaluate(dB, qB)
    if rcA or rcB:
        report(name, False, f'run failed rc={rcA},{rcB}')
        return
    vA = vA.reshape(len(pts), 5)
    vB = vB.reshape(len(pts), 5)
    wA = np.column_stack([vA[:, 0] - vA[:, 1], vA[:, 2] - vA[:, 3], vA[:, 4]])
    wB = np.column_stack([vB[:, 0] - vB[:, 1], vB[:, 2] - vB[:, 3], vB[:, 4]])
    err = np.abs(wA - wB).max(axis=0) / np.maximum(np.abs(wB).max(axis=0), 1e-12)
    # the Doppler current at the reference time is the unramped boundary
    # mean (fixes k); the ramped one at 50 s is r(50) times it, within the
    # slow tidal variation of the file; the boundary mean is close to the
    # area mean (wave_CurrentMean after the ramp, 200 s) on this nearly
    # uniform field (land in the east)
    i50 = int(np.argmin(abs(ts - 50.0)))
    r_exp = 0.5 if ramped else 1.0
    ok = bool(np.all(err < 1e-7)) and abs(Um_area - Uref[0]) < 0.05 \
        and abs(Vm_area - Uref[1]) < 0.05 and abs(r50 - r_exp) < 1e-12 \
        and abs(Us[i50] - r_exp * Uref[0]) < 0.01 and abs(Vs[i50] - r_exp * Uref[1]) < 0.01
    if ramped:
        ok = ok and Us[0] == 0.0 and Vs[0] == 0.0
    report(name, ok,
           f'U_ref=({Uref[0]:.4f},{Uref[1]:.4f}) area mean ({Um_area:.4f},{Vm_area:.4f}), '
           f'U_dop(0)=({Us[0]:.3f},{Vs[0]:.3f}) U_dop(50)=({Us[i50]:.4f},{Vs[i50]:.4f}) '
           f'ramp(50)={r50:.2f}; wave-part Galilean rel err '
           + ' '.join(f'{f}={e:.1e}' for f, e in zip(('u', 'v', 'w'), err)))


def galilean_ramped():
    """Uniform 'current' ramped by [ramps] time_rampup_current t0 t1 (v3.8.2):
    the wave field equals the no-current field at x - X(t) with X(t) the
    closed-form integral of r(t) U from tofmax, plus r(t) U in the velocity.
    The wave ramp is separate: a time_rampup_wave is given too and must not
    touch the current (checked through wave_CurrentRamp and the velocity)."""
    depth = 60.0
    tofmax = 30.0
    U = (0.8, -0.4)
    t0, t1 = 20.0, 60.0

    def R(t):   # int_0^t r
        if t <= t0:
            return 0.0
        if t >= t1:
            return 0.5 * (t1 - t0) + (t - t1)
        return 0.5 * (t - t0) ** 2 / (t1 - t0)

    def r(t):
        return min(max((t - t0) / (t1 - t0), 0.0), 1.0)

    rows = jonswap_rows(18, 0.45, 1.2, 4.0, 10.0, depth,
                        dirs=np.radians([-20.0, 0.0, 25.0]), seed=3)
    rng = np.random.default_rng(12)
    pts = [(rng.uniform(-100, 100), rng.uniform(-60, 60),
            rng.uniform(-50, -4.5), t) for t in (5.0, 25.0, 41.0, 59.0, 75.0, 110.0)]
    fields = ('eta', 'u', 'v', 'w', 'p')
    qU = [(f, x, y, z, t) for (x, y, z, t) in pts for f in fields] \
        + [('ramp', 0, 0, 0, t) for (_, _, _, t) in pts] \
        + [('cu', 0, 0, -5, t) for (_, _, _, t) in pts]
    q0 = [(f, x - U[0] * (R(t) - R(tofmax)), y - U[1] * (R(t) - R(tofmax)), z, t)
          for (x, y, z, t) in pts for f in fields]
    dU = os.path.join(RUNS, 'gal_ramped_U')
    d0 = os.path.join(RUNS, 'gal_ramped_0')
    ramps = [f'time_rampup_current {t0} {t1}', 'time_rampup_wave 0. 1.']
    write_input(dU, rows, False, 'smit', current=U, current_omega='intrinsic',
                tofmax=tofmax, depth=depth, ramps=ramps)
    write_input(d0, rows, False, 'smit', tofmax=tofmax, depth=depth,
                ramps=['time_rampup_wave 0. 1.'])
    rcU, vU, logU = evaluate(dU, qU)
    rc0, v0, log0 = evaluate(d0, q0)
    if rcU or rc0:
        report('ramped uniform current (Galilean with X(t))', False,
               f'run failed rc={rcU},{rc0}; see runs/gal_ramped_*/run.log')
        return
    nf = len(pts) * len(fields)
    ramp_v = vU[nf:nf + len(pts)]
    cu_v = vU[nf + len(pts):]
    vU = vU[:nf].reshape(len(pts), len(fields))
    v0 = v0.reshape(len(pts), len(fields))
    for i, (_, _, _, t) in enumerate(pts):
        vU[i, 1] -= r(t) * U[0]
        vU[i, 2] -= r(t) * U[1]
    scale = np.maximum(np.abs(v0).max(axis=0), 1e-12)
    err = np.abs(vU - v0).max(axis=0) / scale
    ramp_ok = all(abs(ramp_v[i] - r(t)) < 1e-12 for i, (_, _, _, t) in enumerate(pts))
    cu_ok = all(abs(cu_v[i] - r(t) * U[0]) < 1e-12 for i, (_, _, _, t) in enumerate(pts))
    ok = bool(np.all(err < 1e-10)) and ramp_ok and cu_ok and 'Doppler current table' in logU
    report('ramped uniform current: Galilean shift by X(t) = int r U, current ramp separate from the wave ramp',
           ok, 'max rel err ' + ' '.join(f'{f}={e:.1e}' for f, e in zip(fields, err))
           + f', ramp/current reported ok={ramp_ok}/{cu_ok}')


def lsgrid_jump():
    """Wave ramp with a late start (time_rampup_wave 60 90) on the lsgrid
    path: the kinematics are exactly zero before the start, the stored
    window is not advanced until the start is near and then JUMPED there
    (log line), and the field after the ramp equals the direct evaluation at
    the lattice nodes and stored time levels (the same check as the FFT
    fill test, so the jump must land on the same lattice)."""
    depth = 60.0
    rows = jonswap_rows(40, 0, 0, 4.0, 10.0, depth, dirs=[0.0], seed=7,
                        k_first=True, dk=0.0025)
    lsg = {'bounds': (0.0, 500.0, -5.0, 5.0), 'nx': 128, 'ny': 3,
           'nl': 12, 't0': 0.0, 'dt': 0.5}
    ramps = ['time_rampup_wave 60. 90.']
    dF = os.path.join(RUNS, 'jump_lsgrid')
    dD = os.path.join(RUNS, 'jump_direct')
    write_input(dF, rows, True, 'smit', depth=depth, lsgrid=lsg, ramps=ramps)
    write_input(dD, rows, True, 'smit', depth=depth, ramps=ramps)
    rcF, _, logF = evaluate(dF, [('eta', 0.0, 0.0, 0.0, 0.0)])
    g = re.search(r'(\d+)x(\d+) grid', logF)
    if rcF or not g:
        report('lsgrid window jump to the wave ramp start', False,
               f'FFT path not set up (rc={rcF}); see runs/jump_lsgrid/run.log')
        return
    nfftx = int(g.group(1))
    dx = 2 * np.pi / 0.0025 / nfftx
    nwin = int((lsg['bounds'][1] - lsg['bounds'][0]) / dx)
    xs = [lsg['bounds'][0] + i * dx for i in (0, 7, int(0.4 * nwin), int(0.9 * nwin))]
    # before the start: zero (both paths); the worker calls wave_force_update
    # at 10, 30 and 59.9 s, where the grid must not advance
    q_zero = [('eta', x, 0.0, 0.0, t) for x in xs for t in (10.0, 30.0, 59.9)]
    # after the ramp: stored time levels (lattice times)
    ts = [100.0, 100.5, 101.5]
    nodes = [(x, 0.0, t) for x in xs for t in ts]
    qeta = q_zero + [('eta', x, y, 0.0, t) for (x, y, t) in nodes]
    rcF, etaF, logF = evaluate(dF, qeta)
    rcD, etaD, logD = evaluate(dD, qeta)
    if rcF or rcD:
        report('lsgrid window jump to the wave ramp start', False,
               f'run failed rc={rcF},{rcD}')
        return
    nz = len(q_zero)
    zero_ok = bool(np.all(etaF[:nz] == 0.0)) and bool(np.all(etaD[:nz] == 0.0))
    jumped = 'window jumped' in logF
    n_updates = logF.count('lsGridSpline matrices updated')
    fields = ('u', 'v', 'w')
    q = []
    for (x, y, t), e in zip(nodes, etaD[nz:]):
        for z in (e - 1e-9, -depth + 1e-9):
            q += [(f, x, y, z, t) for f in fields]
    rcF, vF, logF2 = evaluate(dF, q)
    rcD, vD, logD2 = evaluate(dD, q)
    if rcF or rcD:
        report('lsgrid window jump to the wave ramp start', False,
               f'run failed rc={rcF},{rcD}')
        return
    vF = vF.reshape(-1, len(fields))
    vD = vD.reshape(-1, len(fields))
    eF, eD = etaF[nz:], etaD[nz:]
    err_eta = np.abs(eF - eD).max() / np.abs(eD).max()
    err = np.abs(vF - vD).max(axis=0) / np.maximum(np.abs(vD).max(axis=0), 1e-12)
    ok = zero_ok and jumped and err_eta < 1e-9 and bool(np.all(err < 1e-8)) \
        and n_updates <= 6
    report('lsgrid window jump to the wave ramp start (zero before, exact after)', ok,
           f'zero before start={zero_ok}, jumped={jumped}, {n_updates} slice updates '
           f'(200 without the jump), max rel err eta={err_eta:.1e} '
           + ' '.join(f'{f}={e:.1e}' for f, e in zip(fields, err)))


def main():
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        worker(sys.argv[2], sys.argv[3], sys.argv[4])
        return
    if os.path.isdir(RUNS):
        shutil.rmtree(RUNS)
    os.makedirs(RUNS)
    print(f'library: {lib_path()}')
    galilean('sharma', 'sharma')
    galilean('smit', 'smit')
    absolute_omega()
    blocking()
    fft_vs_direct(False)
    fft_vs_direct(True)
    eps_scaling()
    api_report()
    dispersion_mean(False)
    dispersion_mean(True)
    galilean_ramped()
    lsgrid_jump()
    n = len(PASS)
    print(f'\n{sum(PASS)} of {n} checks passed')
    sys.exit(0 if all(PASS) else 1)


if __name__ == '__main__':
    main()
