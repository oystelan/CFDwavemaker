#!/usr/bin/env python3
"""Still water level as the datum of every wave type (v3.8.4).

The keyword 'swl' under [general input data] places the calm surface at
z = swl in the solver frame. Every exported quantity must then be the
swl = 0 result shifted: the elevation by swl, the velocities and the two
pressures evaluated at z + swl, the bed at swl - depth. The dynamic
pressure is p_total + rho g (z - swl), the non-hydrostatic pressure is
p_total - rho g (eta - z), both independent of the datum.

Checks (each wave type run twice, swl = 0 and swl = S, fresh process each):
  1  irregular, direct Sharma & Dean path, short-crested, second order
  2  irregular, direct Smit sigma path
  3  irregular + lsgrid on an equal-dk lattice (sigma-FFT fill) with the
     stored pressure field (wave_nhPres from the grid); the FFT fill used
     to be refused for swl != 0
  4  regular, Stokes 5th
  5  regular, Fenton stream function
  6  swd (direct)
  7  ramp: the still water level is not ramped (mid-ramp, and before the
     ramp start where the wave part is served as exactly zero)
  8  wave_Seabed / wave_SeabedRaw at swl - depth
  9  GitHub issue #6: dynamic pressure of a regular wave of vanishing
     steepness equals linear theory at mid depth, Stokes and stream, at
     both datums (it was 0 before 3.8.4)

Run from anywhere:  python3 run_test.py      (writes runs/ next to this file)
"""
import ctypes
import glob
import json
import os
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, 'runs')
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
G = 9.81
RHO = 1000.0
S = 7.3            # the datum shift tested [m]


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


# ----------------------------------------------------------------- inputs

def solve_k(om, h):
    k = om * om / G
    for _ in range(200):
        k = om * om / (G * np.tanh(k * h))
    return k


def jonswap_rows(n, om0, om1, hs, tp, depth, dirs, seed, k_first=False,
                 dk=None):
    rng = np.random.default_rng(seed)
    if k_first:
        k = (np.arange(n) + 5) * dk
        om = np.sqrt(G * k * np.tanh(k * depth))
    else:
        om = np.linspace(om0, om1, n)
        k = solve_k(om, depth)
    omp = 2 * np.pi / tp
    Sp = om ** -5 * np.exp(-1.25 * (omp / om) ** 4)
    a = np.sqrt(Sp)
    a *= (hs / 4.0) / np.sqrt(np.sum(a ** 2 / 2))
    ph = rng.uniform(0, 2 * np.pi, n)
    th = np.array([dirs[i % len(dirs)] for i in range(n)])
    return [(om[i], k[i], a[i], ph[i], th[i]) for i in range(n)]


def general(depth, swl, extra=()):
    return ['[general input data]', f'depth {depth}', 'mtheta 0.0',
            f'gravity {G}', f'rho {RHO}', f'swl {swl}', *extra, '']


def write(path, lines):
    os.makedirs(path, exist_ok=True)
    with open(os.path.join(path, 'waveinput.dat'), 'w') as f:
        f.write('\n'.join(lines) + '\n')


def input_irregular(path, rows, k_first, theory, depth, swl, lsgrid=None,
                    ramps=None):
    lines = ['@v301', '[wave type]', 'irregular', ''] + general(depth, swl)
    lines += ['[wave reference point]', 'time 0.0', 'x 0.0', 'y 0.0', '',
              '[wave input irregular]', f'equal_dk {1 if k_first else 0}',
              f'vertical_theory {theory}', 'kinematics_surf_extrap 2',
              f'nfreq {len(rows)}', 'ndir 0',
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
                  f"dt {lsgrid['dt']}", 'store_pressure 1']
    if ramps:
        lines += ['', '[ramps]'] + list(ramps)
    write(path, lines)


def input_regular(path, theory, depth, swl, wave_length, wave_height,
                  order=12):
    lines = ['@v301', '[wave type]', 'regular', ''] + general(depth, swl)
    lines += ['[wave input regular]', f'theory_type {theory}',
              f'wave_length {wave_length}', f'wave_height {wave_height}']
    if theory == 'stream':
        lines.append(f'wave_order {order}')
    write(path, lines)


def input_swd(path, depth, swl):
    src = os.path.join(ROOT, 'tests', 't003_stokes5th_validation',
                       'raschii_test.swd')
    os.makedirs(path, exist_ok=True)
    shutil.copyfile(src, os.path.join(path, 'raschii_test.swd'))
    lines = ['@v301', '[wave type]', 'swd', ''] + general(depth, swl)
    lines += ['[wave input swd]', 'swdfile raschii_test.swd']
    write(path, lines)


# ----------------------------------------------------------------- runner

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
               'wave_nhPres'):
        f = getattr(lib, fn)
        f.restype = ctypes.c_double
        f.argtypes = [ctypes.c_double] * 4
    lib.wave_SurfElev.restype = ctypes.c_double
    lib.wave_SurfElev.argtypes = [ctypes.c_double] * 3
    for fn in ('wave_Seabed', 'wave_SeabedRaw'):
        f = getattr(lib, fn)
        f.restype = ctypes.c_double
        f.argtypes = [ctypes.c_double] * 2
    lib.wave_force_update.argtypes = [ctypes.c_double]
    if lib.wave_Initialize() != 0:
        sys.exit(3)
    with open(qf) as f:
        queries = json.load(f)
    out = [None] * len(queries)
    t_last = None
    # lsgrid mode stores two time levels at a time and only moves forward:
    # evaluate in time order (a no-op for the direct path)
    order = sorted(range(len(queries)), key=lambda i: queries[i][4])
    for idx in order:
        fn, x, y, z, t = queries[idx]
        if fn in ('bed', 'bedraw'):
            out[idx] = (lib.wave_Seabed if fn == 'bed'
                        else lib.wave_SeabedRaw)(x, y)
            continue
        if t != t_last:
            lib.wave_force_update(t)
            t_last = t
        if fn == 'eta':
            out[idx] = lib.wave_SurfElev(x, y, t)
        else:
            name = {'u': 'wave_VeloX', 'v': 'wave_VeloY', 'w': 'wave_VeloZ',
                    'p': 'wave_DynPres', 'pnh': 'wave_nhPres'}[fn]
            out[idx] = getattr(lib, name)(x, y, z, t)
    with open(rf, 'w') as f:
        json.dump(out, f)
    sys.stdout.flush()
    os._exit(0)   # skip the library's static destructors


# ----------------------------------------------------------------- cases

PASS = []
FIELDS = ('eta', 'u', 'v', 'w', 'p', 'pnh')


def report(name, ok, detail=''):
    PASS.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f'  ({detail})' if detail else ''))


def shift_check(name, make_input, pts, tol, tol_lsgrid=None):
    """make_input(path, swl) writes the case. pts: (x, y, z, t) with z in
    the swl = 0 frame. The swl = S run is queried at z + S."""
    d0 = os.path.join(RUNS, name.replace(' ', '_') + '_swl0')
    dS = os.path.join(RUNS, name.replace(' ', '_') + '_swlS')
    make_input(d0, 0.0)
    make_input(dS, S)
    q0 = [(f, x, y, z, t) for (x, y, z, t) in pts for f in FIELDS]
    qS = [(f, x, y, z + S, t) for (x, y, z, t) in pts for f in FIELDS]
    rc0, v0, log0 = evaluate(d0, q0)
    rcS, vS, logS = evaluate(dS, qS)
    if rc0 or rcS:
        report(name, False, f'run failed rc={rc0},{rcS}; see {d0}/run.log')
        return None, None
    v0 = v0.reshape(len(pts), len(FIELDS))
    vS = vS.reshape(len(pts), len(FIELDS))
    vS[:, 0] -= S
    scale = np.maximum(np.abs(v0).max(axis=0), 1e-12)
    err = np.abs(vS - v0).max(axis=0) / scale
    nz = np.abs(v0).max(axis=0) > 1e-12
    ok = bool(np.all(err[nz] < tol)) and bool(np.any(nz[[1, 4, 5]]))
    report(name, ok, 'max rel err ' + ' '.join(
        f'{f}={e:.1e}' for f, e in zip(FIELDS, err)))
    return v0, vS


def irregular_direct(theory):
    depth = 60.0
    rows = jonswap_rows(18, 0.45, 1.2, 4.0, 10.0, depth,
                        dirs=np.radians([-20.0, 0.0, 25.0]), seed=3)
    rng = np.random.default_rng(11)
    pts = [(rng.uniform(-100, 100), rng.uniform(-60, 60),
            rng.uniform(-50, -4.5), rng.uniform(0, 80)) for _ in range(10)]
    shift_check(f'irregular direct {theory}',
                lambda p, swl: input_irregular(p, rows, False, theory, depth, swl),
                pts, 1e-10)


def irregular_lsgrid():
    depth = 60.0
    rows = jonswap_rows(40, 0, 0, 4.0, 10.0, depth, dirs=[0.0], seed=7,
                        k_first=True, dk=0.0025)
    lsg = {'bounds': (0.0, 500.0, -5.0, 5.0), 'nx': 128, 'ny': 3,
           'nl': 12, 't0': 0.0, 'dt': 0.5}
    rng = np.random.default_rng(5)
    pts = [(rng.uniform(10, 490), 0.0, rng.uniform(-55, -3.0),
            rng.uniform(0.0, 1.4)) for _ in range(10)]
    v0, vS = shift_check(
        'irregular lsgrid sigma-FFT with stored pressure',
        lambda p, swl: input_irregular(p, rows, True, 'smit', depth, swl,
                                       lsgrid=lsg),
        pts, 1e-8)
    if v0 is None:
        return
    # the FFT fill must have been used in both runs (it was refused for
    # swl != 0 before 3.8.4)
    used = []
    for tag in ('_swl0', '_swlS'):
        d = os.path.join(RUNS, 'irregular_lsgrid_sigma-FFT_with_stored_pressure' + tag)
        with open(os.path.join(d, 'run.log')) as f:
            used.append('FFT' in f.read())
    report('sigma-FFT fill used at swl = 0 and swl = S', all(used),
           f'swl0={used[0]} swlS={used[1]}')


def regular(theory):
    depth = 1.2
    rng = np.random.default_rng(2)
    pts = [(rng.uniform(-2, 2), rng.uniform(-1, 1), rng.uniform(-1.1, -0.05),
            rng.uniform(0, 4)) for _ in range(10)]
    shift_check(f'regular {theory}',
                lambda p, swl: input_regular(p, theory, depth, swl, 1.5668, 0.03),
                pts, 1e-10)


def swd_direct():
    depth = 1.2
    rng = np.random.default_rng(4)
    pts = [(rng.uniform(-2, 2), 0.0, rng.uniform(-1.1, -0.05),
            rng.uniform(0, 4)) for _ in range(10)]
    shift_check('swd direct',
                lambda p, swl: input_swd(p, depth, swl),
                pts, 1e-10)


def ramp_datum():
    """swl + ramp * (eta - swl): mid-ramp the wave part is scaled, the
    datum is not; before the ramp start the surface rests at swl."""
    depth = 60.0
    rows = jonswap_rows(12, 0.5, 1.1, 4.0, 10.0, depth, dirs=[0.0], seed=9)
    ramps = ['time_rampup 10.0 30.0']
    pts = [(12.0, 0.0, -10.0, t) for t in (5.0, 20.0, 50.0)]
    d0 = os.path.join(RUNS, 'ramp_swl0')
    dS = os.path.join(RUNS, 'ramp_swlS')
    input_irregular(d0, rows, False, 'sharma', depth, 0.0, ramps=ramps)
    input_irregular(dS, rows, False, 'sharma', depth, S, ramps=ramps)
    q0 = [(f, x, y, z, t) for (x, y, z, t) in pts for f in ('eta', 'u', 'p')]
    qS = [(f, x, y, z + S, t) for (x, y, z, t) in pts for f in ('eta', 'u', 'p')]
    rc0, v0, _ = evaluate(d0, q0)
    rcS, vS, _ = evaluate(dS, qS)
    if rc0 or rcS:
        report('ramp leaves the datum alone', False, f'run failed rc={rc0},{rcS}')
        return
    v0 = v0.reshape(3, 3)
    vS = vS.reshape(3, 3)
    e_before = abs(vS[0, 0] - S) + abs(v0[0, 0]) + abs(vS[0, 1]) + abs(vS[0, 2])
    e_mid = abs((vS[1, 0] - S) - v0[1, 0]) + abs(vS[1, 1] - v0[1, 1])
    e_after = abs((vS[2, 0] - S) - v0[2, 0]) + abs(vS[2, 2] - v0[2, 2])
    nonzero = abs(v0[1, 0]) > 1e-3 and abs(v0[2, 0]) > 1e-3
    ok = e_before < 1e-12 and e_mid < 1e-10 and e_after < 1e-10 and nonzero
    report('ramp leaves the datum alone (before start, mid-ramp, after)', ok,
           f'eta before start {vS[0, 0]:.3f} (S={S}), errs {e_before:.1e} '
           f'{e_mid:.1e} {e_after:.1e}')


def seabed_datum():
    depth = 60.0
    rows = jonswap_rows(6, 0.5, 1.1, 1.0, 10.0, depth, dirs=[0.0], seed=1)
    d = os.path.join(RUNS, 'seabed_swlS')
    input_irregular(d, rows, False, 'sharma', depth, S)
    rc, v, _ = evaluate(d, [('bed', 3.0, 1.0, 0.0, 0.0),
                            ('bedraw', 3.0, 1.0, 0.0, 0.0)])
    ok = rc == 0 and abs(v[0] - (S - depth)) < 1e-12 and abs(v[1] - (S - depth)) < 1e-12
    report('wave_Seabed and wave_SeabedRaw at swl - depth', ok,
           f'{v[0] if rc == 0 else None} vs {S - depth}')


def issue6():
    """Linear limit of the regular-wave dynamic pressure: depth 1, k = 1,
    a = 1e-5. At mid depth p = rho g a cosh(0.5)/cosh(1) cos(x), crest at
    x = 0, trough at x = pi (the numbers of the issue report)."""
    depth, a = 1.0, 1e-5
    p_lin = RHO * G * a * np.cosh(0.5) / np.cosh(1.0)
    for theory in ('stokes', 'stream'):
        for swl in (0.0, S):
            d = os.path.join(RUNS, f'issue6_{theory}_swl{swl:g}')
            input_regular(d, theory, depth, swl, 2 * np.pi, 2 * a)
            q = [('eta', 0.0, 0.0, 0.0, 0.0), ('p', 0.0, 0.0, -0.5 + swl, 0.0),
                 ('eta', np.pi, 0.0, 0.0, 0.0), ('p', np.pi, 0.0, -0.5 + swl, 0.0),
                 ('pnh', 0.0, 0.0, -0.5 + swl, 0.0)]
            rc, v, _ = evaluate(d, q)
            if rc:
                report(f'issue 6, {theory}, swl={swl:g}', False, 'run failed')
                continue
            e_eta = max(abs(v[0] - swl - a), abs(v[2] - swl + a)) / a
            e_p = max(abs(v[1] - p_lin), abs(v[3] + p_lin)) / p_lin
            # p_nh = p_dyn - rho g (eta - swl) at the crest
            e_nh = abs(v[4] - (v[1] - RHO * G * (v[0] - swl))) / p_lin
            ok = e_eta < 1e-3 and e_p < 1e-3 and e_nh < 1e-8
            report(f'issue 6: {theory} dynamic pressure at mid depth, swl={swl:g}',
                   ok, f'crest {v[1]:.7f} trough {v[3]:.7f} linear {p_lin:.7f}, '
                   f'rel errs eta={e_eta:.1e} p={e_p:.1e} pnh={e_nh:.1e}')


def main():
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        worker(*sys.argv[2:5])
        return
    if os.path.isdir(RUNS):
        shutil.rmtree(RUNS)
    os.makedirs(RUNS)
    print(f'library: {lib_path()}')
    irregular_direct('sharma')
    irregular_direct('smit')
    irregular_lsgrid()
    regular('stokes')
    regular('stream')
    swd_direct()
    ramp_datum()
    seabed_datum()
    issue6()
    n = len(PASS)
    print(f'\n{sum(PASS)}/{n} checks passed')
    sys.exit(0 if all(PASS) else 1)


if __name__ == '__main__':
    main()
