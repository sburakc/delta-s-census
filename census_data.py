"""Shared loaders and stopping rules for the census of 720 adaptive finite element runs.

Only numpy and the Python standard library are used. All quantities follow Eq. (1) of the article:
    dS_j = max_mn |S_mn,j - S_mn,j-1|   (defined from the second pass on)
    E_j  = max_mn |S_mn,j - S_mn,ref|
Pass indices are zero-based in the code (index 0 = initial mesh = pass 1 of the article).
"""
import csv
import gzip
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'data')
T0 = 0.02                                    # primary tolerance of the protocol
S_COLUMNS = ['S11_re', 'S11_im', 'S12_re', 'S12_im', 'S21_re', 'S21_im', 'S22_re', 'S22_im']
# the six configurations of Table I: key -> (order, growth, initial mesh)
CONFIGS = {'p1': (1, 1.3, 'regular'), 'p2': (2, 1.3, 'regular'), 'p3': (3, 1.3, 'regular'),
           'p2_fine': (2, 1.3, 'fine'), 'g1.15': (2, 1.15, 'regular'), 'g1.60': (2, 1.6, 'regular')}
FAMILIES = {'P': 'thin window', 'K': 'thick window', 'R': 'resonator', 'D': 'dielectric block'}


def c(g):
    """calibrated divisor, Eq. (3): c(g) = (4/3)/(g^(2/3) - 1)"""
    return (4 / 3) / (g ** (2 / 3) - 1)


def q_star(g):
    """smallest mean rate for which the rule is correct, Eq. (6)"""
    return float(np.log(1 + 3 / c(g)) / (3 * np.log(g)))


def read_csv(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


def load_json(path):
    if path.endswith('.gz'):
        with gzip.open(path, 'rt') as f:
            return json.load(f)
    with open(path) as f:
        return json.load(f)


def load_jsonl(path):
    with open(path) as f:
        return [json.loads(line) for line in f if line.strip()]


def complex_S(values):
    """[[re, im] x 4] or 8 floats -> complex array of S11, S12, S21, S22"""
    v = np.asarray(values, float).reshape(-1, 2)
    return v[:, 0] + 1j * v[:, 1]


def reference_S(path=os.path.join(DATA, 'census', 'reference_S.csv')):
    return {r['structure_id']: complex_S([float(r[k]) for k in S_COLUMNS]) for r in read_csv(path)}


def structures():
    """id -> structure record (geometry, k0a_over_pi, and for resonators frequency_point, k_r, Q)"""
    S = load_json(os.path.join(DATA, 'census', 'structures.json'))
    return {s['id']: s for fam in S.values() for s in fam['structures']}


def make_run(N, nd, S, ref, **extra):
    """run record: element counts N, unknowns nd, true error E, step dS (dS[0] = nan)"""
    S = np.asarray(S)
    run = dict(N=np.asarray(N, float), nd=np.asarray(nd, float), S=S,
               E=np.abs(S - ref).max(axis=1),
               d=np.r_[np.nan, np.abs(np.diff(S, axis=0)).max(axis=1)])
    run.update(extra)
    return run


def load_census(prefix=''):
    """runs[(structure_id, config_key)] for the census ('' ), the three faulty records ('faulty_')
    or the resonator extension ('resonator_extension_'). Config key as in CONFIGS."""
    ref = reference_S()
    key_of = {v: k for k, v in CONFIGS.items()}
    rows = {}
    for r in read_csv(os.path.join(DATA, 'census', prefix + 'passes.csv')):
        k = (r['structure_id'], key_of[(int(r['order']), float(r['growth']), r['initial_mesh'])])
        rows.setdefault(k, []).append(r)
    info = {}
    for r in read_csv(os.path.join(DATA, 'census', prefix + 'runs.csv')):
        info[(r['structure_id'], key_of[(int(r['order']), float(r['growth']), r['initial_mesh'])])] = r
    runs = {}
    for k, R in rows.items():
        R.sort(key=lambda r: int(r['pass']))
        S = [complex_S([float(r[c_]) for c_ in S_COLUMNS]) for r in R]
        runs[k] = make_run([int(r['elements']) for r in R], [int(r['unknowns']) for r in R], S, ref[k[0]],
                           t=np.array([float(r['elapsed_s']) for r in R]), ts=np.array([float(r['solve_time_s']) for r in R]),
                           total_time=float(info[k]['time_s']), budget=int(info[k]['unknown_budget']), g=CONFIGS[k[1]][1])
    return runs


def select(runs, cfg, families='PKRD'):
    return {a: k for (a, cf), k in runs.items() if cf == cfg and a[0] in families}


# ------------------------------------------------------------------ stopping rules
def stop(run, tol, n):
    """first pass index j >= n with dS < tol in the n consecutive passes j-n+1..j (None if never)"""
    d = run['d']
    for j in range(n, len(d)):
        if (d[j - n + 1:j + 1] < tol).all():
            return j
    return None


def stop_min_passes(run, tol, n, m):
    """as stop(), but at least m solved meshes (initial mesh included)"""
    d = run['d']
    for j in range(max(n, m - 1), len(d)):
        if (d[j - n + 1:j + 1] < tol).all():
            return j
    return None


def stop_factor_two(run, tol):
    """stricter rule of the protocol: dS_j < T and 2 max(last three dS)/(g_meas^(2/3) - 1) < T,
    g_meas = (N_j/N_{j-3})^(1/3)"""
    d, N = run['d'], run['N']
    for j in range(3, len(d)):
        g = (N[j] / N[j - 3]) ** (1 / 3)
        if d[j] < tol and 2 * d[j - 2:j + 1].max() / (g ** (2 / 3) - 1) < tol:
            return j
    return None


def count(runs, stop_fn, T=T0):
    """(false stops, stopped runs, all runs, {id: stop index})"""
    J = {a: stop_fn(k) for a, k in runs.items()}
    J = {a: j for a, j in J.items() if j is not None}
    return sum(runs[a]['E'][j] > T for a, j in J.items()), len(J), len(runs), J


def upper95(x, n):
    """one-sided 95 % Clopper-Pearson upper bound"""
    from scipy.stats import beta
    return 1.0 if x >= n else float(beta.ppf(0.95, x + 1, n - x))


def rate(run, Emin=2e-3):
    """measured rate q: slope of ln E against ln N in the second half of the run, passes with E > Emin (at least 4)"""
    n = len(run['N'])
    ii = [j for j in range(n // 2, n) if run['E'][j] > Emin]
    if len(ii) < 4:
        return None, ii
    return float(-np.polyfit(np.log(run['N'][ii]), np.log(run['E'][ii]), 1)[0]), ii


def error_bar(run, g, j):
    """U_j = c(g) max(dS_{j-2}, dS_{j-1}, dS_j), Eq. (7)"""
    return c(g) * run['d'][j - 2:j + 1].max()
