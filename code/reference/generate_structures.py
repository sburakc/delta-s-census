"""Generates the 120 structures of the census with a fixed random seed and solves their reference S.

No finite element result is used. Candidates are rejected only before any finite element run and only for these
reasons: no resonance found, loaded Q outside 10-200, or a difference above 5e-4 between two settings of the reference.

Usage:
  python generate_structures.py P               -> structures_P.json, reference_P.json (30 structures each)
  python generate_structures.py K --geometry-only   draws the geometries and frequencies without solving
                                                     (reproduces P, K and D exactly; R needs the resonance search)
Output in the current folder; compare with data/census/structures.json and reference_S.csv.
Reference settings: P, K, R: Nb = 16, M = (2000, 4000, 8000) extrapolated; second setting Nb = 12, M = (1000, 2000, 4000).
D: M1 = (400, 800, 1600) extrapolated; second setting (200, 400, 800).
"""
import os
os.environ.update(OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
import json
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np                                    # noqa: E402
from scipy.optimize import minimize_scalar, brentq    # noqa: E402
import aperture_ie as ie                              # noqa: E402
import mode_matching as mm                            # noqa: E402

FAM = sys.argv[1]; GEOMETRY_ONLY = '--geometry-only' in sys.argv
r = np.random.default_rng([20261227, 'PKRD'.index(FAM)])
u = lambda a, b: round(float(r.uniform(a, b)), 3)
EDGE = .03; SELF_CONV = 5e-4


def window(w1, w2, h1, h2):
    w = u(w1, w2); h = u(h1, h2); y = u(EDGE, 1 - EDGE - w); z = u(EDGE, .45 - EDGE - h); return [y, round(y + w, 3), z, round(z + h, 3)]


def resonance(d):
    """resonance k_r, half-power points k_a, k_b and peak transmission (units of pi/a)"""
    s = lambda k, Nb, M: abs(ie.solve(d, k * np.pi, Nb, M)[1, 0]); ks = np.linspace(1.2, 1.85, 53); v = np.array([s(k, 8, 300) for k in ks]); i = int(np.argmax(v))
    if i in (0, len(ks) - 1): return None
    m = minimize_scalar(lambda k: -s(k, 10, 1000), bounds=(ks[i - 1], ks[i + 1]), method='bounded', options=dict(xatol=1e-6)); kr = m.x; T = -m.fun; g = lambda k: s(k, 10, 1000)**2 - T * T / 2
    try: ka = brentq(g, kr - .1, kr, xtol=1e-6); kb = brentq(g, kr, kr + .1, xtol=1e-6)
    except ValueError: return None
    return kr, ka, kb, T


cplx = lambda S: [[float(c.real), float(c.imag)] for c in np.asarray(S).ravel()]
maxdiff = lambda a, b: float(np.abs(np.asarray(a) - np.asarray(b)).max())
n = 0; Y = []; B = {}; rejected = []
while len(Y) < 30:
    n += 1; e = {}
    if FAM == 'P': d = dict(family='P', window=window(.2, .8, .08, .38), L=1.); kk = u(1.2, 1.8)
    elif FAM == 'K': d = dict(family='K', window=window(.2, .8, .08, .38), thickness=u(.03, .25), L=1.); kk = u(1.2, 1.8)
    elif FAM == 'D':
        h = u(.1, .25); z1 = 0. if r.random() < .5 else u(.05, .15); d = dict(family='D', L=1.4, length=u(.2, .6), z1=z1, z2=round(z1 + h, 3), eps_r=u(2., 12.)); kk = u(1.2, 1.8)
    else:
        if GEOMETRY_ONLY: sys.exit('family R needs the resonance search; run without --geometry-only')
        d = dict(family='R', windows=[window(.25, .6, .2, .36), window(.25, .6, .2, .36)], thickness=0 if r.random() < .5 else u(.03, .12), spacing=u(.6, 1.), L=1.); q = resonance(d)
        if q is None: rejected.append([n, 'no resonance found']); continue
        kr, ka, kb, T = q; bw = kb - ka; Q = kr / bw
        if not 10 <= Q <= 200: rejected.append([n, f'Q outside 10-200: Q={Q:.0f}']); continue
        point = ('resonance', 'upper_half_power', 'three_bandwidths_off')[len(Y) % 3]; kk = float({'resonance': kr, 'upper_half_power': kb, 'three_bandwidths_off': kr - 3 * bw if kr - 3 * bw > 1.15 else kr + 3 * bw}[point]); e = dict(frequency_point=point, k_r=float(kr), Q=float(Q), peak_transmission=float(T))
        if not 1.15 <= kk <= 1.9: rejected.append([n, 'frequency outside the range']); continue
    name = f'{FAM}{len(Y) + 1:02d}'
    if GEOMETRY_ONLY:
        Y.append(dict(id=name, geometry=d, k0a_over_pi=kk, **e)); continue
    k0 = kk * np.pi; t0 = time.time()
    if FAM == 'D': S, _, _ = mm.solve_extrapolated(d, k0, (400, 800, 1600)); S2, _, _ = mm.solve_extrapolated(d, k0, (200, 400, 800))
    else: S, _ = ie.solve_extrapolated(d, k0, 16, (2000, 4000, 8000)); S2, _ = ie.solve_extrapolated(d, k0, 12, (1000, 2000, 4000))
    sc = maxdiff(S, S2); unit = float(np.abs(S.conj().T @ S - np.eye(2)).max())
    if sc > SELF_CONV: rejected.append([n, f'self-convergence={sc:.1e}']); continue
    Y.append(dict(id=name, geometry=d, k0a_over_pi=kk, **e)); B[name] = dict(S=cplx(S), self_convergence=sc, unitarity_error=unit, time_s=round(time.time() - t0, 1))
    json.dump(dict(structures=Y, rejected=rejected, candidates=n), open(f'structures_{FAM}.json', 'w'), indent=1); json.dump(B, open(f'reference_{FAM}.json', 'w'), indent=1)
json.dump(dict(structures=Y, rejected=rejected, candidates=n), open(f'structures_{FAM}.json', 'w'), indent=1)
print(FAM, 'candidates', n, 'rejected', len(rejected), *(() if GEOMETRY_ONLY else ('largest self-convergence %.1e' % max(b['self_convergence'] for b in B.values()), 'unitarity %.1e' % max(b['unitarity_error'] for b in B.values()))))
