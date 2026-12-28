"""Adaptive vector finite element solution of the census structures (NGSolve 6.2.2608).

Rectangular waveguide: a = 1 along y, b = 0.45 along z, propagation along x, TE10 mode E_z = sin(pi y).
Families: P window in a sheet of zero thickness, K window in a thick wall, R resonator of two windows,
D dielectric block of full width and partial height.
Elements: order 1 -> HCurl(order=0) (6 unknowns per tetrahedron), orders 2 and 3 -> HCurl(order=p, type1=True)
(Nedelec elements of the first kind, 20 and 45 unknowns). full=True -> HCurl(order=p) (used for the hp check).
Adaptation: the elements with the largest indicators are bisected; their number is adjusted in each pass until
the number of elements grows by the ratio g ('fixed_growth' marking).
Indicator 'full': jumps of the tangential magnetic field and of the normal electric flux on interior faces,
plus the residual of the port condition (and of a PMC symmetry plane if present).
The sparse direct factorization of NGSolve is used, one thread.

Units: lengths in units of a, k0 in units of 1/a. Geometry dictionaries as in data/census/structures.json.
"""
import os
os.environ.update(OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
import gc
import sys
import tempfile
import time

import numpy as np
from ngsolve import *            # noqa: F401,F403  (x, y, z, CF, HCurl, ... are used below)
from netgen.occ import *         # noqa: F401,F403
import ngsolve

ngsolve.ngsglobals.msg_level = 0
SetNumThreads(1)
A_ = 1.
B_ = .45


def peak_memory_gb():
    """peak resident memory of this process in GB (macOS reports bytes, Linux kilobytes; psutil on Windows)"""
    try:
        import resource
        r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return r / 2**30 if sys.platform == 'darwin' else r / 2**20
    except ImportError:
        import psutil
        return psutil.Process().memory_info().peak_wset / 2**30


# ---------------------------------------------------------------- geometry
def port_planes(d):
    """port planes (x1, x2) and the singular edge segments [(P0, P1), ...]"""
    a = d['family']; L = d['L']; K = []

    def frame(x, w):
        u1, u2, v1, v2 = w; return [((x, u1, v1), (x, u2, v1)), ((x, u2, v1), (x, u2, v2)), ((x, u2, v2), (x, u1, v2)), ((x, u1, v2), (x, u1, v1))]
    if a == 'P': X = (-L, L); K = frame(0., d['window'])
    elif a == 'K': t = d['thickness']; X = (-t / 2 - L, t / 2 + L); K = frame(-t / 2, d['window']) + frame(t / 2, d['window'])
    elif a == 'R':
        t = d['thickness']; s = d['spacing']; xs = [-s / 2 - t, -s / 2, s / 2, s / 2 + t] if t > 0 else [-s / 2, s / 2]; X = (xs[0] - L, xs[-1] + L)
        if t > 0: K = frame(xs[0], d['windows'][0]) + frame(xs[1], d['windows'][0]) + frame(xs[2], d['windows'][1]) + frame(xs[3], d['windows'][1])
        else: K = frame(xs[0], d['windows'][0]) + frame(xs[1], d['windows'][1])
    elif a == 'D':
        l = d['length']; z1, z2 = d.get('z1', 0.), d['z2']; X = (-l / 2 - L, l / 2 + L)
        for xx in (-l / 2, l / 2):
            K.append(((xx, 0, z2), (xx, 1, z2)))
            if z1 > 1e-9: K.append(((xx, 0, z1), (xx, 1, z1)))
    return X, K


def geometry(d, hp=False):
    a = d['family']; (x1, x2), K = port_planes(d); eps = 1.; full = Box((x1, 0, 0), (x2, A_, B_)); sheets = []   # sheets: (x, window) of zero thickness
    tunnel = lambda xa, xb, w: Box((xa, w[0], w[2]), (xb, w[1], w[3]))
    if a == 'P': sheets = [(0., d['window'])]
    if a == 'R' and d['thickness'] == 0: sheets = [(-d['spacing'] / 2, d['windows'][0]), (d['spacing'] / 2, d['windows'][1])]
    if sheets:
        xs = [x1] + [p[0] for p in sheets] + [x2]; S = [Box((xs[i], 0, 0), (xs[i + 1], A_, B_)) for i in range(len(xs) - 1)]
        dt = min(.12, *[.45 * (xs[i + 1] - xs[i]) for i in range(len(xs) - 1)])
        S += [tunnel(xp - dt, xp + dt, w) for xp, w in sheets]; G = Glue(S)
    elif a == 'K':
        t = d['thickness']; G = full - (Box((-t / 2, 0, 0), (t / 2, A_, B_)) - tunnel(-t / 2 - 1, t / 2 + 1, d['window']))
    elif a == 'R':
        t = d['thickness']; s = d['spacing']; G = full
        for xa, w in ((-s / 2 - t, d['windows'][0]), (s / 2, d['windows'][1])): G = G - (Box((xa, 0, 0), (xa + t, A_, B_)) - tunnel(xa - 1, xa + t + 1, w))
    elif a == 'D':
        l = d['length']; D = Box((-l / 2, 0, d.get('z1', 0.)), (l / 2, A_, d['z2'])); C = full - D; C.mat('h'); D.mat('d'); G = Glue([C, D]); eps = d['eps_r']
    if a != 'D':
        for s_ in G.solids: s_.mat('h')
    for f in G.faces:
        c = f.center; f.name = 'ic'
        if abs(c.x - x1) < 1e-7: f.name = 'p1'
        elif abs(c.x - x2) < 1e-7: f.name = 'p2'
        elif min(abs(c.y), abs(c.y - A_), abs(c.z), abs(c.z - B_)) < 1e-7: f.name = 'm'
        elif a in ('K',) or (a == 'R' and d['thickness'] > 0): f.name = 'm'
        else:
            for xp, w in sheets:
                if abs(c.x - xp) < 1e-7 and f.mass > 1e-12:
                    # plane of a sheet: the face is open only if it is exactly the window (correction of 27 Dec 2026; the old test
                    # also counted the metal frame as open when the window covered more than half of the cross section)
                    f.name = 'ic' if (abs(c.y - (w[0] + w[1]) / 2) < 1e-7 and abs(c.z - (w[2] + w[3]) / 2) < 1e-7 and abs(f.mass - (w[1] - w[0]) * (w[3] - w[2])) < 1e-7) else 'm'
    if hp and a in ('K', 'R') and d['thickness'] > 0:
        # hp refinement cannot handle an element that touches two separate singular edges (zero-volume tetrahedron).
        # Mesh size t/2.5 on the walls of the window tunnel.
        for f in G.faces:
            c = f.center
            if f.name == 'm' and min(abs(c.y), abs(c.y - A_), abs(c.z), abs(c.z - B_)) > 1e-7:
                xs_ = [v.p.x for v in f.vertices]
                if max(xs_) - min(xs_) > 1e-9: f.maxh = d['thickness'] / 2.5
    if hp:
        def dist(P, seg):
            P = np.array(P); a_ = np.array(seg[0]); b_ = np.array(seg[1]); t = np.clip(np.dot(P - a_, b_ - a_) / np.dot(b_ - a_, b_ - a_), 0, 1); return np.linalg.norm(P - a_ - t * (b_ - a_))
        for e in G.edges:
            c = e.center; P = (c.x, c.y, c.z); e0, e1 = e.start, e.end
            for seg in K:
                if dist(P, seg) < 1e-7 and dist((e0.x, e0.y, e0.z), seg) < 1e-7 and dist((e1.x, e1.y, e1.z), seg) < 1e-7: e.hpref = 1
        for v in G.vertices:
            P = (v.p.x, v.p.y, v.p.z)
            if any(min(np.linalg.norm(np.array(P) - np.array(s[0])), np.linalg.norm(np.array(P) - np.array(s[1]))) < 1e-7 for s in K): v.hpref = 1
    return OCCGeometry(G), eps, (x1, x2), K


def initial_mesh(d, maxh, hp=False, grading=.6):
    G, eps, X, K = geometry(d, hp); m = Mesh(G.GenerateMesh(maxh=maxh, grading=grading))
    if not hp:   # mesh without geometry: refinement on plane faces is not projected back to the OCC geometry
        fv = os.path.join(tempfile.gettempdir(), f'_fem17_{os.getpid()}.vol'); m.ngmesh.Save(fv); m = Mesh(fv); os.remove(fv)
    return m, eps, X, K


# ---------------------------------------------------------------- solution
def space(m, p, full=False):
    if full: return HCurl(m, order=p, complex=True, dirichlet='m')
    return HCurl(m, **(dict(order=0) if p == 1 else dict(order=p, type1=True)), complex=True, dirichlet='m')


def solve(m, p, k0, eps, full=False, inverse='sparsecholesky'):
    """S (2x2), the two solutions, number of unknowns, permittivity function, time"""
    t0 = time.time(); V = space(m, p, full); u, v = V.TnT(); er = m.MaterialCF({'d': eps}, default=1.); b = np.sqrt(k0**2 - (np.pi / A_)**2); e = CF((0, 0, sin(pi * y / A_)))
    A = BilinearForm(V, symmetric=True); A += (curl(u) * curl(v) - k0**2 * er * u * v) * dx; A += 1j * b * u.Trace() * v.Trace() * ds('p1|p2'); A.Assemble(); inv = A.mat.Inverse(V.FreeDofs(), inverse=inverse); S = np.zeros((2, 2), complex); U = []
    for i, pt in enumerate(('p1', 'p2')):
        f = LinearForm(V); f += 2j * b * e * v.Trace() * ds(pt, bonus_intorder=4); f.Assemble(); g = GridFunction(V); g.vec.data = inv * f.vec; U.append(g)
        for j, q in enumerate(('p1', 'p2')): S[j, i] = 2 / (A_ * B_) * Integrate(g * e, m, BND, definedon=m.Boundaries(q), order=2 * p + 6) - (i == j)
    del inv, A; gc.collect()
    return S, U, V.ndof, er, time.time() - t0


def indicator(m, U, er, k0, X, kind='full', pmc=None, sheets=()):
    """element indicator (squared). kind='y': h*(|[n x curl E]|^2 + k0^2 |[n.E]|^2) on interior faces.
    kind='full': h*(|[n x curl E]|^2 + k0^2 |[n.(eps E)]|^2) + on the port faces h*|curl E x n + j b E_t - 2 j b e|^2
    (+ h*|curl E x n|^2 on a PMC face). NGSolve: an integrand with Other() is evaluated on INTERIOR faces only;
    the boundary terms are added by a SEPARATE Integrate."""
    h = specialcf.mesh_size; n = specialcf.normal(3); t = 0; b = np.sqrt(k0**2 - (np.pi / A_)**2); e = CF((0, 0, sin(pi * y / A_)))
    # interior metal sheet of zero thickness (air on both sides): the jumps of [n x curl E] and [n.E] on the sheet are the physical
    # surface current and charge, NOT a residual. sheets = [(x_sheet, window)]: faces of the sheet plane outside the window are excluded.
    mk = 1.
    for xp, w in sheets: mk = mk * (1 - IfPos(1e-8 - (x - xp) * (x - xp), 1., 0.) * (1 - IfPos((y - w[0]) * (w[1] - y), 1., 0.) * IfPos((z - w[2]) * (w[3] - z), 1., 0.)))
    for i, g in enumerate(U):
        c = curl(g); J = Cross(c - c.Other(), n)
        if kind == 'y': d = (g - g.Other()) * n
        else: d = (er * g - (er * g).Other()) * n
        t = t + Integrate(mk * h * (InnerProduct(J, J).real + k0**2 * InnerProduct(d, d).real) * dx(element_boundary=True), m, element_wise=True).NumPy().real
        if kind != 'y':
            gt = g - (g * n) * n; m1 = IfPos(1e-8 - (x - X[0]) * (x - X[0]), 1., 0.); m2 = IfPos(1e-8 - (x - X[1]) * (x - X[1]), 1., 0.)
            R = Cross(c, n) + 1j * b * gt - 2j * b * e * (m1 if i == 0 else m2); T = h * (m1 + m2) * InnerProduct(R, R).real
            if pmc is not None: Rp = Cross(c, n); T = T + h * pmc * InnerProduct(Rp, Rp).real
            t = t + Integrate(T * dx(element_boundary=True), m, element_wise=True).NumPy().real
    return t


C_ = [6.]


def refine_simple(m, t, g):
    n = m.ne; k = max(1, int(n * (g - 1) / C_[0])); es = np.sort(t)[-k]; m.SetRefinementFlags([bool(v >= es) for v in t]); m.Refine(onlyonce=True); C_[0] = float(np.clip(C_[0] * ((m.ne / n - 1) / (g - 1))**.7, 1.5, 400))


def refine_fixed_growth(m, t, g, tries=6, tol=.05, once=True):
    """marking that achieves the target growth of the number of elements: the bisection state of netgen is not kept in a copy,
    so each pass makes trial refinements on a FRESH copy, adjusts the number k of marked elements by linear interpolation and
    returns the best trial as the new mesh."""
    n = m.ne; order = np.argsort(t)[::-1]; k = max(1, int(n * (g - 1) / C_[0])); best = None; lo = hi = None; seen = set()
    for i in range(tries):
        seen.add(k); c = Mesh(m.ngmesh.Copy()); fl = np.zeros(n, bool); fl[order[:k]] = True; c.SetRefinementFlags([bool(v) for v in fl]); c.Refine(onlyonce=once); gr = c.ne / n
        # insufficient growth (below 70 % of the target) is accepted only if there is no other choice: no spurious pass with a small dS
        score = lambda q: abs(np.log(q / g)) + (10. if q < 1 + .7 * (g - 1) else 0.)
        if best is None or score(gr) < score(best[1]): best = (k, gr, c)
        if abs(gr - g) <= tol * (g - 1): break
        if gr < g: lo = (k, gr)
        else: hi = (k, gr)
        k = int(round(lo[0] + (hi[0] - lo[0]) * (g - lo[1]) / (hi[1] - lo[1]))) if (lo and hi) else int(np.clip(round(k * (g - 1) / max(gr - 1, 1e-3)), 1, n))
        if k in seen: break
    C_[0] = float(np.clip((best[1] - 1) * n / best[0], 1.5, 400)); return best[2]


def edge_mesh_stats(m, K):
    """mesh nodes on the singular edges: number of mesh segments along the edges, smallest and median spacing"""
    if not K: return 0, 0., 0.
    P = np.array(m.ngmesh.Coordinates()); n = 0; ar = []
    for a_, b_ in K:
        a_ = np.array(a_); b_ = np.array(b_); L = np.linalg.norm(b_ - a_); u = (b_ - a_) / L; w = P - a_; s = w @ u; dd = np.linalg.norm(w - np.outer(s, u), axis=1); ii = (dd < 1e-9) & (s > -1e-9) & (s < L + 1e-9); ss = np.sort(s[ii]); n += len(ss) - 1; ar += list(np.diff(ss))
    ar = np.array(ar); return int(n), float(ar.min()), float(np.median(ar))


def adapt(d, k0, p, g=1.3, unknown_budget=120000, time_limit=600, max_passes=40, kind='full', maxh=None, log=None, marking='fixed_growth'):
    """adaptive run; returns the list of pass records (elements, unknowns, S, solve time, memory, edge statistics).
    log(record) is called after every solved mesh. The run ends when the next mesh would exceed the unknown budget
    (unknowns * g > budget), when the time limit is reached or after max_passes passes."""
    lam = 2 * np.pi / k0; mh = maxh or min(.6, lam / (5 if p == 1 else 3) / d.get('eps_r', 1.)**.25); m, eps, X, K = initial_mesh(d, mh); R = []; C_[0] = 6.; t0 = time.time()
    sheets = [(0., d['window'])] if d['family'] == 'P' else [(-d['spacing'] / 2, d['windows'][0]), (d['spacing'] / 2, d['windows'][1])] if (d['family'] == 'R' and d['thickness'] == 0) else []
    for i in range(max_passes):
        S, U, nd, er, ts = solve(m, p, k0, eps); ne_, hm, hmed = edge_mesh_stats(m, K)
        R.append(dict(elements=m.ne, unknowns=nd, S=[[z.real, z.imag] for z in S.ravel()], solve_time_s=round(ts, 2), peak_memory_GB=round(peak_memory_gb(), 3), edge_mesh_segments=ne_, edge_min_spacing=hm, edge_median_spacing=hmed))
        if log: log(R[-1])
        if nd * g > unknown_budget or time.time() - t0 > time_limit: break
        w = indicator(m, U, er, k0, X, kind, sheets=sheets); del U, er; gc.collect()
        if marking == 'fixed_growth': m = refine_fixed_growth(m, w, g)
        elif marking == 'fixed_growth_full': m = refine_fixed_growth(m, w, g, once=False)   # marked elements are bisected completely (three bisections, edges halved)
        else: refine_simple(m, w, g)
    return R


if __name__ == '__main__':
    # quick test: connectivity of an empty guide and of a P geometry
    k0 = 1.5 * np.pi; b = np.sqrt(k0**2 - np.pi**2)
    d = dict(family='P', window=[.3, .7, .1, .3], L=1.0); m, eps, X, K = initial_mesh(d, .3); print('P mesh elements', m.ne, 'boundaries', sorted(set(m.GetBoundaries())), 'materials', set(m.GetMaterials()), 'edge statistics', edge_mesh_stats(m, K))
    area = Integrate(IfPos(1e-8 - x * x, 1., 0.), m, BND, definedon=m.Boundaries('m')); print('sheet area', area, 'expected', A_ * B_ - .4 * .2)
    S, U, nd, er, ts = solve(m, 2, k0, eps); print('P p=2 unknowns', nd, 'S11', S[0, 0], 'S21', S[1, 0], '|S|^2 sum', abs(S[0, 0])**2 + abs(S[1, 0])**2, 'time', round(ts, 2), 'memory', peak_memory_gb())
