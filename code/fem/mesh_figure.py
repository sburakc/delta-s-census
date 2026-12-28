"""Draw Fig. 1 of the article: three meshes of one adaptive run with the electric field (NGSolve, PyVista, matplotlib).

The run of structure K18 (second order, g = 1.30) is repeated with fem_adaptive.py. The element count and the S-parameters of every pass
are compared with the stored record in data/census/passes.csv. The field is the one excited by port 1 and is normalized to the
amplitude of the incident wave. The waveguide is cut at the center height of the window. Run time: about 15 s.

Usage:  python mesh_figure.py            writes ../../figures/fig1_mesh.pdf and .png
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, '..', '..')); sys.path[:0] = [HERE, ROOT]
import numpy as np                                          # noqa: E402
import matplotlib; matplotlib.use('Agg')                    # noqa: E402,E702
import matplotlib.pyplot as plt                             # noqa: E402
import pyvista as pv                                        # noqa: E402
import fem_adaptive as fem                                  # noqa: E402
from ngsolve import VOL                                     # noqa: E402
import census_data as cd                                    # noqa: E402

NAME, PASSES, T, G, VMAX, CMAP = 'K18', (1, 4, 12), 0.02, 1.3, 2.0, 'turbo'
FACES = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]); N = 6
BARY = np.array([(i, j, N - i - j) for i in range(N + 1) for j in range(N + 1 - i)]) / N


def sample(m, u, X, zc):
    """|E| on the four faces of every tetrahedron and on the cut plane z = zc"""
    P = np.array(m.ngmesh.Coordinates()); Q = np.array([[v.nr for v in e.vertices] for e in m.Elements(VOL)])
    Y = P[Q[:, FACES]]; pts = np.einsum('qk,efkc->efqc', BARY, Y); inner = pts + 1e-6 * (P[Q].mean(1)[:, None, None, :] - pts)
    s = inner.reshape(-1, 3); mag = lambda w: np.sqrt((np.abs(u(w))**2).sum(-1)); E = mag(m(s[:, 0], s[:, 1], s[:, 2])).reshape(pts.shape[:3])
    xs = np.linspace(X[0] + 1e-6, X[1] - 1e-6, 1100); ys = np.linspace(1e-6, 1 - 1e-6, 500); XX, YY = np.meshgrid(xs, ys, indexing='ij')
    mp = m(XX.ravel(), YY.ravel(), np.full(XX.size, zc)); ok = mp['nr'] >= 0; cut = np.full(XX.size, np.nan); cut[ok] = mag(mp[ok])
    return dict(P=P, Q=Q, Y=Y, E=E, XX=XX, YY=YY, cut=cut.reshape(XX.shape))


def draw(q, d, X, zc, size=(2200, 1150)):
    """perspective view of the lower part of the waveguide; metal in gray"""
    pl = pv.Plotter(off_screen=True, window_size=size, lighting='none'); pl.set_background('white'); lw = 4.2
    kw = dict(scalars='E', cmap=CMAP, clim=(0, VMAX), show_scalar_bar=False, lighting=False, nan_opacity=0); line = dict(color='#1a1a1a', line_width=lw, lighting=False)
    g = pv.StructuredGrid(q['XX'], q['YY'], np.full_like(q['XX'], zc)); g['E'] = q['cut'].ravel(order='F'); pl.add_mesh(g.threshold(-1, scalars='E'), **kw)
    ug = pv.UnstructuredGrid(np.hstack([np.full((len(q['Q']), 1), 4), q['Q']]).ravel(), np.full(len(q['Q']), 10, np.uint8), q['P'])
    e = ug.slice(normal='z', origin=(0, 0, zc), generate_triangles=False).extract_all_edges(); e.points[:, 2] += 2e-3; pl.add_mesh(e, **line)
    idx = {}
    for i in range(N + 1):
        for j in range(N + 1 - i): idx[i, j] = len(idx)
    tri = np.array([(idx[i, j], idx[i + 1, j], idx[i, j + 1]) for i in range(N) for j in range(N - i)] + [(idx[i + 1, j], idx[i + 1, j + 1], idx[i, j + 1]) for i in range(N) for j in range(N - i - 1)])
    cells = lambda t: np.hstack([np.full((len(t), 1), 3), t]).ravel()
    for axis, value in ((1, 0.), (0, X[0])):                 # side wall y = 0 and plane of port 1
        a, b = np.where(np.all(np.abs(q['Y'][..., axis] - value) < 1e-9, -1)); V = np.einsum('qk,akc->aqc', BARY, q['Y'][a, b]).reshape(-1, 3)
        s = pv.PolyData(V, cells((tri[None] + np.arange(len(a))[:, None, None] * len(BARY)).reshape(-1, 3))); s['E'] = q['E'][a, b].ravel(); pl.add_mesh(s.clip('z', origin=(0, 0, zc)), **kw)
        w = pv.PolyData(q['Y'][a, b].reshape(-1, 3), cells(np.arange(3 * len(a)).reshape(-1, 3))).clip('z', origin=(0, 0, zc)).extract_all_edges(); w.points[:, axis] -= 2e-3; pl.add_mesh(w, **line)
    t, win = d['thickness'], d['window']
    for y0, y1 in ((0, win[0]), (win[1], 1)):
        box = pv.Box((-t / 2, t / 2, y0, y1, 0, zc + 4e-3)); pl.add_mesh(box, color='#b9bec7', lighting=False); pl.add_mesh(box.extract_all_edges(), color='#1a1a1a', line_width=4.5)
    b = fem.B_; x0, x1 = X
    for p, r in (((x0, 1, b), (x1, 1, b)), ((x1, 0, b), (x1, 1, b)), ((x0, 0, b), (x0, 1, b)), ((x0, 1, zc), (x0, 1, b)), ((x1, 1, zc), (x1, 1, b)), ((x1, 0, zc), (x1, 0, b))):
        pl.add_mesh(pv.Line(p, r), color='#8a8f98', line_width=3.6)
    pl.camera_position = [(-3.2, -4.6, 4.3), (0, .5, .17), (0, 0, 1)]; pl.enable_parallel_projection(); pl.camera.parallel_scale = .86; pl.enable_anti_aliasing('ssaa')
    im = pl.screenshot(None, return_img=True); pl.close(); return im


def main():
    Y = cd.load_json(os.path.join(ROOT, 'data', 'census', 'structures.json')); y = next(s for fam in Y.values() for s in fam['structures'] if s['id'] == NAME); d = y['geometry']; k0 = y['k0a_over_pi'] * np.pi
    rec = [r for r in cd.read_csv(os.path.join(ROOT, 'data', 'census', 'passes.csv')) if (r['structure_id'], r['order'], r['growth'], r['initial_mesh']) == (NAME, '2', '1.3', 'regular')]
    S = [cd.complex_S([float(r[k]) for k in cd.S_COLUMNS]) for r in rec]; ref = cd.reference_S()[NAME]; E = [np.abs(s - ref).max() for s in S]; dS = [None] + [np.abs(S[i] - S[i - 1]).max() for i in range(1, len(S))]
    m, eps, X, K = fem.initial_mesh(d, min(.6, 2 * np.pi / k0 / 3)); fem.C_[0] = 6.; w = d['window']; zc = (w[2] + w[3]) / 2 + 1.3e-4; panels = []
    for i in range(1, max(PASSES) + 1):
        s, U, nd, er, ts = fem.solve(m, 2, k0, eps); diff = np.abs(s.ravel() - S[i - 1]).max(); print(f'pass {i:2d}: {m.ne} elements (stored {rec[i - 1]["elements"]}), largest difference of S {diff:.1e}')
        assert m.ne == int(rec[i - 1]['elements']) and diff < 1e-6
        if i in PASSES: panels.append(draw(sample(m, U[0], X, zc), d, X, zc))
        if i < max(PASSES): m = fem.refine_fixed_growth(m, fem.indicator(m, U, er, k0, X, 'full'), G)
    used = np.any([(p < 250).any(-1) for p in panels], 0); r_ = np.where(used.any(1))[0]; c_ = np.where(used.any(0))[0]; panels = [p[r_[0] - 8:r_[-1] + 8, c_[0] - 8:c_[-1] + 8] for p in panels]
    plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'Times'], 'mathtext.fontset': 'stix', 'font.size': 8, 'ytick.labelsize': 7, 'axes.linewidth': .6, 'pdf.fonttype': 42, 'ytick.direction': 'in'})
    h, w_ = panels[0].shape[:2]; W, pw = 7.16, .305; ph = pw * W * h / w_; H = ph + .62; f = plt.figure(figsize=(W, H))
    for k, (im, g, name) in enumerate(zip(panels, PASSES, ('(a) initial mesh', '(b) usual criterion stops', '(c) proposed rule stops'))):
        x0 = .002 + k * (pw + .008); a = f.add_axes([x0, .60 / H, pw, ph / H]); a.imshow(im, interpolation='lanczos'); a.axis('off'); e = E[g - 1]
        f.text(x0 + pw / 2, .46 / H, name, ha='center', va='center')
        f.text(x0 + pw / 2, .29 / H, f'{rec[g - 1]["elements"]} elements' + ('' if g == 1 else rf', $\Delta S={dS[g - 1]:.4f}$' if k < 2 else rf', last three $\Delta S\leq{max(dS[g - 3:g]):.4f}$'), ha='center', va='center')
        f.text(x0 + pw / 2, .12 / H, rf'true error $E={e:.3f}$', ha='center', va='center', color='#d55e00' if e > T else '#0072b2', weight='bold')
    ca = f.add_axes([.949, (.60 + .08 * ph) / H, .011, .84 * ph / H]); cb = f.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(0, VMAX), CMAP), cax=ca, extend='max', ticks=[0, .5, 1, 1.5, 2])
    cb.set_label(r'$|\mathbf{E}|/E_\mathrm{inc}$', labelpad=2); cb.ax.tick_params(length=2, pad=2)
    for x in ('pdf', 'png'): f.savefig(os.path.join(ROOT, 'figures', 'fig1_mesh.' + x), dpi=600 if x == 'pdf' else 400)


if __name__ == '__main__':
    main()
