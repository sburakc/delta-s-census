"""Draw Figs. 2-8 of the article from the stored records (numpy, scipy, matplotlib).

Usage: python make_figures.py    -> figures/fig2_geometry.pdf/.png ... figures/fig8_filter.pdf/.png  (about 10 s)
The figures are drawn at the printed size (3.5 in column, 7.16 in for Fig. 8). Fonts: Times New Roman if available.
"""
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # also when run with python -I
import numpy as np
import matplotlib as mpl
mpl.use('pdf')
import matplotlib.pyplot as plt                     # noqa: E402
import matplotlib.ticker                            # noqa: E402
from matplotlib.patches import Polygon              # noqa: E402
from scipy.stats import beta                        # noqa: E402

from field_view import field_view                   # noqa: E402
from census_data import (DATA, T0, c, complex_S, load_census, load_json, load_jsonl, select, stop, structures)   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'figures'); os.makedirs(OUT, exist_ok=True)
T = T0
# common style (line widths in printed points)
BLUE, RED, GREEN, DARK, GREY = '#0072b2', '#d55e00', '#009e73', '#404040', '#a8a8a8'
DATA_LW, STRIP_LW, GUIDE_LW, REF_LW = 1.1, 0.8, 0.6, 2.2
DASHED, DASH_DOT = (0, (3, 2)), (0, (5, 1.5, 1, 1.5))
MARKER = 3.6
REFERENCE = dict(color=GREY, lw=REF_LW, ls='-', zorder=1, solid_capstyle='butt')
FIRST = dict(color=BLUE, lw=DATA_LW, ls='-', zorder=3)
SECOND = dict(color=RED, lw=DATA_LW, ls=DASHED, zorder=4)
THIRD = dict(color=DARK, lw=DATA_LW, ls=DASH_DOT, zorder=3)
BASE_RC = {'font.family': 'serif', 'font.serif': ['Times New Roman', 'Times'], 'mathtext.fontset': 'stix', 'font.size': 8, 'pdf.fonttype': 42}


def style():
    mpl.rcParams.update({**BASE_RC, 'axes.labelsize': 8, 'legend.fontsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.linewidth': .6,
                         'lines.linewidth': DATA_LW, 'lines.markersize': MARKER, 'xtick.direction': 'in', 'ytick.direction': 'in',
                         'xtick.top': True, 'ytick.right': True, 'legend.frameon': False})


# ====================================================================== drawing helpers (oblique view of the guide)
A, B = 1., .45
ex, ey, ez = np.array([.93, -.17]), np.array([.50, .36]), np.array([0, 1.])
P = lambda x, y, z: x * ex + y * ey + z * ez
METAL, METAL_DARK, DIEL, ACCENT = '#c9ced4', '#8b939c', '#f0b35a', '#0072b2'


def poly(a, pts, **k): a.add_patch(Polygon([P(*p) for p in pts], closed=True, **k))
def seg(a, p, q, **k): u, v = P(*p), P(*q); a.plot([u[0], v[0]], [u[1], v[1]], **k)


def guide(a, x1, x2, front):
    k = dict(c='#5b6570', lw=.6, solid_capstyle='round')
    if not front:
        poly(a, [(x1, 0, 0), (x2, 0, 0), (x2, A, 0), (x1, A, 0)], fc='#f4f6f8', ec='none', zorder=0); poly(a, [(x1, A, 0), (x2, A, 0), (x2, A, B), (x1, A, B)], fc='#e9edf1', ec='none', zorder=0)
        for p, q in (((x1, A, 0), (x2, A, 0)), ((x1, A, 0), (x1, A, B)), ((x1, 0, 0), (x1, A, 0)), ((x2, A, 0), (x2, A, B))): seg(a, p, q, zorder=1, ls='-', **{**k, 'c': '#9aa3ac'})
    else:
        for p, q in (((x1, 0, 0), (x2, 0, 0)), ((x1, 0, B), (x2, 0, B)), ((x1, A, B), (x2, A, B)), ((x1, 0, 0), (x1, 0, B)), ((x2, 0, 0), (x2, 0, B)), ((x1, 0, B), (x1, A, B)), ((x2, 0, B), (x2, A, B)), ((x2, 0, 0), (x2, A, 0)), ((x2, A, 0), (x2, A, B)), ((x1, A, 0), (x1, A, B)), ((x1, 0, 0), (x1, A, 0))): seg(a, p, q, zorder=30, **k)


def sheet(a, x, w, z0=5):
    y1, y2, z1, z2 = w
    for yy in ((0, 0, B, y1), (y2, 0, B, A)): poly(a, [(x, yy[0], yy[1]), (x, yy[3], yy[1]), (x, yy[3], yy[2]), (x, yy[0], yy[2])], fc=METAL, ec='none', zorder=z0)
    poly(a, [(x, y1, 0), (x, y2, 0), (x, y2, z1), (x, y1, z1)], fc=METAL, ec='none', zorder=z0); poly(a, [(x, y1, z2), (x, y2, z2), (x, y2, B), (x, y1, B)], fc=METAL, ec='none', zorder=z0)
    for s in ([(x, 0, 0), (x, A, 0), (x, A, B), (x, 0, B)], [(x, y1, z1), (x, y2, z1), (x, y2, z2), (x, y1, z2)]): poly(a, s, fc='none', ec='#3d454d', lw=.6, zorder=z0 + 1)


def tunnel(a, x1, x2, w, z0):   # camera along +x, -y, +z: lower (z1) and back (y2) faces visible through the window, clipped by the front window
    y1, y2, z1, z2 = w; kp = Polygon([P(x2, y1, z1), P(x2, y2, z1), P(x2, y2, z2), P(x2, y1, z2)], closed=True, transform=a.transData)
    for pts, fc in (([(x1, y1, z1), (x1, y2, z1), (x2, y2, z1), (x2, y1, z1)], METAL_DARK), ([(x1, y2, z1), (x2, y2, z1), (x2, y2, z2), (x1, y2, z2)], '#aab1b9')):
        p = Polygon([P(*q) for q in pts], closed=True, fc=fc, ec='#3d454d', lw=.4, zorder=z0); a.add_patch(p); p.set_clip_path(kp)


def arrow(a, u, v, txt, shift, **k):
    a.annotate('', v, u, arrowprops=dict(arrowstyle='<|-|>,head_length=.25,head_width=.12', lw=.5, shrinkA=0, shrinkB=0, color='k'), annotation_clip=False); m = (np.array(u) + np.array(v)) / 2 + shift; a.text(*m, txt, fontsize=8, **k)


def save(f, name, dpi, **kw):
    f.savefig(os.path.join(OUT, name + '.pdf'), **kw); f.savefig(os.path.join(OUT, name + '.png'), dpi=dpi, **kw); plt.close(f)


# ====================================================================== Fig. 2
def fig_geometry(Y):
    mpl.rcParams.update(BASE_RC)
    f, ax = plt.subplots(2, 2, figsize=(3.5, 2.45)); ax = ax.ravel()
    R = next(y for y in Y.values() if y['id'][0] == 'R' and y['geometry']['thickness'] == 0); DB = next(y for y in Y.values() if y['id'][0] == 'D' and y['geometry']['z1'] > 0)
    sel = {'P': Y['P01'], 'K': max((y for y in Y.values() if y['id'][0] == 'K'), key=lambda y: min(y['geometry']['thickness'], .2)), 'R': R, 'D': DB}
    for a, (n, y), name in zip(ax, sel.items(), ('thin window', 'thick window', 'two-window resonator', 'dielectric block')):
        d = y['geometry']; X = .95; guide(a, -X, X, False)
        if n == 'P': sheet(a, 0, d['window'], 5)
        if n == 'K':
            t = d['thickness']; poly(a, [(-t / 2, 0, B), (t / 2, 0, B), (t / 2, A, B), (-t / 2, A, B)], fc='#e3e7eb', ec='#3d454d', lw=.6, zorder=6); poly(a, [(-t / 2, 0, 0), (t / 2, 0, 0), (t / 2, 0, B), (-t / 2, 0, B)], fc=METAL_DARK, ec='#3d454d', lw=.6, zorder=6)
            sheet(a, t / 2, d['window'], 8); tunnel(a, -t / 2, t / 2, d['window'], 7); u, v = P(-t / 2, A, B) + [0, .07], P(t / 2, A, B) + [0, .07]; arrow(a, u, v, '$t$', np.array([.02, .03]), ha='center', va='bottom')
        if n == 'R': sheet(a, -d['spacing'] / 2, d['windows'][0], 5); sheet(a, d['spacing'] / 2, d['windows'][1], 9); u, v = P(-d['spacing'] / 2, A, B) + [0, .07], P(d['spacing'] / 2, A, B) + [0, .07]; arrow(a, u, v, '$d$', np.array([.02, .03]), ha='center', va='bottom')
        if n == 'D':
            l, z1, z2 = d['length'] / 2, d['z1'], d['z2']; k = dict(ec='#8a5a10', lw=.5); poly(a, [(-l, 0, z2), (l, 0, z2), (l, A, z2), (-l, A, z2)], fc='#fbe0b5', zorder=6, **k); poly(a, [(l, 0, z1), (l, A, z1), (l, A, z2), (l, 0, z2)], fc='#f7cd8c', zorder=6, **k); poly(a, [(-l, 0, z1), (l, 0, z1), (l, 0, z2), (-l, 0, z2)], fc=DIEL, zorder=7, **k)
            poly(a, [(-l, 0, 0), (l, 0, 0), (l, A, 0), (-l, A, 0)], fc='#e1e5e9', ec='#8b939c', lw=.4, ls='--', zorder=2); u = P((-l + l) / 2, A / 2, z2); a.text(u[0], u[1], r'$\varepsilon_r$', ha='center', va='center', zorder=12)
        guide(a, -X, X, True); a.set_aspect('equal'); a.axis('off'); a.set_xlim(-1.13, 1.42); a.set_ylim(-.56, 1.17); a.text(.14, -.33, f"({'abcd'[list(sel).index(n)]}) {name}", ha='center', va='top', fontsize=8)
    a = ax[0]; X = .95; nn = np.array([-.05, .07]); arrow(a, P(-X, 0, B) + nn, P(-X, A, B) + nn, '$a$', np.array([-.04, .02]), ha='right', va='bottom'); arrow(a, P(-X, 0, 0) + [-.08, 0], P(-X, 0, B) + [-.08, 0], '$b$', np.array([-.05, 0]), ha='right', va='center')
    for u, t_ in ((P(-X, 0, 0) + [.10, -.13], 'port 1'), (P(X, A, 0) + [.06, -.20], 'port 2')): a.text(*u, t_, fontsize=7, color=ACCENT, ha='center', va='center', zorder=40)
    f.subplots_adjust(0, 0, 1, 1, .02, .0); save(f, 'fig2_geometry', 250, bbox_inches='tight', pad_inches=.02)


def column(h): return plt.subplots(figsize=(3.5, h), layout='constrained')


# ====================================================================== Figs. 3-7
def fig_census(runs):
    style(); sec = lambda key: select(runs, key)
    # Fig. 3: the structure whose error at the usual stop is closest to the median (fixed selection rule)
    Q = sec('p2'); J = {a: stop(k, T, 1) for a, k in Q.items()}; h = {a: Q[a]['E'][j] for a, j in J.items() if j}; med = np.median(list(h.values()))
    s = min((a for a in h if stop(Q[a], T / c(1.3), 3)), key=lambda a: abs(h[a] - med)); k = Q[s]; j = J[s]; j3 = stop(k, T / c(1.3), 3)
    f, a = column(2.36); a.loglog(k['N'], k['E'], '-o', c=RED, label=r'true error $E$'); a.loglog(k['N'][1:], k['d'][1:], '-s', c=BLUE, mfc='w', label=r'$\Delta S$')
    a.axhline(T, c='k', lw=GUIDE_LW, ls='--'); a.axhline(T / c(1.3), c='0.45', lw=GUIDE_LW, ls='--'); x0 = k['N'][0] * .8; a.text(x0 * 1.07, T * 1.08, r'$T$', fontsize=7, va='bottom'); a.text(x0 * 1.07, T / c(1.3) * 1.08, r'$T/c(g)$', fontsize=7, va='bottom', color='0.35')
    a.axvline(k['N'][j], c=BLUE, lw=STRIP_LW, ls=':'); a.axvline(k['N'][j3], c=GREEN, lw=STRIP_LW, ls=':'); a.set_xlim(x0 * .95, k['N'][-1] * 1.25); yl = a.get_ylim(); a.text(k['N'][j] * 1.09, yl[1] * .72, 'one\npass', fontsize=7, color=BLUE, va='top'); a.text(k['N'][j3] * .94, yl[1] * .72, 'three passes\nbelow $T/c(g)$', fontsize=7, color=GREEN, va='top', ha='right')
    a.set_xlabel('number of tetrahedra'); a.set_ylabel(r'magnitude'); a.legend(loc='upper right'); save(f, 'fig3_run', 200)
    # Fig. 4: cumulative distribution of E/T at the stop
    f, a = column(2.58)
    for (key, name), cc, mk, m0 in zip((('p1', 'first order'), ('p2', 'second order'), ('p2_fine', 'second order, fine start'), ('p3', 'third order')), (DARK, BLUE, GREEN, RED), 'so^D', (2, 6, 10, 14)):
        Q = sec(key); e1 = np.sort([q['E'][stop(q, T, 1)] / T for q in Q.values() if stop(q, T, 1)]); e2 = np.sort([q['E'][stop(q, T / c(1.3), 3)] / T for q in Q.values() if stop(q, T / c(1.3), 3)])
        a.step(e1, np.arange(1, len(e1) + 1) / len(e1), where='post', c=cc, marker=mk, mfc='w', mew=.8, markevery=(m0, 16), label=name); a.step(e2, np.arange(1, len(e2) + 1) / len(e2), where='post', c=cc, ls=DASHED, marker=mk, mfc=cc, mec=cc, ms=2.8, mew=.4, markevery=(m0 + 8, 22))
    a.axvline(1, c='k', lw=GUIDE_LW, ls='--'); a.set_xscale('log'); a.set_xlim(.03, 100); a.set_ylim(0, 1.02); a.set_xlabel(r'true error at the stop, $E/T$'); a.set_ylabel('fraction of stopped runs'); f.legend(loc='outside upper center', ncol=2, columnspacing=1.6); save(f, 'fig4_cdf', 200)
    # Fig. 6: growth ratio
    f, a = column(2.36); GG = ((1.15, 'g1.15'), (1.3, 'p2'), (1.6, 'g1.60'))
    RR = ((r'one pass, $\Delta S<T$', lambda k, g: stop(k, T, 1), DARK, 'o'), (r'three passes, $\Delta S<T$', lambda k, g: stop(k, T, 3), GREEN, 's'), (r'three passes, $\Delta S<T/7$', lambda k, g: stop(k, T / 7, 3), BLUE, '^'), (r'three passes, $\Delta S<T/c(g)$', lambda k, g: stop(k, T / c(g), 3), RED, 'D'))
    for i, (name, rule, cc, mk) in enumerate(RR):
        y = []; lo = []; hi = []
        for g, key in GG:
            Q = sec(key); R = [q['E'][rule(q, g)] > T for q in Q.values() if rule(q, g)]; x, n = sum(R), len(R); y.append(100 * x / n); lo.append(100 * (0 if x == 0 else beta.ppf(.025, x, n - x + 1))); hi.append(100 * (beta.ppf(.975, x + 1, n - x)))
        xx = np.arange(3) + (i - 1.5) * .09; a.errorbar(xx, y, [np.array(y) - lo, np.array(hi) - y], c=cc, marker=mk, elinewidth=.7, capsize=1.8, label=name)
    a.set_xticks(range(3), ['1.15', '1.30', '1.60']); a.set_xlabel('element growth ratio per pass, $g$'); a.set_ylabel(r'stopped runs with $E>T$ (%)'); a.set_ylim(-3, 118); a.set_yticks(range(0, 101, 20)); a.legend(ncol=2, loc='upper center', columnspacing=.8, handletextpad=.3, handlelength=1.6, borderaxespad=.2); save(f, 'fig6_growth', 200)
    # Fig. 7: cost
    f, a = column(2.36); KU = ((r'$T$, one pass', lambda k: stop(k, T, 1), 'o'), (r'$T$, three passes', lambda k: stop(k, T, 3), 's'), (r'$T/c(g)$, one pass', lambda k: stop(k, T / c(1.3), 1), '^'), (r'$T/c(g)$, three passes', lambda k: stop(k, T / c(1.3), 3), 'D'))
    for key, cc, name, ls in (('p1', DARK, 'first order', THIRD['ls']), ('p2', BLUE, 'second order', '-'), ('p3', RED, 'third order', DASHED)):
        Q = sec(key); X = []; Y = []
        for n, rule, mk in KU:
            S = [q for q in Q.values() if rule(q)]; fac = np.median([q['N'][rule(q)] / q['N'][stop(q, T, 1)] for q in S]); y = 100 * np.mean([q['E'][rule(q)] > T for q in S]); X.append(fac); Y.append(y); a.plot(fac, y, mk, c=cc, ms=5, mfc='w' if mk != 'D' else cc)
        a.plot(X, Y, ls=ls, c=cc, label=name, zorder=1)
    for n, _, mk in KU: a.plot([], [], mk, c='k', ms=4.5, mfc='w' if mk != 'D' else 'k', label=n)
    a.set_xscale('log'); a.set_xlim(.85, 40); a.set_xticks([1, 2, 5, 10, 20], ['1', '2', '5', '10', '20']); a.minorticks_off(); a.set_ylim(-3, 104); a.set_xlabel('median element count relative to the one-pass stop'); a.set_ylabel(r'stopped runs with $E>T$ (%)'); a.legend(ncol=1, loc='upper right', fontsize=7); save(f, 'fig7_cost', 200)
    # Fig. 5: divisor
    f, a = column(2.25); BO = [1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 6.5, 7, 8, 9, 10, 12]
    for key, sty, mk, name in (('p1', THIRD, 's', 'first order'), ('p2', FIRST, 'o', 'second order'), ('p3', SECOND, 'D', 'third order')):
        Q = sec(key); v = []
        for b in BO:
            J = {a_: stop(k, T / b, 3) for a_, k in Q.items()}; v.append(100 * sum(Q[a_]['E'][j] > T for a_, j in J.items() if j) / sum(bool(j) for j in J.values()))
        a.plot(BO, v, marker=mk, mfc='w', mew=.8, label=name, **sty)
    a.axvline(c(1.3), c='k', lw=GUIDE_LW, ls=':'); a.axvline(.75 * c(1.3), c='k', lw=GUIDE_LW, ls=':'); yy = 88; a.text(c(1.3) + .12, yy, r'$c(g)$', fontsize=7); a.text(.75 * c(1.3) - .12, yy, 'without\nfactor 4/3', fontsize=7, ha='right', va='center')
    a.set_xlim(.7, 12.3); a.set_ylim(-3, 100); a.set_xticks([1, 2, 4, 6, 8, 10, 12]); a.set_xlabel(r'divisor $D$ of the tolerance, three passes with $\Delta S<T/D$'); a.set_ylabel(r'stopped runs with $E>T$ (%)'); a.legend(loc='center right'); save(f, 'fig5_divisor', 200)


# ====================================================================== Fig. 8 (filter)
def fig_filter():
    mpl.rcParams.update(BASE_RC); style()
    F = os.path.join(DATA, 'filter'); g, cg = 1.3, c(1.3)
    pts = lambda f: sorted((p['k0a_over_pi'], complex_S(p['S'])) for p in load_json(f)['points'])
    Ri = pts(os.path.join(F, 'reference_sweep_fine.json')); R81 = pts(os.path.join(F, 'reference_sweep_81.json')); RD = {round(k, 7): s for k, s in R81}

    def run(name):
        L = load_jsonl(os.path.join(F, 'runs', name + '.jsonl')); Pp = [r for r in L if 'elements' in r]; S = [complex_S(r['S']) for r in Pp]; ref = RD[round(L[0]['k0a_over_pi'], 7)]
        d = np.array([np.nan] + [abs(S[j] - S[j - 1]).max() for j in range(1, len(S))]); E = np.array([abs(s - ref).max() for s in S]); U = np.array([np.nan] * 3 + [cg * d[j - 2:j + 1].max() for j in range(3, len(S))])
        j = next(i for i in range(1, len(d)) if d[i] < T); return dict(nd=np.array([r['unknowns'] for r in Pp]), d=d, E=E, U=U, j=j)
    Q = {'2A': run('p2_k1.5000'), '3A': run('p3_k1.5000')}
    W = {a: sorted((r['k0a_over_pi'], complex_S(r['S'])) for r in load_jsonl(os.path.join(F, 'sweeps', f + '_usual_stop.jsonl')) if 'S' in r) for a, f in (('2A', 'p2_k1.5000'), ('3A', 'p3_k1.5000'))}
    al = np.load(os.path.join(F, 'field_cut.npz')); d = load_json(os.path.join(F, 'design.json'))['structure']; rms = load_jsonl(os.path.join(F, 'field_rms.jsonl'))
    bd = next(r for r in rms if r['solution'] == 'usual_stop'); bh = next(r for r in rms if r['solution'] == 'hp' and (r['edge_layers'], r['order']) == (4, 4)); K1 = bd['k0a_over_pi']
    PW, PH = 7.16, 3.98; f = plt.figure(figsize=(PW, PH)); cm_ = mpl.colormaps['turbo']; nr = mpl.colors.Normalize(0, 6)
    def box(x, y, w, h): return [x / PW, y / PH, w / PW, h / PH]
    def text(x, y, t, **k): return f.text(x / PW, y / PH, t, fontsize=8, va='center', **k)
    for kind, x0, head, q in (('stop', .02, r'(a) usual stop, $p=3$', bd), ('hp', 3.395, r'$hp$ solution, $p=4$', bh)):
        a, mid = field_view(f, box(x0, 2.375, 3.245, 1.575), al, kind, d, cm_, nr); text(x0 + .02, PH - .126, head); text(x0 + .02, PH - .282, r'$k_0a/\pi=%.4f$' % K1)
        text(x0 + .72, 2.428, 'rms', ha='center'); text(x0 + 3.225, 2.428, 'RL %.1f dB' % q['return_loss_dB'], ha='right')
        for u, r in zip(mid, q['rms_14_points']):
            X_, Y_ = f.transFigure.inverted().transform(a.transData.transform(u)); text(X_ * PW, 2.428, '%.2f' % r, ha='center')
            f.add_artist(mpl.lines.Line2D([X_, X_], [2.497 / PH, Y_ - .012 / PH], transform=f.transFigure, lw=.4, color='#636b76'))
    cb = f.colorbar(mpl.cm.ScalarMappable(cmap=cm_, norm=nr), cax=f.add_axes(box(6.725, 2.52, .075, 1.28)), ticks=range(7)); cb.set_label(r'$|\mathbf{E}|/E_\mathrm{inc}$', labelpad=2); cb.ax.tick_params(length=2, pad=2); cb.outline.set_linewidth(.45)
    kr = np.array([k for k, _ in Ri]); Sr = np.array([s for _, s in Ri]); dB = lambda z: 20 * np.log10(np.maximum(abs(z), 1e-6))
    EG = [('3A', RED, DASHED, '$p=3$, $\\Delta S=%.3f$' % Q['3A']['d'][Q['3A']['j']], 4), ('2A', BLUE, '-', '$p=2$, $\\Delta S=%.3f$' % Q['2A']['d'][Q['2A']['j']], 3)]
    for ij, y0, yl, yh in ((0, 1.25, r'$|S_{11}|$ (dB)', (-45, 1.5)), (1, .335, r'$|S_{21}|$ (dB)', (-17, 1.2))):   # entry 1 = S12 (= S21, reciprocal)
        b = f.add_axes(box(.45, y0, 3.0, .83)); b.axvspan(1.4775, 1.5225, fc='#eef1f4', ec='none', zorder=0); b.plot(kr, dB(Sr[:, ij]), **REFERENCE, label='reference')
        for n, cc, ls, name, zo in EG: b.plot([k for k, _ in W[n]], dB(np.array([s[ij] for _, s in W[n]])), c=cc, ls=ls, label=name, zorder=zo)
        b.set_xlim(1.455, 1.545); b.set_ylim(yh); b.set_xticks(np.arange(1.46, 1.55, .02)); b.set_ylabel(yl); b.yaxis.set_label_coords(-.095, .5)
        if ij == 0:
            b.set_yticks([-40, -20, 0]); b.axhline(-20, c='0.35', lw=GUIDE_LW, ls=':'); b.tick_params(labelbottom=False); b.legend(loc='lower center', bbox_to_anchor=(.46, 1.0), ncol=3, handlelength=1.9, columnspacing=1.1, handletextpad=.45, borderaxespad=.15)
            for r, cc in ((bd['return_loss_dB'], RED), (bh['return_loss_dB'], 'k')): b.plot(K1, -r, 'o', ms=4.6, mfc='w', mec=cc, mew=1.0, zorder=7)
        else: b.set_yticks([-15, -10, -5, 0]); b.set_xlabel(r'normalized frequency, $k_0a/\pi$', labelpad=2); b.text(1.5, -14.6, 'passband', ha='center', va='center', fontsize=7, color='0.35')
    b = f.add_axes(box(4.03, .335, 3.1, 1.745)); q = Q['3A']; b.loglog(q['nd'], q['E'], '-o', c=RED, label=r'true error $E$'); b.loglog(q['nd'], q['d'], '-s', c=BLUE, mfc='w', label=r'$\Delta S$'); b.loglog(q['nd'], q['U'], ls=DASHED, c=GREEN, label=r'error bar $U$')
    b.axhline(T, c='k', lw=GUIDE_LW, ls='--'); b.axhline(T / cg, c='0.45', lw=GUIDE_LW, ls='--'); x0 = q['nd'][0] * .88; b.set_xlim(x0, q['nd'][-1] * 1.12); b.set_ylim(.0018, 1.5); tk = [t for t in (2e4, 5e4, 1e5, 2e5, 5e5, 1e6) if t < q['nd'][-1] * 1.12]; b.set_xticks(tk, ['%d' % (t / 1e3) for t in tk]); b.minorticks_off(); b.yaxis.set_minor_locator(mpl.ticker.LogLocator(subs=range(2, 10))); b.yaxis.set_minor_formatter(mpl.ticker.NullFormatter()); b.text(x0 * 1.05, T * .90, r'$T$', fontsize=7, va='top'); b.text(x0 * 1.05, T / cg * 1.08, r'$T/c(g)$', fontsize=7, va='bottom', color='0.35')
    b.axvline(q['nd'][q['j']], c=BLUE, lw=STRIP_LW, ls=':'); b.text(q['nd'][q['j']] * 1.06, .0044, r'usual stop at $k_0a/\pi=1.5$', fontsize=7, color=BLUE, va='bottom'); b.set_xlabel('number of unknowns (thousands)', labelpad=2); b.set_ylabel('magnitude'); b.yaxis.set_label_coords(-.105, .5); b.legend(loc='lower center', bbox_to_anchor=(.47, 1.0), ncol=3, columnspacing=1.2, handlelength=1.9, handletextpad=.45, borderaxespad=.15)
    for x, y, h in ((.02, 2.01, '(b)'), (.02, 1.095, '(c)'), (3.55, 2.01, '(d)')): text(x, y, h)
    save(f, 'fig8_filter', 170)


# ====================================================================== overview.png (not in the article)
def overview(runs):
    """one-glance summary: share of false stops of the usual criterion and of the rule in the six configurations, census and EMerge"""
    style(); cfgs = [('p1', '1st order'), ('p2', '2nd order'), ('p3', '3rd order'), ('p2_fine', '2nd, fine start'), ('g1.15', '2nd, g = 1.15'), ('g1.60', '2nd, g = 1.60')]
    usual = []; rule = []; ub = []
    for key, _ in cfgs:
        Q = select(runs, key); g = {'g1.15': 1.15, 'g1.60': 1.6}.get(key, 1.3)
        J1 = [q['E'][stop(q, T, 1)] > T for q in Q.values() if stop(q, T, 1)]; J4 = [q['E'][stop(q, T / c(g), 3)] > T for q in Q.values() if stop(q, T / c(g), 3)]
        usual.append(100 * np.mean(J1)); rule.append(100 * np.mean(J4)); ub.append(100 * beta.ppf(.95, sum(J4) + 1, len(J4) - sum(J4)))
    f, a = plt.subplots(figsize=(7.16, 2.6), layout='constrained'); x = np.arange(len(cfgs)); w = .38
    a.bar(x - w / 2, usual, w, color=GREY, label=r'usual: one pass with $\Delta S<T$')
    a.bar(x + w / 2, rule, w, color=BLUE, label=r'rule: three passes with $\Delta S<T/c(g)$')
    a.errorbar(x + w / 2, rule, [np.zeros(len(x)), np.array(ub) - rule], fmt='none', ecolor=DARK, elinewidth=.7, capsize=2, label='one-sided 95% upper bound')
    for i, (u, r) in enumerate(zip(usual, rule)): a.text(i - w / 2, u + 1.5, f'{u:.0f}%', ha='center', va='bottom', fontsize=7); a.text(i + w / 2, ub[i] + 1.5, f'{r:.1f}%', ha='center', va='bottom', fontsize=7, color=BLUE)
    a.set_xticks(x, [n for _, n in cfgs]); a.set_ylim(0, 112); a.set_ylabel(r'stopped runs with $E>T$ (%)'); a.set_title(r'720 adaptive FEM runs on 120 waveguide structures, $T=0.02$: how often does $\Delta S$ mislead?', fontsize=8)
    a.legend(loc='upper right', fontsize=7); f.savefig(os.path.join(HERE, 'overview.png'), dpi=200); plt.close(f)


if __name__ == '__main__':
    Y = structures(); runs = load_census()
    fig_geometry(Y); fig_census(runs); fig_filter(); overview(runs)
    print('figures written to', OUT, ':', ', '.join(sorted(os.path.basename(p) for p in glob.glob(os.path.join(OUT, '*.pdf')))))
