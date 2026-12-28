"""Recompute Tables I-VIII and the numbers stated in the text of the article from the stored records.

Usage:  python reproduce_tables.py            (about 10-20 s; numpy and scipy only)
        python reproduce_tables.py --tables   (also print the reconstructed tables)

Each line shows where the number appears, the printed value, the value recomputed from data/ and PASS or FAIL.
The last line counts the checks. Nothing is solved again here; the solvers are in code/.
"""
import glob
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # also when run with python -I
import numpy as np

from census_data import (CONFIGS, DATA, T0, c, complex_S, count, error_bar, load_census, load_json, load_jsonl, q_star,
                         rate, read_csv, reference_S, select, stop, stop_factor_two, stop_min_passes, structures, upper95, make_run)

T = T0
RESULTS = []
SHOW_TABLES = '--tables' in sys.argv


def check(where, printed, computed):
    """printed: string as in the article; computed: string formatted the same way"""
    ok = str(printed) == str(computed)
    RESULTS.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {where:<58s} printed {str(printed):<24s} found {computed}")


def pct(x, n, dec=0):
    return f'{100 * x / n:.{dec}f}%'


def frac(x, n):
    return f'{x}/{n}'


def thousands(n):
    return f'{int(n):,}'.replace(',', ' ')


def show(title, rows):
    if SHOW_TABLES:
        print('\n' + title)
        for r in rows:
            print('   ' + ' | '.join(str(x) for x in r))
        print()


ORDER_COLS = ['p1', 'p2', 'p3', 'p2_fine', 'g1.15', 'g1.60']
COL_NAME = {'p1': 'first order, g=1.30', 'p2': 'second order, g=1.30', 'p3': 'third order, g=1.30',
            'p2_fine': 'second order, fine start', 'g1.15': 'second order, g=1.15', 'g1.60': 'second order, g=1.60'}


def rule_fns(g):
    """the six conditions of Table II, in the order of the table"""
    return [('dS<T, one pass', lambda k: stop(k, T, 1)), ('dS<T/2, one pass', lambda k: stop(k, T / 2, 1)),
            ('dS<T/c(g), one pass', lambda k: stop(k, T / c(g), 1)), ('dS<T, three passes', lambda k: stop(k, T, 3)),
            ('dS<T/2, three passes', lambda k: stop(k, T / 2, 3)), ('dS<T/c(g), three passes', lambda k: stop(k, T / c(g), 3))]


def main():
    t0 = time.time()
    runs = load_census()
    Y = structures()
    cfg = {k: select(runs, k) for k in CONFIGS}
    G = {k: v[1] for k, v in CONFIGS.items()}

    # ------------------------------------------------------------------ Table I
    print('== Table I: six configurations of the census')
    printed = {'p2': ('250 000', 2216, '11.7'), 'g1.15': ('250 000', 3965, '23.6'), 'g1.60': ('250 000', 1280, '5.9'),
               'p2_fine': ('250 000', 1792, '11.2'), 'p1': ('300 000', 2780, '14.5'), 'p3': ('180 000', 1569, '6.0')}
    tot_m = tot_t = 0
    rows = []
    for k, (b, m, h) in printed.items():
        R = cfg[k]; budget = {r['budget'] for r in R.values()}; meshes = sum(len(r['N']) for r in R.values()); hours = sum(r['total_time'] for r in R.values()) / 3600
        tot_m += meshes; tot_t += hours * 3600
        check(f'Table I, {COL_NAME[k]}, budget', b, thousands(budget.pop()) if len(budget) == 1 else budget)
        check(f'Table I, {COL_NAME[k]}, solved meshes', m, meshes)
        check(f'Table I, {COL_NAME[k]}, CPU hours', h, f'{hours:.1f}')
        rows.append((COL_NAME[k], len(R), meshes, f'{hours:.1f}'))
    check('Table I, total runs', 720, len(runs))
    check('Table I, total solved meshes (also Sec. I)', 13602, tot_m)
    check('Table I, total CPU hours', 73, f'{tot_t / 3600:.0f}')
    show('Table I (configuration, runs, solved meshes, CPU h)', rows)

    # ------------------------------------------------------------------ Table II
    print('== Table II: false stops for T = 0.02')
    P2 = {  # printed entries, columns in the order of ORDER_COLS
        0: ['114/116 (98%)', '96/116 (83%)', '48/113 (42%)', '72/117 (62%)', '103/120 (86%)', '76/111 (68%)'],
        1: ['100/111 (90%)', '86/113 (76%)', '43/110 (39%)', '66/112 (59%)', '97/117 (83%)', '42/107 (39%)'],
        2: ['30/97 (31%)', '27/104 (26%)', '23/104 (22%)', '17/103 (17%)', '39/109 (36%)', '16/103 (16%)'],
        3: ['102/111 (92%)', '69/113 (61%)', '34/109 (31%)', '45/113 (40%)', '94/119 (79%)', '25/105 (24%)'],
        4: ['70/102 (69%)', '30/108 (28%)', '26/105 (25%)', '21/107 (20%)', '80/114 (70%)', '3/100 (3%)'],
        5: ['2/82 (2.4%)', '2/100 (2.0%)', '1/91 (1.1%)', '1/98 (1.0%)', '1/100 (1.0%)', '0/90 (0.0%)']}
    UB = ['7.5%', '6.2%', '5.1%', '4.7%', '4.7%', '3.3%']; EF = ['23.4', '13.8', '3.2', '6.1', '11.6', '10.6']
    rows = []
    rule_count = {}
    for i in range(6):
        row = []
        for n, k in enumerate(ORDER_COLS):
            name, fn = rule_fns(G[k])[i]
            x, s, _, J = count(cfg[k], fn); rule_count[k, i] = (x, s, J)
            v = f'{frac(x, s)} ({pct(x, s, 1 if i == 5 else 0)})'; check(f'Table II, {name}, {COL_NAME[k]}', P2[i][n], v); row.append(v)
        rows.append([rule_fns(1.3)[i][0]] + row)
    for n, k in enumerate(ORDER_COLS):
        x, s, J = rule_count[k, 5]
        check(f'Table II, upper 95% bound, {COL_NAME[k]}', UB[n], f'{100 * upper95(x, s):.1f}%')
        fac = np.median([cfg[k][a]['N'][j] / cfg[k][a]['N'][stop(cfg[k][a], T, 1)] for a, j in J.items()])
        check(f'Table II, median element factor, {COL_NAME[k]}', EF[n], f'{fac:.1f}')
    show('Table II', rows)

    # ------------------------------------------------------------------ Table III
    print('== Table III: four tolerances, second order, g = 1.30')
    P3 = {0.05: ['64/120 (53%)', '40/118 (34%)', '0/106 (0%)'], 0.03: ['84/119 (71%)', '57/116 (49%)', '1/104 (1%)'],
          0.02: ['96/116 (83%)', '69/113 (61%)', '2/100 (2%)'], 0.01: ['102/113 (90%)', '79/108 (73%)', '0/81 (0%)']}
    for t_, pr in P3.items():
        for i, (n, tol) in enumerate(((1, t_), (3, t_), (3, t_ / c(1.3)))):
            x, s, _, _ = count(cfg['p2'], lambda k: stop(k, tol, n), T=t_)
            check(f'Table III, T={t_}, ' + ['one pass, T', 'three passes, T', 'three passes, T/c(g)'][i], pr[i], f'{frac(x, s)} ({pct(x, s)})')

    # ------------------------------------------------------------------ Table IV
    print('== Table IV: rate q and ratio E/dS at g = 1.30')
    PQ = {'P': ['0.62', '0.84', '0.81'], 'K': ['0.62', '0.90', '0.84'], 'R': ['0.61', '0.89', '0.87'], 'D': ['0.63', '1.00†', '1.19†'], '*': ['0.62', '0.89', '0.84']}
    qall = {}
    ratio = {}
    for fam, pr in PQ.items():
        for i, p in enumerate((1, 2, 3)):
            q = []; r = []
            for a, k in cfg[f'p{p}'].items():
                if fam != '*' and a[0] != fam:
                    continue
                qq, ii = rate(k)
                if qq is not None:
                    q.append(qq)
                r += [k['E'][j] / k['d'][j] for j in ii]
            v = f'{np.median(q):.2f}' + ('†' if len(q) < 10 else '')
            check(f'Table IV, measured rate, family {fam}, order {p}', pr[i], v)
            if fam == '*':
                qall[p] = q; ratio[p] = np.array(r)
    for i, p in enumerate((1, 2, 3)):
        check(f'Table IV, ratio from Eq. (2) with measured rate, order {p}', ['5.69', '3.81', '4.07'][i], f'{1 / (1.3 ** np.median(qall[p]) - 1):.2f}')
        check(f'Table IV, measured ratio E/dS, median, order {p}', ['4.80', '3.50', '3.81'][i], f'{np.median(ratio[p]):.2f}')

    # ------------------------------------------------------------------ Table V
    print('== Table V: rule (4) by family')
    P5 = {'P': ['0/27/30', '2/30/30', '1/27/30', '1/30/30', '1/30/30', '0/28/30'], 'K': ['0/30/30'] * 6,
          'R': ['0/8/30', '0/11/30', '0/5/30', '0/9/30', '0/11/30', '0/4/30'], 'D': ['2/17/30', '0/29/30', '0/29/30', '0/29/30', '0/29/30', '0/28/30']}
    for fam, pr in P5.items():
        for n, k in enumerate(ORDER_COLS):
            x, s, a, _ = count(select(runs, k, fam), lambda r: stop(r, T / c(G[k]), 3))
            check(f'Table V, {fam}, {COL_NAME[k]}', pr[n], f'{x}/{s}/{a}')
    ext = load_census('resonator_extension_')
    RX = {a: ext.get((a, 'p2'), k) for a, k in select(runs, 'p2', 'R').items()}
    x, s, a, JX = count(RX, lambda r: stop(r, T / c(1.3), 3))
    check('Table V, resonator, budget 1.6 million unknowns', '0/22/30', f'{x}/{s}/{a}')

    # ------------------------------------------------------------------ text, Sections I-IV
    print('== Sections I-IV')
    Ys = list(Y.values())
    kk = [y['k0a_over_pi'] for y in Ys]
    check('Sec. III-A, k0 range (lower), units of pi/a', '1.20', f'{min(kk):.2f}')
    check('Sec. III-A, k0 range (upper), units of pi/a', '1.81', f'{max(kk):.2f}')
    W = [y['geometry']['window'] for y in Ys if y['id'][0] in 'PK']
    check('Sec. III-A, window width within 0.2a-0.8a', 'True', str(0.2 <= min(w[1] - w[0] for w in W) and max(w[1] - w[0] for w in W) <= 0.8))
    check('Sec. III-A, window height within 0.08a-0.38a', 'True', str(0.08 <= min(w[3] - w[2] for w in W) and max(w[3] - w[2] for w in W) <= 0.38))
    tk = [y['geometry']['thickness'] for y in Ys if y['id'][0] == 'K']
    check('Sec. III-A, wall thickness within 0.03a-0.25a', 'True', str(0.03 <= min(tk) and max(tk) <= 0.25))
    ep = [y['geometry']['eps_r'] for y in Ys if y['id'][0] == 'D']
    check('Sec. III-A, eps_r within 2-12', 'True', str(2 <= min(ep) and max(ep) <= 12))
    Q = [y['Q'] for y in Ys if y['id'][0] == 'R']
    check(f'Sec. III-A, loaded Q of the resonators at least 10 (lowest {min(Q):.1f})', 'True', str(min(Q) >= 10))
    check('Sec. III-A, loaded Q of the resonators, highest', '155', f'{max(Q):.0f}')
    pts = [y['frequency_point'] for y in Ys if y['id'][0] == 'R']
    check('Sec. III-A, resonators at resonance / upper half power / off', '10/10/10', '/'.join(str(pts.count(p)) for p in ('resonance', 'upper_half_power', 'three_bandwidths_off')))
    check('Sec. III-C, structures with thin sheets', 49, sum(y['id'][0] == 'P' or (y['id'][0] == 'R' and y['geometry']['thickness'] == 0) for y in Ys))
    refrows = read_csv(os.path.join(DATA, 'census', 'reference_S.csv'))
    oz = max(float(r['self_convergence']) for r in refrows)
    check('Sec. III-B, two settings of the reference differ by at most', '3.6e-04', f'{oz:.1e}')
    check('Sec. III-B, ... which is 1/56 of T (T/difference)', '1/56', f'1/{T / oz:.0f}')
    # hp-FEM check of the references
    ref = reference_S()
    hp = {}
    for r in load_jsonl(os.path.join(DATA, 'census', 'hp_check.jsonl')):
        a = next((n for n, y in Y.items() if y['geometry'] == r['geometry']), None)
        if a and r['order'] <= 4:
            hp.setdefault(a, {})[r['order'], r['edge_layers']] = float(np.abs(complex_S(r['S']) - ref[a]).max())
    hs = {a: min(f for (p, k), f in v.items() if p == max(x[0] for x in v)) for a, v in hp.items()}
    false7 = sorted({a for k in ORDER_COLS for a, j in rule_count[k, 5][2].items() if cfg[k][a]['E'][j] > T})
    need = {f'{f}0{i}' for f in 'PKRD' for i in (1, 2, 3)} | set(false7)
    check('Sec. III-B, hp-FEM check covers the first three of each family and the seven false stops', 'True', str(need <= set(hs)))
    check('Sec. III-B, hp-FEM difference, smallest', '5e-06', f'{min(hs.values()):.0e}')
    check('Sec. III-B, hp-FEM difference, largest', '1.7e-03', f'{max(hs.values()):.1e}')
    check('Sec. III-B, largest hp difference belongs to a resonator at resonance', 'resonance', Y[max(hs, key=hs.get)].get('frequency_point'))
    check('Sec. III-B, hp difference for the seven false stops, at most', '4.7e-04', f'{max(hs[a] for a in false7):.1e}')
    # bisection closure
    py = []; big = 0
    for k in ORDER_COLS:
        o = [(r['N'][j + 1] / r['N'][j], r['N'][j]) for r in cfg[k].values() for j in range(len(r['N']) - 1)]
        b = [n for q, n in o if q > 1.1 * G[k]]; py.append(100 * len(b) / len(o)); big = max([big] + b)
    check('Sec. III-C, passes with growth above 1.1g (range)', '0.1%-3.5%', f'{min(py):.1f}%-{max(py):.1f}%')
    check('Sec. III-C, ... always on meshes with fewer than 1700 elements', 'True', str(big < 1700))
    # faulty records
    M = dict(cfg['p2']); M.update({a: k for (a, _), k in load_census('faulty_').items()})
    x, s, _, _ = count(M, lambda r: stop(r, T / c(1.3), 3))
    check('Sec. III-D, rule with the three faulty records', '5 of 100', f'{x} of {s}')
    check('Sec. III-D, T/7 and T/c(1.30) give the same stops (difference of divisors)', '0.3%', f'{100 * (7 / c(1.3) - 1):.1f}%' if all(stop(k, T / 7, 3) == stop(k, T / c(1.3), 3) for k in cfg['p2'].values()) else 'different stops')
    # Section II
    check('Sec. II-B, rate needed for g^q > 2 at g = 1.30', '2.64', f'{np.log(2) / np.log(1.3):.2f}')
    check('Sec. II-B, ratio for q = 2p/3, p = 2', '2.4', f'{1 / (1.3 ** (4 / 3) - 1):.1f}')
    check('Sec. II-B, ratio for q = 2p/3, p = 3', '1.4', f'{1 / (1.3 ** 2 - 1):.1f}')
    check('Sec. II-C, c(g) for g = 1.15, 1.30, 1.60', '13.65, 6.98, 3.62', ', '.join(f'{c(g):.2f}' for g in (1.15, 1.3, 1.6)))
    check('Sec. II-D, q* for g = 1.15, 1.30, 1.60', '0.47, 0.45, 0.43', ', '.join(f'{q_star(g):.2f}' for g in (1.15, 1.3, 1.6)))
    check('Sec. II-D, q* <= 1/2 for 1 < g <= 100 000 (dense grid)', 'True', str(all(q_star(1 + 10 ** (i / 50 - 5)) <= 0.5 for i in range(500))))
    check('Sec. II-D, 3/c(g) at g = 1.30', '0.43', f'{3 / c(1.3):.2f}')
    check('Sec. VII-A, divisor at 30% growth', '7.0', f'{c(1.3):.1f}')
    check('Sec. VII-A, tolerance for T = 0.02 at g = 1.30', '0.0029', f'{T / c(1.3):.4f}')
    # IV-A
    x, s, _, J1 = count(cfg['p2'], lambda k: stop(k, T, 1))
    check('Sec. IV-A, usual criterion, second order, g = 1.30', '96 of 116', f'{x} of {s}')
    sh = [100 * rule_count[k, 0][0] / rule_count[k, 0][1] for k in ORDER_COLS]
    check('Sec. IV-A, share of false stops of the usual criterion (range)', '42%-98%', f'{min(sh):.0f}%-{max(sh):.0f}%')
    # Figs. 1 and 3: run closest to the median
    E1 = {a: cfg['p2'][a]['E'][j] for a, j in J1.items()}; med = np.median(list(E1.values()))
    s_ = min((a for a in E1 if stop(cfg['p2'][a], T / c(1.3), 3)), key=lambda a: abs(E1[a] - med)); k = cfg['p2'][s_]; j = J1[s_]; j3 = stop(k, T / c(1.3), 3)
    check('Fig. 3, structure family (thick window)', 'K', s_[0])
    check('Fig. 1, structure closest to the median among all usual stops', 'K18', min(E1, key=lambda a: abs(E1[a] - med)))
    check('Fig. 1, elements of the three meshes', '115, 341, 2720', ', '.join(f'{k["N"][i]:.0f}' for i in (0, j, j3)))
    check('Fig. 1, dS at the usual stop and largest of the last three dS at the stop of the rule', '0.0090, 0.0027', f'{k["d"][j]:.4f}, {max(k["d"][j3 - 2:j3 + 1]):.4f}')
    check('Fig. 1, true error of the three meshes', '0.098, 0.045, 0.008', ', '.join(f'{k["E"][i]:.3f}' for i in (0, j, j3)))
    check('Fig. 3 / Sec. IV-A, usual stop at pass', '4', str(j + 1))
    check('Fig. 3 / Sec. IV-A, elements at the usual stop', '341', f'{k["N"][j]:.0f}')
    check('Fig. 3, dS at the usual stop', '0.009', f'{k["d"][j]:.3f}')
    check('Fig. 3 / Sec. IV-A, E at the usual stop', '0.045', f'{k["E"][j]:.3f}')
    check('Fig. 3, E at the stop of the rule', '0.008', f'{k["E"][j3]:.3f}')
    for p, (m, q9) in zip((1, 2, 3), (('3.8', '9.9'), ('2.3', '6.1'), ('0.93', '3.5'))):
        e = np.sort([r['E'][stop(r, T, 1)] / T for r in cfg[f'p{p}'].values() if stop(r, T, 1)])
        check(f'Sec. IV-A / Fig. 4, median E/T at the usual stop, order {p}', m, f'{np.median(e):.{2 if p == 3 else 1}f}')
        check(f'Sec. IV-A / Fig. 4, 90% quantile of E/T, order {p}', q9, f'{np.quantile(e, 0.9):.1f}')
    sh = [count(cfg['p2'], lambda k, t_=t_: stop(k, t_, 1), T=t_) for t_ in (0.05, 0.01)]
    check('Sec. IV-A, usual criterion from T = 0.05 to 0.01', '53% to 90%', f'{pct(*sh[0][:2])} to {pct(*sh[1][:2])}')
    check('Sec. IV-A, rule at the four tolerances, at most', '2', str(max(count(cfg['p2'], lambda k, t_=t_: stop(k, t_ / c(1.3), 3), T=t_)[0] for t_ in (0.05, 0.03, 0.02, 0.01))))
    # IV-B
    allp = [(r['E'][j], r['d'][j]) for r in runs.values() for j in range(1, len(r['N']))]; xe = sum(a > b for a, b in allp)
    check('Sec. IV-B, passes with E > dS', '12 269 of 12 882', f'{thousands(xe)} of {thousands(len(allp))}')
    check('Abstract / Sec. IV-B, share of passes with E > dS', '95%', pct(xe, len(allp)))
    sh = [100 * np.mean(ratio[p] > 1) for p in (1, 2, 3)]
    check('Sec. IV-B, share E > dS in the second half, E > 0.002, g = 1.30', '98%-99%', f'{min(sh):.0f}%-{max(sh):.0f}%')
    pr_ = [f'{min(1 / (1.3 ** np.median(qall[p]) - 1) for p in (1, 2, 3)):.1f}', f'{max(1 / (1.3 ** np.median(qall[p]) - 1) for p in (1, 2, 3)):.1f}']
    check('Sec. IV-B, predicted ratio (range)', '3.8-5.7', '-'.join(pr_))
    check('Sec. IV-B, measured median ratio (range)', '3.5-4.8', f'{min(np.median(ratio[p]) for p in (1, 2, 3)):.1f}-{max(np.median(ratio[p]) for p in (1, 2, 3)):.1f}')
    check('Sec. IV-B, measured median rate, second and third order', '0.89 and 0.84', f'{np.median(qall[2]):.2f} and {np.median(qall[3]):.2f}')
    check('Sec. IV-B, first order: share of runs with a rate below 2/3', '78%', f'{100 * np.mean(np.array(qall[1]) < 2 / 3):.0f}%')
    # condition (6) in the census
    nET = 0; slow = []; plateau = []; viol = 0; n3 = 0; ucov = 0
    for kc in ORDER_COLS:
        g = G[kc]; ya = n_ = 0
        for r in cfg[kc].values():
            for j in range(3, len(r['N'])):
                n3 += 1; viol += r['E'][j - 3] > r['d'][j - 2:j + 1].sum() + r['E'][j] + 1e-12; ucov += error_bar(r, g, j) >= r['E'][j]
                if r['E'][j] > T:
                    n_ += 1; qbar = np.log(r['E'][j - 3] / r['E'][j]) / (3 * np.log(g)); ya += qbar < q_star(g)
                    if r['d'][j - 2:j + 1].max() < T / c(g):
                        plateau.append(qbar)
        nET += n_; slow.append(100 * ya / n_)
    check('Sec. IV-B, passes with E > T that have three predecessors', 4015, nET)
    check('Sec. IV-B, mean rate below q* (range over configurations)', '7%-30%', f'{min(slow):.0f}%-{max(slow):.0f}%')
    check('Sec. IV-B, three steps below T/c(g) among them', 7, len(plateau))
    check('Sec. IV-B, mean rates of these seven (range)', '0.03-0.22', f'{min(plateau):.2f}-{max(plateau):.2f}')
    check('Sec. II-D, triangle inequality over three passes, violations', 0, int(viol))
    # IV-C
    check('Sec. IV-C, median usual stop at second order (pass)', '3', f'{np.median([stop(r, T, 1) + 1 for r in cfg["p2"].values() if stop(r, T, 1)]):.0f}')
    for m, pr in ((6, ('61%', '24%')), (8, ('42%', '16%'))):
        for p, v in zip((2, 3), pr):
            x, s, _, _ = count(cfg[f'p{p}'], lambda k: stop_min_passes(k, T, 1, m))
            check(f'Sec. IV-C, at least {m} passes, order {p}', v, pct(x, s))
    check('Sec. IV-C, three passes below T, second order', '83% to 61%', f'{pct(*rule_count["p2", 0][:2])} to {pct(*rule_count["p2", 3][:2])}')
    check('Sec. IV-C, one pass below T/2, second order', '76%', pct(*rule_count['p2', 1][:2]))
    check('Sec. IV-C / Sec. I, one pass below T/c(g), second order', '26%', pct(*rule_count['p2', 2][:2]))
    eq = []; n_open = n_usual = n_false = 0      # equal runs: usual criterion where the rule stops and where it does not
    for k in ORDER_COLS:
        a_ = [(stop(r, T / c(G[k]), 3), stop(r, T, 1), r['E']) for r in cfg[k].values()]
        on = [e[u] > T for j, u, e in a_ if j is not None]; eq.append(100 * sum(on) / len(on))
        n_open += sum(j is None for j, _, _ in a_); off = [e[u] > T for j, u, e in a_ if j is None and u is not None]; n_usual += len(off); n_false += sum(off)
    check('Sec. IV-C, usual criterion on the runs that the rule stops', '29%-98%', f'{min(eq):.0f}%-{max(eq):.0f}%')
    check('Sec. IV-C, runs without a stop of the rule, usual stops in them, false ones', '159, 132, 132', f'{n_open}, {n_usual}, {n_false}')
    check('Sec. IV-C, rule, second order, g = 1.30', '2 of 100', f'{rule_count["p2", 5][0]} of {rule_count["p2", 5][1]}')
    sh = [100 * rule_count[k, 5][0] / rule_count[k, 5][1] for k in ORDER_COLS]; ub = [100 * upper95(*rule_count[k, 5][:2]) for k in ORDER_COLS]
    check('Abstract / Sec. IV-C, share of false stops of the rule (range)', '0-2.4%', f'{min(sh):.0f}-{max(sh):.1f}%')
    check('Abstract / Sec. IV-C, one-sided 95% upper bounds (range)', '3.3%-7.5%', f'{min(ub):.1f}%-{max(ub):.1f}%')
    x, s, _, _ = count(cfg['p2'], lambda k: stop_min_passes(k, 0.01, 3, 8))
    check('Sec. IV-C, published schedule (three passes below 0.01, at least eight passes)', '18 of 108', f'{x} of {s}')
    # Fig. 5 (divisor)
    sh = [100 * count(cfg[f'p{p}'], lambda k: stop(k, T / c(1.3), 3))[0] / count(cfg[f'p{p}'], lambda k: stop(k, T / c(1.3), 3))[1] for p in (1, 2, 3)]
    check('Sec. IV-C / Fig. 5, share at D = c(g) for the three orders (range)', '1.1%-2.4%', f'{min(sh):.1f}%-{max(sh):.1f}%')
    x, s, _, _ = count(cfg['p1'], lambda k: stop(k, T / 6, 3))
    check('Sec. IV-C, first order, D = 6', '5 of 88', f'{x} of {s}')
    v = [count(cfg[f'p{p}'], lambda k: stop(k, T / (0.75 * c(1.3)), 3))[:2] for p in (1, 2, 3)]
    check('Sec. IV-C, without the factor 4/3 (three orders)', '11 of 94, 6 of 104 and 5 of 97', '{} of {}, {} of {} and {} of {}'.format(*sum(v, ())))
    w = [count(cfg[k], lambda r: stop_factor_two(r, T)) for k in ORDER_COLS]
    check('Sec. IV-C, stricter rule with a factor of two', '1 false stop in 498', f'{sum(x[0] for x in w)} false stop in {sum(x[1] for x in w)}')
    check('Sec. IV-C, ... runs of each configuration that reach it', '62-95', f'{min(x[1] for x in w)}-{max(x[1] for x in w)}')
    # IV-D (growth ratio, Fig. 6)
    x, s, _, J = count(cfg['g1.15'], lambda k: stop(k, T / 7, 3))
    check('Sec. IV-D, T/7 at g = 1.15', '10 of 105', f'{x} of {s}')
    check('Sec. IV-D, ... all ten are thin windows', '10 thin windows', f'{sum(cfg["g1.15"][a]["E"][j] > T for a, j in J.items() if a[0] == "P")} thin windows')
    x, s, _, _ = count(cfg['g1.60'], lambda k: stop(k, T / 7, 3))
    check('Sec. IV-D, T/7 at g = 1.60: false stops, runs that reach it', '0, 76', f'{x}, {s}')
    check('Sec. IV-D, rule at g = 1.15, 1.30, 1.60', '1 of 100, 2 of 100 and 0 of 90', ', '.join(f'{rule_count[k, 5][0]} of {rule_count[k, 5][1]}' for k in ('g1.15', 'p2')) + f' and {rule_count["g1.60", 5][0]} of {rule_count["g1.60", 5][1]}')
    check('Sec. IV-D, resonators that stop at g = 1.15, 1.30, 1.60', '11, 11 and 4', '{}, {} and {}'.format(*[sum(a[0] == 'R' for a in rule_count[k, 5][2]) for k in ('g1.15', 'p2', 'g1.60')]))
    fam_ok = all(s_ >= 20 and x_ / s_ <= 0.1 for k in ('g1.15', 'p2', 'g1.60') for f in 'PKD' for x_, s_ in [count(select(runs, k, f), lambda r, k=k: stop(r, T / c(G[k]), 3))[:2]])
    check('Sec. IV-D, family criterion satisfied by P, K, D at the three ratios', 'True', str(fam_ok))
    # IV-E (families)
    K_all = sum(count(select(runs, k, 'K'), lambda r, k=k: stop(r, T / c(G[k]), 3))[0] for k in ORDER_COLS)
    check('Sec. IV-E, thick windows: false stops in 180 runs', 0, K_all)
    fs = [(a, k) for k in ORDER_COLS for a, j in rule_count[k, 5][2].items() if cfg[k][a]['E'][j] > T]
    check('Sec. IV-E, the seven false stops: thin windows, dielectric blocks', '5, 2', f'{sum(a[0] == "P" for a, _ in fs)}, {sum(a[0] == "D" for a, _ in fs)}')
    check('Sec. IV-E, largest true error of the seven', '0.032', f'{max(cfg[k][a]["E"][rule_count[k, 5][2][a]] for a, k in fs):.3f}')
    ne = [cfg[k][a]['N'][rule_count[k, 5][2][a]] for a, k in fs if k != 'p1']
    check('Sec. IV-E, elements at these stops (second and third order)', '665-4939', f'{min(ne):.0f}-{max(ne):.0f}')
    later = all((cfg[k][a]['d'][rule_count[k, 5][2][a] + 1:] > T / c(G[k])).any() for a, k in fs)
    check('Sec. IV-E, dS rises above T/c(g) again in all seven', 'True', str(later))
    check(f'Sec. IV-E, true error below 0.008 at the end of these runs (largest {max(cfg[k][a]["E"][-1] for a, k in fs):.4f})', 'True', str(max(cfg[k][a]['E'][-1] for a, k in fs) < 0.008))
    # extension of the resonators
    check('Sec. IV-E, unfinished resonator runs repeated', 19, len(ext))
    same = all(np.array_equal(ext[a, 'p2']['N'][:len(cfg['p2'][a]['N'])], cfg['p2'][a]['N']) and np.abs(ext[a, 'p2']['S'][:len(cfg['p2'][a]['N'])] - cfg['p2'][a]['S']).max() < 1e-9 for a, _ in ext)
    check('Sec. IV-E, extension reproduces meshes and S in common passes (< 1e-9)', 'True', str(same))
    check('Sec. IV-E, extension: rule stops, without false stop', '22 of the 30', f'{len(JX)} of the {len(RX)}' if x == 0 else f'{x} false')
    check('Sec. IV-E, extension: largest true error at the stop', '0.012', f'{max(RX[a]["E"][j] for a, j in JX.items()):.3f}')
    xu, su, _, J1x = count(RX, lambda r: stop(r, T, 1))
    check('Sec. IV-E, usual criterion on the 30 resonators: stops, false', '30, 30', f'{su}, {xu}')
    check('Sec. IV-E, CPU hours of the 19 runs', '14.1', f'{sum(k["total_time"] for k in ext.values()) / 3600:.1f}')
    check('Sec. IV-E, median price for the 22 resonators (element count)', '24', f'{np.median([RX[a]["N"][j] / RX[a]["N"][J1x[a]] for a, j in JX.items()]):.0f}')
    # IV-F (error bar)
    unf = [(a, kc) for kc in ORDER_COLS for a, r in cfg[kc].items() if stop(r, T / c(G[kc]), 3) is None]
    check('Sec. IV-F, runs that exhaust the budget before the rule', 159, len(unf))
    check('Sec. IV-F, ... of them resonators', 132, sum(a[0] == 'R' for a, _ in unf))
    check('Sec. IV-F / Sec. I, bar contains the true error of the last mesh', 'all 159', f'all {len(unf)}' if all(error_bar(cfg[k][a], G[k], len(cfg[k][a]['N']) - 1) >= cfg[k][a]['E'][-1] for a, k in unf) else 'not all')
    bk = [a for a in RX if a not in JX]
    check('Sec. IV-F, eight resonators that exhaust 1.6 million unknowns: bar contains E', '8 of 8', f'{sum(error_bar(RX[a], 1.3, len(RX[a]["N"]) - 1) >= RX[a]["E"][-1] for a in bk)} of {len(bk)}')
    check('Sec. IV-F, last mesh of all 720 runs: bar contains E', 718, sum(error_bar(r, r['g'], len(r['N']) - 1) >= r['E'][-1] for r in runs.values()))
    check('Sec. IV-F, passes with at least three predecessors', '11 442', thousands(n3))
    check('Sec. IV-F, ... share in which the bar contains E', '99%', pct(ucov, n3))
    w = [(r['E'][-1], error_bar(r, 1.3, len(r['N']) - 1)) for a, r in cfg['p2'].items() if stop(r, T / c(1.3), 3) is None]
    check('Sec. IV-F, unfinished second-order runs: median U', '0.089', f'{np.median([u for _, u in w]):.3f}')
    check('Sec. IV-F, ... median true error', '0.031', f'{np.median([e for e, _ in w]):.3f}')
    # IV-G (cost)
    fac = {}; tfac = {}; need = {}
    for kc in ORDER_COLS:
        r_ = []; tt = []; nn = []
        for r in cfg[kc].values():
            a_, b_ = stop(r, T, 1), stop(r, T / c(G[kc]), 3); i_ = next((i for i in range(len(r['E'])) if (r['E'][i:] < T).all()), None)
            if a_ and b_:
                r_.append(r['N'][b_] / r['N'][a_]); tt.append(r['t'][b_] / max(r['t'][a_], 0.05))
            if b_ and i_ is not None:
                nn.append(r['N'][b_] / r['N'][i_])
        fac[kc], tfac[kc], need[kc] = np.median(r_), np.median(tt), np.median(nn)
    check('Sec. IV-G, element factor, orders 1, 2, 3', '23, 14 and 3.2', f'{fac["p1"]:.0f}, {fac["p2"]:.0f} and {fac["p3"]:.1f}')
    check('Sec. IV-G, element factor, second order, fine start', '6.1', f'{fac["p2_fine"]:.1f}')
    check('Sec. IV-G, time factor, orders 1, 2, 3', '35, 36 and 9.7', f'{tfac["p1"]:.0f}, {tfac["p2"]:.0f} and {tfac["p3"]:.1f}')
    check('Sec. IV-G, elements relative to the first mesh with E below T for good', '3.7-6.4', f'{min(need.values()):.1f}-{max(need.values()):.1f}')
    o_ = []
    for a, r in cfg['p2'].items():
        r3 = cfg['p3'][a]; i_, j_ = stop(r, T / c(1.3), 3), stop(r3, T / c(1.3), 3)
        if i_ and j_:
            o_.append(r3['t'][j_] / r['t'][i_])
    check('Sec. IV-G, structures on which the rule stops at both orders', 91, len(o_))
    check('Sec. IV-G, third order / second order time, median', '0.50', f'{np.median(o_):.2f}')
    check('Sec. IV-G, third order faster', '85%', f'{100 * np.mean(np.array(o_) < 1):.0f}%')
    # VII-A (choice of g)
    def g_mean(r, j): return T / c((r['N'][j] / r['N'][j - 3]) ** (1 / 3))
    def g_small(r, j): return T / c(min(r['N'][j - i] / r['N'][j - i - 1] for i in range(3)))
    def stop_var(r, fn):
        for j in range(3, len(r['N'])):
            if r['d'][j - 2:j + 1].max() < fn(r, j):
                return j
    xm = count(cfg['p2'], lambda r: stop_var(r, g_mean)); xs = count(cfg['p2'], lambda r: stop_var(r, g_small))
    check('Sec. VII-A, mean growth of the last three passes', '2 to 4 of 100', f'{rule_count["p2", 5][0]} to {xm[0]} of {xm[1]}')
    check('Sec. VII-A, smallest ratio of the last three passes', '2 of 99', f'{xs[0]} of {xs[1]}')

    # ------------------------------------------------------------------ Section V (filter), Table VI
    filter_checks()
    sharp_checks()
    emerge_checks(Y)

    # ------------------------------------------------------------------ Table VIII
    print('== Table VIII: comparison with the closest study (column "This paper")')
    check('Table VIII, structures', '120 in 720 runs', f'{len(Y)} in {len(runs)} runs')
    sh = [100 * rule_count[k, 0][0] / rule_count[k, 0][1] for k in ORDER_COLS]; shr = [100 * rule_count[k, 5][0] / rule_count[k, 5][1] for k in ORDER_COLS]
    check('Table VIII, false stops (usual, proposed)', '42%-98% (usual), 0-2.4% (proposed)', f'{min(sh):.0f}%-{max(sh):.0f}% (usual), {min(shr):.0f}-{max(shr):.1f}% (proposed)')

    n_ok = sum(RESULTS)
    print(f'\n{n_ok} checks passed, {len(RESULTS) - n_ok} failed, {time.time() - t0:.0f} s.')
    return len(RESULTS) - n_ok


# ====================================================================== filter
def band_response(points):
    """smallest return loss in the passband 1.4775-1.5225, centre and 3-dB width (|S21|^2 = 1/2 crossings)"""
    kk = np.array([k for k, _ in points]); S = np.array([s for _, s in points])
    b = (kk >= 1.4775 - 1e-9) & (kk <= 1.5225 + 1e-9); y = np.abs(S[:, 2]) ** 2 - 0.5
    i = [j for j in range(len(y) - 1) if y[j] * y[j + 1] < 0]
    f = [kk[j] - y[j] * (kk[j + 1] - kk[j]) / (y[j + 1] - y[j]) for j in i]
    return -20 * np.log10(np.abs(S[b, 0]).max()), (f[0] + f[-1]) / 2, f[-1] - f[0]


def sweep_points(path):
    if path.endswith('.jsonl'):
        return sorted((r['k0a_over_pi'], complex_S(r['S'])) for r in load_jsonl(path) if 'S' in r)
    return sorted((p['k0a_over_pi'], complex_S(p['S'])) for p in load_json(path)['points'])


def filter_checks():
    print('== Section V: filter, Table VI')
    F = os.path.join(DATA, 'filter')
    R81 = sweep_points(os.path.join(F, 'reference_sweep_81.json')); RD = {round(k, 7): s for k, s in R81}
    rl0, m0, w0 = band_response(R81)
    check('Sec. V-A, return loss of the reference', '19.99', f'{rl0:.2f}')
    check('Sec. V-A, 3-dB bandwidth of the reference', '4.6%', f'{100 * w0 / m0:.1f}%')
    ref81 = load_json(os.path.join(F, 'reference_sweep_81.json'))
    check('Sec. V-A, two settings of the reference differ over the sweep by at most', '1.2e-04', f'{max(p["setting_difference"] for p in ref81["points"]):.1e}')
    d = load_json(os.path.join(F, 'design.json'))['structure']
    check('Sec. V-A, cavity lengths d1, d2', '0.783, 0.845', f'{d["cavity_lengths"][0]:.3f}, {d["cavity_lengths"][1]:.3f}')
    w = d['windows']
    check('Sec. V-A, iris widths (outer, inner) and height', '0.432, 0.257, 0.3', f'{w[0][1] - w[0][0]:.3f}, {w[1][1] - w[1][0]:.3f}, {w[0][3] - w[0][2]:.1f}')
    hp = [(r['k0a_over_pi'], r['edge_layers'], r['order'], complex_S(r['S'])) for r in load_jsonl(os.path.join(F, 'hp_check.jsonl'))]
    best = {}
    for k, lay, p, S in hp:
        if p == 4 and (k not in best or lay > best[k][0]):
            best[k] = (lay, float(np.abs(S - RD[round(k, 7)]).max()))
    v = [x[1] for x in best.values()]
    check('Sec. V-A, fourth-order hp solution: difference at centre and edges', '1.5e-03-3.9e-03', f'{min(v):.1e}-{max(v):.1e}')
    fr = load_jsonl(os.path.join(DATA, 'filter', 'field_rms.jsonl')); fs = next(r for r in fr if r['solution'] == 'usual_stop'); fh = next(r for r in fr if r['solution'] == 'hp' and (r['edge_layers'], r['order']) == (4, 4))
    check('Fig. 8(a), rms field in the three cavities, usual stop', '2.69, 2.75, 1.64', ', '.join(f'{x:.2f}' for x in fs['rms_14_points']))
    check('Fig. 8(a), rms field in the three cavities, hp solution', '1.98, 2.52, 1.79', ', '.join(f'{x:.2f}' for x in fh['rms_14_points']))
    check('Fig. 8(a), return loss of the two solutions', '5.7, 19.9', f'{fs["return_loss_dB"]:.1f}, {fh["return_loss_dB"]:.1f}')
    check('Sec. V-B, field in the first cavity too strong by', '36%', f'{100 * (fs["rms_14_points"][0] / fh["rms_14_points"][0] - 1):.0f}%')
    check('Sec. V-B, field in the last cavity too weak by', '9%', f'{100 * (1 - fs["rms_14_points"][2] / fh["rms_14_points"][2]):.0f}%')

    files = {'2A': 'p2_k1.5000', '2B': 'p2_k1.5225', '3A': 'p3_k1.5000', '3B': 'p3_k1.5225'}
    Q = {}
    for a, f in files.items():
        L = load_jsonl(os.path.join(F, 'runs', f + '.jsonl')); h = L[0]; P = [r for r in L if 'elements' in r]
        S = [complex_S(r['S']) for r in P]; ref = RD[round(h['k0a_over_pi'], 7)]
        dd = np.array([np.nan] + [np.abs(S[j] - S[j - 1]).max() for j in range(1, len(S))]); E = np.array([np.abs(s - ref).max() for s in S])
        U = np.array([np.nan] * 3 + [c(1.3) * dd[j - 2:j + 1].max() for j in range(3, len(S))])
        j = next(i for i in range(1, len(dd)) if dd[i] < T); k4 = next((i for i in range(3, len(dd)) if dd[i - 2:i + 1].max() < T / c(1.3)), None)
        j3 = next((i for i in range(3, len(dd)) if dd[i - 2:i + 1].max() < T), None)
        Q[a] = dict(kk=h['k0a_over_pi'], p=h['order'], nd=np.array([r['unknowns'] for r in P]), d=dd, E=E, U=U, j=j, k4=k4, j3=j3, S=S)
    usual = {a: sweep_points(os.path.join(F, 'sweeps', f + '_usual_stop.jsonl')) for a, f in files.items()}
    last = {'2A': usual['2A'], '2B': sweep_points(os.path.join(F, 'sweeps', 'p2_k1.5225_last_mesh.jsonl')),
            '3A': sweep_points(os.path.join(F, 'sweeps', 'p3_k1.5000_last_mesh_rom.json')), '3B': sweep_points(os.path.join(F, 'sweeps', 'p3_k1.5225_last_mesh_rom.json'))}
    P6 = {'2A': ('516 051 & 0.0111 & 0.062 & 0.17 & 16.5', '516 051 & 0.0111 & 0.062 & 0.17 & 16.5'),
          '2B': ('324 252 & 0.0147 & 0.070 & 0.19 & 13.6', '549 747 & 0.0144 & 0.043 & 0.10 & 16.2'),
          '3A': ('50 547 & 0.0181 & 0.422 & 0.52 & 5.7', '1 557 270 & 0.0055 & 0.028 & 0.09 & 18.2'),
          '3B': ('64 936 & 0.0183 & 0.294 & 0.46 & 5.7', '1 492 560 & 0.0067 & 0.023 & 0.07 & 17.9')}
    BW = {'2A': '1.4', '2B': '2.9', '3A': '8', '3B': '8'}
    for a, q in Q.items():
        j = q['j']; n = len(q['E']) - 1
        rl, m, wd = band_response(usual[a]); rl2 = band_response(last[a])[0]
        check(f'Table VI, usual stop, p={q["p"]}, k0a/pi={q["kk"]:.4f}', P6[a][0], f'{thousands(q["nd"][j])} & {q["d"][j]:.4f} & {q["E"][j]:.3f} & {q["U"][j]:.2f} & {rl:.1f}')
        check(f'Table VI, last mesh, p={q["p"]}, k0a/pi={q["kk"]:.4f}', P6[a][1], f'{thousands(q["nd"][n])} & {q["d"][n]:.4f} & {q["E"][n]:.3f} & {q["U"][n]:.2f} & {rl2:.1f}')
        dec = 1 if '.' in BW[a] else 0
        check(f'Sec. V-B, 3-dB bandwidth too small at the usual stop, {a}', BW[a] + '%', f'{100 * (1 - wd / w0):.{dec}f}%')
        e = {k: float(np.abs(s - RD[round(k, 7)]).max()) for k, s in usual[a] if 1.47749 < k < 1.52251}
        check(f'Sec. V-B, largest error at the lower band edge, {a}', '1.4775', f'{max(e, key=e.get):.4f}')
        same = float(np.abs(dict((round(k, 7), s) for k, s in usual[a])[round(q['kk'], 7)] - q['S'][j]).max())
        check(f'Sec. V, sweep at the usual stop has the S of the run, {a} (< 1e-8)', 'True', str(same < 1e-8))
    check('Sec. V-B, usual criterion: all four stops false', '4 of 4', f'{sum(q["E"][q["j"]] > T for q in Q.values())} of 4')
    check('Sec. V-C, rule satisfied in none of the four runs', 'True', str(all(q['k4'] is None for q in Q.values())))
    r_ = [q['E'][-1] / T for q in Q.values()]
    check('Sec. V-C, true error of the last meshes (units of T)', '1.1-3.1', f'{min(r_):.1f}-{max(r_):.1f}')
    v = [q['E'][q['j3']] for q in Q.values() if q['j3']]
    check('Sec. V-C, three passes below T: stops, false, E range', '3, 3, 0.034-0.043', f'{len(v)}, {sum(x > T for x in v)}, {min(v):.3f}-{max(v):.3f}')
    ex = [-np.polyfit(np.log(q['nd'][-6:]), np.log(q['E'][-6:]), 1)[0] for q in Q.values()]
    check('Sec. V-C, power of the error in the last passes', '-0.85 to -0.91', f'-{min(ex):.2f} to -{max(ex):.2f}')
    us = [q['U'][q['j']] for q in Q.values()]; ul = [q['U'][-1] for q in Q.values()]
    check('Sec. V-C, bar at the four usual stops', '0.17-0.52', f'{min(us):.2f}-{max(us):.2f}')
    check('Sec. V-C, bar at the four last meshes', '0.07-0.17', f'{min(ul):.2f}-{max(ul):.2f}')
    check('Sec. V-C, bar contains E at the usual stops and last meshes', 'True', str(all(q['E'][q['j']] <= q['U'][q['j']] and q['E'][-1] <= q['U'][-1] for q in Q.values())))
    allp = [(q['E'][i], q['U'][i]) for q in Q.values() for i in range(3, len(q['E']))]
    out = [(e, u) for e, u in allp if e > u]
    check('Sec. V-C, bar over all passes of the four runs', '56 of 60', f'{len(allp) - len(out)} of {len(allp)}')
    check('Sec. V-C, the exceptions: E above 0.36 and bar above 0.26', 'True', str(len(out) == 4 and min(e for e, _ in out) > 0.36 and min(u for _, u in out) > 0.26))
    # V-D: dS over a sweep
    bandE = {}
    for a in ('3A', '3B'):
        e = [float(np.abs(s - RD[round(k, 7)]).max()) for k, s in last[a] if 1.47749 < k < 1.52251]; bandE[a] = max(e)
    check('Sec. V-D, last third-order meshes: largest error in the passband', '0.052 and 0.058', f'{bandE["3A"]:.3f} and {bandE["3B"]:.3f}')
    check('Sec. V-D, ... bars', '0.086 and 0.069', f'{Q["3A"]["U"][-1]:.3f} and {Q["3B"]["U"][-1]:.3f}')
    check('Sec. VII-A, bar on the last third-order meshes', '0.07-0.09', f'{min(Q["3A"]["U"][-1], Q["3B"]["U"][-1]):.2f}-{max(Q["3A"]["U"][-1], Q["3B"]["U"][-1]):.2f}')
    five = [(a, 'usual', usual[a], Q[a]['j']) for a in Q] + [('2B', 'last', last['2B'], len(Q['2B']['E']) - 1)]
    fr = []; cov = 0
    for a, _, sw, jj in five:
        be = max(float(np.abs(s - RD[round(k, 7)]).max()) for k, s in sw if 1.47749 < k < 1.52251); fr.append(be / Q[a]['E'][jj]); cov += Q[a]['U'][jj] >= be
    check('Sec. V-D, other five meshes: band error / E', '1.8-2.8', f'{min(fr):.1f}-{max(fr):.1f}')
    check('Sec. V-D, ... bar contains the band error on', '1', str(cov))
    kap = ge = 0; bad = []; never = True; nar = []
    for a, pref in (('3A', 'p3_k1.5000'), ('3B', 'p3_k1.5225')):
        Qs = [dict((round(k, 7), s) for k, s in sweep_points(f)) for f in sorted(glob.glob(os.path.join(F, 'band_rom', pref + '_mesh*.json')))]
        bn = [k for k in Qs[0] if 1.47749 < k < 1.52251]
        E = [max(np.abs(q[k] - RD[k]).max() for k in bn) for q in Qs]
        dd = [np.nan] + [max(np.abs(Qs[i][k] - Qs[i - 1][k]).max() for k in bn) for i in range(1, len(Qs))]
        never &= min(dd[1:]) >= T
        i = int(np.argmin(dd[1:])) + 1; nar.append((dd[i], E[i]))
        for j in range(3, len(Qs)):
            U = c(1.3) * max(dd[j - 2:j + 1]); ge += 1; kap += U >= E[j]
            if U < E[j]:
                bad.append((E[j], U))
        check(f'Sec. V-D, meshes of the third-order run within the first budget, {a}', 14, len(Qs))
    check('Sec. V-D, bar over the sweep contains the largest passband error', '20 of 22', f'{kap} of {ge}')
    check('Sec. V-D, exceptions: error and bars', '0.68, 0.49 and 0.59', f'{bad[0][0]:.2f}, {min(u for _, u in bad):.2f} and {max(u for _, u in bad):.2f}' if len({round(e, 2) for e, _ in bad}) == 1 else str(bad))
    check('Sec. V-D, usual criterion over the sweep never satisfied', 'True', str(never))
    check('Sec. V-D, smallest change over the passband; error at that mesh', '0.024; 0.74-0.77', f'{min(x[0] for x in nar):.3f}; {min(x[1] for x in nar):.2f}-{max(x[1] for x in nar):.2f}')


# ====================================================================== sharp resonators
def sharp_checks():
    print('== Section V-D: resonators with loaded Q of 2212 and 8891')
    D = os.path.join(DATA, 'sharp_resonators')
    refs = {w: load_json(os.path.join(D, f'reference_{w}.json')) for w in ('0.16_0.08', '0.2_0.1')}
    check('Sec. V-D, loaded quality factors', '2212 and 8891', f'{refs["0.2_0.1"]["settings"]["b"]["Q"]:.0f} and {refs["0.16_0.08"]["settings"]["b"]["Q"]:.0f}')
    tot = cov = d10 = d05 = d02 = 0; mE = 9; nrun = 0
    for f in sorted(glob.glob(os.path.join(D, 'runs', '*.jsonl'))):
        w = os.path.basename(f).split('_p')[0]; L = load_jsonl(f); g = L[0]['growth']; ref = complex_S(refs[w]['settings']['b']['S'])
        S = [complex_S(x['S']) for x in L if 'S' in x]; r = make_run([1] * len(S), [1] * len(S), S, ref); nrun += 1
        mE = min(mE, r['E'].min()); U = [error_bar(r, g, j) for j in range(3, len(S))]; tot += len(U); cov += sum(u >= e for u, e in zip(U, r['E'][3:]))
        j = next((j for j, u in enumerate(U) if u < 0.10), None); d10 += j is not None and r['E'][j + 3] > 0.10; d05 += min(U) < 0.05; d02 += min(U) < 0.02
    check('Sec. V-D, runs on the two structures', 12, nrun)
    check('Sec. V-D, E above 0.4 on every mesh', 'True', str(mE > 0.4))
    check('Sec. V-D, bar at a single frequency contains E', '20 of 158', f'{cov} of {tot}')
    check('Sec. V-D, rule with T = 0.02 or 0.05 stops', '0', str(d02 + d05))
    check('Sec. V-D, rule with T = 0.10: false stops', '9', str(d10))
    n = 0; above2 = True; usual = False; shift = 0; coarse = []; at_res = []
    for w, wf in (('0.16', '0.16_0.08'), ('0.2', '0.2_0.1')):
        F = sorted(glob.glob(os.path.join(D, 'sweep_runs', f'sweep_{w}_mesh*.json.gz'))); J = [load_json(f) for f in F]
        kk = np.array([p['k0a_over_pi'] for p in J[0]['points']]); S = np.array([[complex_S(p['S']) for p in j['points']] for j in J])
        kr = refs[wf]['settings']['b']['kr']; bw = kr / refs[wf]['settings']['b']['Q']
        dd = [np.nan] + [np.abs(S[i] - S[i - 1]).max() for i in range(1, len(S))]
        usual |= min(dd[1:]) < T; n += len(S) - 3; above2 &= all(c(1.3) * max(dd[j - 2:j + 1]) >= 2 for j in range(3, len(S)))
        shift = max(shift, max(abs(kk[np.argmax(np.abs(s[:, 2]))] / refs[wf]['settings']['a']['kr'] - 1) * 100 for s in S))
        rp = load_json(os.path.join(D, f'sweep_reference_{w}.json'))   # reference at selected points of the sweep (code/reference/sharp_sweep_reference.py)
        ii = [p['index'] for p in rp['points']]; Sref = np.array([complex_S(p['S']) for p in rp['points']])
        at_res += [float(np.abs(s[ii] - Sref).max()) for s in S]       # largest error of the sweep on every mesh
        a = int(round(0.9 * bw / (kk[1] - kk[0])))            # sub-sampling with a step of about 0.9 bandwidths
        for o in range(0, a, max(1, a // 10)):
            s = S[:, o::a]; d2 = [np.nan] + [np.abs(s[i] - s[i - 1]).max() for i in range(1, len(s))]
            coarse += [c(1.3) * max(d2[j - 2:j + 1]) for j in range(3, len(s))]
    check('Sec. V-D, sweep of +-1%: bar larger than two in all passes', '25', str(n) if above2 else 'not all')
    check('Sec. V-D, sweep of +-1%: usual criterion never satisfied', 'True', str(not usual))
    check('Sec. V-D, the mesh shifts the resonance by up to', '0.34%', f'{shift:.2f}%')
    check('Sec. V-D, step of 0.9 bandwidths: bar above 1.3 in every pass', 'True', str(min(coarse) > 1.3))
    check(f'Sec. V-D, largest error of the sweep, {len(at_res)} meshes', '0.70-1.04', f'{min(at_res):.2f}-{max(at_res):.2f}')


# ====================================================================== EMerge
def emerge_checks(Y):
    print('== Section VI: independent program (EMerge 3.0.10), Table VII')
    D = os.path.join(DATA, 'emerge'); ref = reference_S(); M = {}
    for a in sorted(Y):
        L = load_jsonl(os.path.join(D, 'census', a + '.jsonl')); P = [r for r in L if 'S' in r]
        M[a] = make_run([r['n_tetrahedra'] for r in P], [r['unknowns'] for r in P], [complex_S(r['S']) for r in P], ref[a])
    check('Sec. VI, runs; meshes in the 120 runs', '120; 1918', f'{len(M)}; {sum(len(k["N"]) for k in M.values())}')
    check('Sec. VI, budget of 250 000 unknowns respected', 'True', str(max(k['nd'][-1] for k in M.values()) <= 250000))
    # pilot rate of the slowest family -> divisor c'
    pr = {}
    pref = {r['structure_id']: complex_S([float(r[k]) for k in ('S11_re', 'S11_im', 'S12_re', 'S12_im', 'S21_re', 'S21_im', 'S22_re', 'S22_im')]) for r in read_csv(os.path.join(D, 'pilot', 'reference_S.csv'))}
    for f in sorted(glob.glob(os.path.join(D, 'pilot', '*.jsonl'))):
        L = load_jsonl(f); P = [r for r in L if 'S' in r]; a = L[0]['id'][:2]
        N = np.array([r['unknowns_free'] for r in P], float); E = np.array([np.abs(complex_S(r['S']) - pref[a]).max() for r in P])
        pr[a] = -np.polyfit(np.log(N[-6:]), np.log(E[-6:]), 1)[0]
    check('Sec. VI, pilot structures not in the census', 17, len(pr))
    fam = {f: np.median([v for a, v in pr.items() if a[0] == f]) for f in 'PKRD'}
    slow = min(fam, key=fam.get)
    check(f'Sec. VI, median rate of the slowest pilot family, about 0.445 (found {fam[slow]:.4f}, family {slow})', 'True', str(abs(fam[slow] - 0.445) < 0.002))
    c2 = (4 / 3) / (1.3 ** 0.445 - 1)
    check('Sec. VI, divisor with the measured rate', '10.8', f'{c2:.1f}')
    check('Sec. VI, required mean rate lowered from q* to', '0.45 to 0.31', f'{q_star(1.3):.2f} to {np.log(1 + 3 / c2) / (3 * np.log(1.3)):.2f}')

    def es(Tt, tol, n, fams='PKRD', m=99):
        J = {a: next((j for j in range(n, min(m, len(k['N']))) if k['d'][j - n + 1:j + 1].max() < tol), None) for a, k in M.items() if a[0] in fams}
        J = {a: j for a, j in J.items() if j is not None}
        return sum(M[a]['E'][j] > Tt for a, j in J.items()), len(J), J
    KU = [(T, 1), (T, 3), (T / c(1.3), 3), (T / c2, 3)]
    P7 = {'P': '29/30 & 27/30 & 3/18 & 0/12', 'K': '18/30 & 11/30 & 0/29 & 0/27', 'R': '24/24 & 17/17 & 0/2 & 0/1', 'D': '3/30 & 1/30 & 0/30 & 0/30'}
    for f, pr_ in P7.items():
        check(f'Table VII, family {f}', pr_, ' & '.join('%d/%d' % es(T, e, n, f)[:2] for e, n in KU))
    t_ = [es(T, e, n)[:2] for e, n in KU]
    check('Table VII, all', '74/114 & 56/107 & 3/79 & 0/70', ' & '.join('%d/%d' % x for x in t_))
    check('Table VII, share', '65% & 52% & 3.8% & 0%', f'{pct(*t_[0])} & {pct(*t_[1])} & {pct(*t_[2], 1)} & {pct(*t_[3])}')
    ub = [100 * upper95(*x) for x in t_]
    check('Table VII, upper 95% bound', '72% & 61% & 9.5% & 4.2%', f'{ub[0]:.0f}% & {ub[1]:.0f}% & {ub[2]:.1f}% & {ub[3]:.1f}%')
    x, n, _ = es(T, T, 1, m=6)
    check('Sec. VI, default limit of six passes: runs that stop, false', '105, 65', f'{n}, {x}')
    h = [k['E'][j] > k['d'][j] for k in M.values() for j in range(1, len(k['N']))]
    check('Sec. VI, E > dS in the passes', '95%', f'{100 * np.mean(h):.0f}%')
    x, n, J = es(T, T / c(1.3), 3)
    ratio = [(M[a]['E'][j] / T, np.log(M[a]['E'][j - 3] / M[a]['E'][j]) / (3 * np.log(1.3))) for a, j in J.items() if M[a]['E'][j] > T]
    check('Sec. VI, the three false stops are thin windows', '3 thin windows', f'{sum(a[0] == "P" for a, j in J.items() if M[a]["E"][j] > T)} thin windows')
    check('Sec. VI, largest error of the false stops', '2.6 T', f'{max(r for r, _ in ratio):.1f} T')
    check('Sec. VI, expected at most (Eq. (5) with a mean rate of 0.35)', '1.4 T', f'{3 / c(1.3) / (1.3 ** (3 * 0.35) - 1):.1f} T')
    check('Sec. VI, mean rate in the three false stops', '0.06, 0.25 and 0.29', '{:.2f}, {:.2f} and {:.2f}'.format(*sorted(q for _, q in ratio)))
    v = [es(q, q / c(1.3), 3)[:2] for q in (0.05, 0.03, 0.01)]
    check('Sec. VI, rule at T = 0.05, 0.03, 0.01', '8 of 103 (7.8%), 9 of 96 (9.4%) and 1 of 63 (1.6%)', '{} of {} ({:.1f}%), {} of {} ({:.1f}%) and {} of {} ({:.1f}%)'.format(*sum(((x, n, 100 * x / n) for x, n in v), ())))
    check('Sec. VI, false stops at 0.03 that are thin windows', '7 of the 9', f'{es(0.03, 0.03 / c(1.3), 3, "P")[0]} of the {es(0.03, 0.03 / c(1.3), 3)[0]}')
    v = [es(q, q / c2, 3)[:2] for q in (0.05, 0.03, 0.01)]
    check("Sec. VI, divisor 10.8 at T = 0.05, 0.03, 0.01", '2 of 96, 2 of 78 and 0 of 50', '{} of {}, {} of {} and {} of {}'.format(*sum(v, ())))
    w = [es(q, q / c2, 3)[:2] for q in (0.05, 0.03, 0.02, 0.01)]
    check('Sec. VII, share with the measured rate in the coefficient, at most', '2.6%', f'{max(100 * x / n for x, n in w):.1f}%')
    w = [es(q, q / c(1.3), 3)[:2] for q in (0.05, 0.03, 0.01)]
    check('Sec. VII, rule at the other tolerances, at most', '9.4%', f'{max(100 * x / n for x, n in w):.1f}%')
    hz = {}
    for f in 'PR':
        hz[f] = np.median([q for q in (rate(k)[0] for a, k in M.items() if a[0] == f) if q is not None])
    check('Sec. VI, median rate of thin windows and resonators', '0.46 and 0.49', f'{hz["P"]:.2f} and {hz["R"]:.2f}')
    n_ = a_ = 0
    for k in M.values():
        for j in range(3, len(k['N'])):
            if k['E'][j] > T:
                n_ += 1; a_ += np.log(k['E'][j - 3] / k['E'][j]) / (3 * np.log(1.3)) < q_star(1.3)
    check('Sec. VI, mean rate below q* in passes with E > T', '45%', f'{100 * a_ / n_:.0f}%')
    A_ = [k for a, k in M.items() if a not in J]; U_ = [(k['E'][-1], error_bar(k, 1.3, len(k['N']) - 1)) for k in A_]; o_ = [x for x in U_ if x[1] < x[0]]
    check('Abstract / Sec. VI, bar contains E in the runs that exhaust the budget', '40 of 41', f'{len(U_) - len(o_)} of {len(U_)}')
    check('Sec. VI, the exception: error and bar', '0.036 and 0.030', f'{o_[0][0]:.3f} and {o_[0][1]:.3f}')
    Jm = {a: next((j for j in range(3, len(k['N'])) if k['d'][j - 2:j + 1].max() < T / c(min(k['N'][j - i] / k['N'][j - i - 1] for i in range(3)))), None) for a, k in M.items()}
    Jm = {a: j for a, j in Jm.items() if j is not None}
    check('Sec. VII-A, EMerge with the smallest ratio of the last three passes', '5 of 81', f'{sum(M[a]["E"][j] > T for a, j in Jm.items())} of {len(Jm)}')
    check('Sec. VII-A, EMerge meshes grow by (median)', '1.31', f'{np.median([k["N"][j] / k["N"][j - 1] for k in M.values() for j in range(1, len(k["N"]))]):.2f}')
    # filter in EMerge
    R81 = {round(k, 6): s for k, s in sweep_points(os.path.join(DATA, 'filter', 'reference_sweep_81.json'))}
    last = []; six = []; tp = kp = 0; none = True
    for kk in ('1.5', '1.5225'):
        P = [r for r in load_jsonl(os.path.join(D, 'filter', f'filter_k{kk}.jsonl')) if 'S' in r]; ref_ = R81[min(R81, key=lambda k: abs(k - float(kk)))]
        r = make_run([x['n_tetrahedra'] for x in P], [x['unknowns'] for x in P], [complex_S(x['S']) for x in P], ref_)
        last.append(r['E'][-1]); six.append(r['E'][5]); none &= all(stop(r, e, n) is None for e, n in KU) and r['nd'][-1] <= 600000
        tp += len(P) - 3; kp += sum(error_bar(r, 1.3, j) >= r['E'][j] for j in range(3, len(P)))
    check('Sec. VI, filter: no rule satisfied within 600 000 unknowns', 'True', str(none))
    check('Sec. VI, filter: true error of the last meshes', '0.22 and 0.17', f'{last[0]:.2f} and {last[1]:.2f}')
    check('Sec. VI, filter: bar contains E in all passes', '32', f'{kp}' if kp == tp else f'{kp} of {tp}')
    check('Sec. VI, filter: error after the default six passes', '1.13 and 0.88', f'{six[0]:.2f} and {six[1]:.2f}')


if __name__ == '__main__':
    sys.exit(1 if main() else 0)
