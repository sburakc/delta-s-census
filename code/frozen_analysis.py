"""Analysis of the census as frozen in the protocol of 27 December 2026 (protocol/census_protocol_2026-12-27.md).

The rules, tolerances and criteria were fixed before the first finite element run and are not changed after the results.
For every order, configuration and tolerance the script prints, for each rule: false stops / stopped runs, the one-sided 95 %
Clopper-Pearson upper bound, the number of false stops measured on the magnitudes only, the family breakdown
(false / stopped / all), the median element factor relative to the usual stop and the median E/T at the stop.

Usage: python code/frozen_analysis.py   (from the package folder; numpy and scipy)
"""
import os
import sys

sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')))
import numpy as np                                                       # noqa: E402
from census_data import c, load_census, reference_S, stop, upper95      # noqa: E402

TOLERANCES = (.02, .05, .03, .01)          # primary T = 0.02, secondary 0.05, 0.03, 0.01
CONFIGS = {'g=1.30': (1.3, 'p{p}'), 'g=1.15': (1.15, 'g1.15'), 'g=1.60': (1.6, 'g1.60'), 'fine start': (1.3, 'p2_fine')}


def rule_A(k, T):
    """rule 5 of the protocol: U = 2 D/(g^(2/3) - 1) < T with D the largest of the last three dS, measured g"""
    for j in range(3, len(k['d'])):
        g = (k['N'][j] / k['N'][j - 3])**(1 / 3)
        if k['d'][j] < T and 2 * k['d'][j - 2:j + 1].max() / (g**(2 / 3) - 1) < T: return j


RULES = {'one dS<T': lambda k, T, g: stop(k, T, 1), 'three dS<T': lambda k, T, g: stop(k, T, 3),
         'three dS<T/7': lambda k, T, g: stop(k, T / 7, 3), 'three dS<T/c(g)': lambda k, T, g: stop(k, T / c(g), 3),
         'rule A (factor two)': lambda k, T, g: rule_A(k, T), 'one dS<T/2': lambda k, T, g: stop(k, T / 2, 1),
         'three dS<T/2': lambda k, T, g: stop(k, T / 2, 3), 'one dS<T/7': lambda k, T, g: stop(k, T / 7, 1)}


def main():
    runs = load_census(); ref = reference_S()
    for (a, cfg), k in runs.items():
        k['Eg'] = np.abs(np.abs(k['S']) - np.abs(ref[a])).max(axis=1)   # error of the magnitudes only
    print('runs', len(runs), 'structures', len({a for a, _ in runs}), 'c(g)', {g: round(c(g), 2) for g in (1.15, 1.3, 1.6)})
    for p in (2, 1, 3):
        for name, (g, key) in CONFIGS.items():
            cfg = key.format(p=p)
            if p != 2 and cfg != f'p{p}': continue
            Q = {a: k for (a, cf), k in runs.items() if cf == cfg}
            print(f'\n### order {p}, {name}, {len(Q)} structures')
            for T in (TOLERANCES if p == 2 else TOLERANCES[:1]):
                for rn, f in RULES.items():
                    J = {a: f(k, T, g) for a, k in Q.items()}; D = [a for a in J if J[a]]; wrong = [a for a in D if Q[a]['E'][J[a]] > T]; mag = sum(Q[a]['Eg'][J[a]] > T for a in D)
                    fam = ' '.join(f"{A}:{sum(a[0] == A for a in wrong)}/{sum(a[0] == A for a in D)}/{sum(a[0] == A for a in Q)}" for A in 'PKRD')
                    fac = [Q[a]['N'][J[a]] / Q[a]['N'][stop(Q[a], T, 1)] for a in D if stop(Q[a], T, 1)]
                    print(f"  T={T:<5}{rn:22s} false/stopped {len(wrong):3d}/{len(D):3d} (95% bound {upper95(len(wrong), max(1, len(D))):.3f}) magnitudes {mag:3d} | family false/stopped/all {fam} | element factor {np.median(fac) if fac else 0:.1f} | median E/T {np.median([Q[a]['E'][J[a]] / T for a in D]) if D else 0:.2f}")


if __name__ == '__main__':
    main()
