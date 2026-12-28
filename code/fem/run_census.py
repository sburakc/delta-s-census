"""Driver of the census: one adaptive run for one structure, order and configuration.

Every solved mesh is appended at once to a JSON-lines file (robust against interruptions): a header line, one line per
pass, and an end line. The fields are those of data/census/passes.csv and runs.csv (see DATA_CARD.md).

Usage:
  python run_census.py P01 2                       second order, g = 1.30, regular initial mesh, budget 250 000
  python run_census.py P01 2 --growth 1.15         configuration g = 1.15
  python run_census.py P01 2 --fine                fine start (initial mesh size halved)
  python run_census.py P01 1 --budget 300000       first order (budget of Table I: 300 000)
  python run_census.py R05 2 --budget 1600000 --stop-rule    resonator extension: stops when rule (4) holds for T = 0.02
  python run_census.py P01 2 --max-passes 6        short test run
Budgets of Table I: first order 300 000, second order 250 000, third order 180 000 unknowns. Time limit 2 h per run.
The census was run on Windows (Intel Core i7-10710U), one thread per run; the same code gives the same meshes and S on macOS.
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np                      # noqa: E402
import fem_adaptive as fem             # noqa: E402

DATA = os.path.normpath(os.path.join(HERE, '..', '..', 'data'))


class Stop(Exception):
    pass


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('structure'); ap.add_argument('order', type=int)
    ap.add_argument('--growth', type=float, default=1.3); ap.add_argument('--budget', type=int, default=250000)
    ap.add_argument('--fine', action='store_true', help='initial mesh size halved')
    ap.add_argument('--time-limit', type=float, default=7200); ap.add_argument('--max-passes', type=int, default=40)
    ap.add_argument('--stop-rule', action='store_true', help='stop when three consecutive passes have dS < T/c(g), T = 0.02')
    ap.add_argument('--out', default=None, help='output file (default: <structure>_p<order>[suffix].jsonl in the current folder)')
    a = ap.parse_args()
    S = json.load(open(os.path.join(DATA, 'census', 'structures.json')))
    y = next(s for fam in S.values() for s in fam['structures'] if s['id'] == a.structure)
    d = y['geometry']; k0 = y['k0a_over_pi'] * np.pi; lam = 2 * np.pi / k0
    suffix = ('_h5' if a.fine else '') + {1.15: '_g115', 1.6: '_g160'}.get(a.growth, '')
    out = a.out or f'{a.structure}_p{a.order}{suffix}.jsonl'
    maxh = (0.5 if a.fine else 1.) * min(.6, lam / (5 if a.order == 1 else 3) / d.get('eps_r', 1.)**.25)
    thr = 0.02 * (a.growth**(2 / 3) - 1) / (4 / 3)
    fo = open(out, 'w'); fo.write(json.dumps(dict(header=1, id=a.structure, order=a.order, growth=a.growth, indicator='full', marking='fixed_growth', k0=k0, geometry=d, unknown_budget=a.budget)) + '\n'); fo.flush()
    t0 = time.time(); seq = []; reason = 'budget'

    def log(r):
        r['elapsed_s'] = round(time.time() - t0, 1); fo.write(json.dumps(r) + '\n'); fo.flush(); seq.append(np.array([complex(*z) for z in r['S']]))
        if a.stop_rule and len(seq) > 3 and all(np.abs(seq[-i] - seq[-i - 1]).max() < thr for i in (1, 2, 3)): raise Stop
    try:
        R = fem.adapt(d, k0, a.order, g=a.growth, unknown_budget=a.budget, time_limit=a.time_limit, max_passes=a.max_passes, kind='full', log=log, marking='fixed_growth', maxh=maxh)
    except Stop:
        reason = 'rule'
    fo.write(json.dumps(dict(end=1, end_reason=reason, number_of_passes=len(seq), time_s=round(time.time() - t0, 1), peak_memory_GB=fem.peak_memory_gb())) + '\n'); fo.close()
    print(out, 'passes', len(seq))


if __name__ == '__main__':
    main()
