"""Runs the EMerge census for one structure (recording mode, budget 250 000 unknowns, 2 threads) or the filter.

Usage:
  python run_emerge_census.py P01            -> P01.jsonl          (skipped if a complete file exists)
  python run_emerge_census.py filter 1.5     -> filter_k1.5.jsonl  (budget 600 000 unknowns, 4 threads)
The stopping rules are evaluated afterwards on the recorded sequence (reproduce_tables.py, Section VI).
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import emerge_driver as em   # noqa: E402

if __name__ == '__main__':
    if sys.argv[1] == 'filter':
        kk = float(sys.argv[2]); out = f'filter_k{sys.argv[2]}.jsonl'
        d = json.load(open(os.path.join(em.DATA, 'filter', 'design.json')))['structure']
        R = em.adapt(d, kk, out, name='F', recording=True, budget=600000, nthreads=4)
    else:
        name = sys.argv[1]; out = f'{name}.jsonl'
        if os.path.exists(out) and '"end"' in open(out).read().splitlines()[-1]: sys.exit()
        if os.path.exists(out): os.rename(out, out + '.partial')
        S = json.load(open(os.path.join(em.DATA, 'census', 'structures.json')))
        y = next(s for fam in S.values() for s in fam['structures'] if s['id'] == name)
        R = em.adapt(y['geometry'], y['k0a_over_pi'], out, name=name, recording=True, budget=250000, nthreads=2)
    print(out, 'passes', len(R), 'unknowns', R[-1]['unknowns'], flush=True)
