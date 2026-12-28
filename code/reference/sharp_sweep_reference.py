"""Reference S of the two sharp resonators (loaded Q 2212 and 8891, Sec. V-D) at selected points of the +-1 % sweep.

The finite element sweeps (data/sharp_resonators/sweep_runs) have 2001 points. The reference is computed at every 40th
point, at every point within 8 bandwidths of the resonance, within 3 points of the transmission peak of every mesh,
and at the resonance frequency. Aperture integral equation with Nb = 10, M = 1000 (the setting 'a' of the reference files).
Output: data/sharp_resonators/sweep_reference_<w>.json (written during packaging; about 5 minutes on one core).
reproduce_tables.py uses it for the statement that the largest error of the sweep lies between 0.70 and 1.04.

Usage: python code/reference/sharp_sweep_reference.py
"""
import os
os.environ.update(OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
import glob
import gzip
import json
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np            # noqa: E402
import aperture_ie as ie      # noqa: E402

D = os.path.normpath(os.path.join(HERE, '..', '..', 'data', 'sharp_resonators'))

if __name__ == '__main__':
    for w, wh in (('0.16', '0.16_0.08'), ('0.2', '0.2_0.1')):
        A = json.load(open(os.path.join(D, f'reference_{wh}.json'))); d = A['geometry']; kr = A['settings']['a']['kr']; krb = A['settings']['b']['kr']; bw = kr / A['settings']['b']['Q']
        J = [json.load(gzip.open(f, 'rt')) for f in sorted(glob.glob(os.path.join(D, 'sweep_runs', f'sweep_{w}_mesh*.json.gz')))]
        k = np.array([p['k0a_over_pi'] for p in J[0]['points']]); S = np.array([[[complex(*z) for z in p['S']] for p in j['points']] for j in J])
        i0 = int(np.argmin(abs(k - krb))); peaks = [int(np.argmax(abs(s[:, 2]))) for s in S]
        sel = set(range(0, len(k), 40)) | {i for i in range(len(k)) if abs(k[i] - kr) < 8 * bw} | {i for t in peaks for i in range(max(0, t - 3), min(len(k), t + 4))} | {i0}
        sel = sorted(sel); t0 = time.time(); out = []
        for i in sel:
            Sr = np.asarray(ie.solve(d, float(k[i]) * np.pi, 10, 1000)).ravel(); out.append(dict(index=i, k0a_over_pi=float(k[i]), S=[[z.real, z.imag] for z in Sr]))
        json.dump(dict(geometry=d, Nb=10, M=1000, resonance_index=i0, points=out), open(os.path.join(D, f'sweep_reference_{w}.json'), 'w'))
        print(w, 'points', len(sel), f'{time.time() - t0:.0f} s', flush=True)
