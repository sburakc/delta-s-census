"""Apply the stopping rule of the article to your own adaptive run.

You need the values of dS that your solver prints after every pass (the largest change of the complex S-parameters
between two passes) and either the growth setting g of the refinement (for example 1.30 for 30 % per pass) or the
element counts of the meshes. Nothing else.

Rule (Eq. (4)):  stop at the first pass j with  max(dS_{j-2}, dS_{j-1}, dS_j) < T / c(g),  c(g) = (4/3)/(g^(2/3) - 1).
Error bar (Eq. (7)), for runs that end before the rule holds:  U_j = c(g) max(dS_{j-2}, dS_{j-1}, dS_j).
Condition (Eq. (6)): the rule is correct whenever the error decreased in the last three passes at a mean rate of at least
q* = ln(1 + 3/c(g)) / (3 ln g) <= 1/2 (rate measured against the number of elements N).

Examples
  python try_the_rule.py --growth 1.3 --T 0.02 --dS 0.024 0.029 0.009 0.008 0.012 0.0049 0.0053 0.0043 0.0024 0.0013 0.0027
  python try_the_rule.py --csv examples/thick_window_run.csv --T 0.02 --growth 1.3
  python try_the_rule.py --csv my_run.csv --T 0.01            (g from the element counts: smallest ratio of the last three passes)
  python try_the_rule.py --growth 1.3 --rate 0.45 --dS ...    (measured rate of your solver, if below 2/3; Sec. VII-A)
CSV columns: pass, elements (optional if --growth is given), dS (empty in the first row), true_error (optional, for testing).
"""
import argparse
import csv
import math
import sys


def c_of(g, rate=2 / 3):
    """calibrated divisor; the reference rate is the smaller of 2/3 and a measured rate"""
    q = min(2 / 3, rate)
    return (4 / 3) / (g ** q - 1)


def q_star(g, c):
    return math.log(1 + 3 / c) / (3 * math.log(g))


def evaluate(dS, T, g=None, elements=None, rate=2 / 3):
    """dS[0] is None (first mesh). Returns a dict with the decision at every pass from the fourth mesh on."""
    rows = []
    stop_at = None
    for j in range(3, len(dS)):
        last3 = dS[j - 2:j + 1]
        if g is not None:
            gj = g
        else:
            gj = min(elements[j - i] / elements[j - i - 1] for i in range(3))   # smallest ratio of the last three passes
        cj = c_of(gj, rate)
        U = cj * max(last3)
        ok = max(last3) < T / cj
        rows.append(dict(passno=j + 1, g=gj, c=cj, threshold=T / cj, U=U, satisfied=ok))
        if ok and stop_at is None:
            stop_at = j
    first_usual = next((j for j in range(1, len(dS)) if dS[j] < T), None)
    return rows, stop_at, first_usual


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--T', type=float, default=0.02, help='error that the design can tolerate (default 0.02)')
    ap.add_argument('--growth', type=float, help='growth setting of the refinement, e.g. 1.3 for 30 %% per pass')
    ap.add_argument('--dS', type=float, nargs='+', help='dS of the passes 2, 3, ... in order (the first mesh has no dS)')
    ap.add_argument('--elements', type=float, nargs='+', help='element counts of the meshes 1, 2, ... (used if --growth is not given)')
    ap.add_argument('--csv', help='CSV file with columns pass, elements, dS[, true_error]')
    ap.add_argument('--rate', type=float, default=2 / 3, help='measured rate of your solver (used only if it is below 2/3)')
    a = ap.parse_args()
    E = None
    if a.csv:
        R = list(csv.DictReader(open(a.csv, newline='')))
        dS = [None] + [float(r['dS']) for r in R[1:]]
        elements = [float(r['elements']) for r in R] if R and 'elements' in R[0] and R[0]['elements'] else None
        E = [float(r['true_error']) for r in R] if R and 'true_error' in R[0] and R[0]['true_error'] else None
    else:
        if not a.dS: ap.error('give --dS or --csv')
        dS = [None] + a.dS
        elements = a.elements
    if a.growth is None and not elements: ap.error('give --growth or the element counts')
    if elements is not None and len(elements) != len(dS): ap.error('one element count per mesh is needed (first mesh included)')
    if len(dS) < 4: ap.error('at least four meshes (three values of dS) are needed')
    rows, j, j1 = evaluate(dS, a.T, a.growth, elements, a.rate)
    g0 = a.growth if a.growth else rows[-1]['g']
    c0 = c_of(g0, a.rate)
    print(f'T = {a.T}, g = {g0:.3f}' + (' (setting)' if a.growth else ' (smallest ratio of the last three passes)') + f', c(g) = {c0:.2f}, threshold T/c(g) = {a.T / c0:.3g}, required mean rate q* = {q_star(g0, c0):.2f}')
    print(f"{'mesh':>4} {'dS':>9} {'max of last 3':>13} {'T/c(g)':>9} {'U = error bar':>13}  rule" + ('   true error' if E else ''))
    for i in range(len(dS)):
        r = next((x for x in rows if x['passno'] == i + 1), None)
        line = f"{i + 1:4d} {'' if dS[i] is None else f'{dS[i]:9.4g}':>9}"
        line += f" {max(dS[i - 2:i + 1]):13.4g} {r['threshold']:9.3g} {r['U']:13.4g}  {'yes' if r['satisfied'] else 'no'}" if r else ' ' * 39
        if E: line += f'   {E[i]:.4g}' + ('  (above T)' if E[i] > a.T else '')
        print(line)
    if j1 is not None:
        print(f'\nUsual criterion (one pass with dS < T) would stop at mesh {j1 + 1}' + (f', where the true error is {E[j1]:.3g} = {E[j1] / a.T:.1f} T.' if E else '.'))
    if j is not None:
        print(f'Rule (4) stops at mesh {j + 1}. Report the S-parameters of this mesh; the error is below T if the error decreased in the last three passes at a mean rate of at least {q_star(rows[j - 3]["g"], rows[j - 3]["c"]):.2f} (Eq. (6)).' + (f' True error there: {E[j]:.3g}.' if E else ''))
    else:
        r = rows[-1]
        print(f'Rule (4) is not satisfied. Report the error bar U = {r["U"]:.3g} with the S-parameters of the last mesh' + (f' (true error {E[-1]:.3g}).' if E else '.'))
        print('A bar larger than T means that the specification cannot be judged on this mesh. For sharp resonances evaluate dS over a sweep (Sec. V-D).')
    return 0


if __name__ == '__main__':
    sys.exit(main())
