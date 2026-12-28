# Census of 720 adaptive runs · Protocol · 27 December 2026

*English translation of the Turkish original. The translation is faithful; notes of the translator are in square brackets. File names refer to the project archive; their counterparts in this package are given in brackets.*

This file, `kod/uret.py` and `kod/analiz.py` were committed to Git before any finite element solution was computed on any of the new structures [package: `code/reference/generate_structures.py`, `code/frozen_analysis.py`]. The rules, thresholds and criteria do not change when the results are seen. If a change is needed, it is added as a new section with its reason and time.

## Question
If the adaptive finite element solution is stopped when ΔS < T is seen, in how many structures does the discretization error of S exceed T? Does a simple rule (ΔS below T/7 in three consecutive passes) remove the false confidence?

## Structures
- 4 families × 30 new geometries: P thin window, K thick window, R resonator of two windows, D dielectric block. Random seed `[20261227, family index]`, ranges in `kod/uret.py`.
- Every geometry is solved at one frequency. In family R in turn at resonance, at the upper half-power point and off resonance (three bandwidths away).
- Rejection only before the FEM and only for these reasons: no resonance found, Q outside 10–200, a difference above 5·10⁻⁴ between two separate settings of the reference. The rejected candidates are in the field `red` of `veri/yapi_*.json` [package: `rejected` in `data/census/structures.json`].
- The 16 earlier geometries do not take part in this test, because the number 7 was chosen by looking at them.

## Configurations (720 runs)
| Stage | Order | Growth g | Initial mesh | Unknowns at most | Runs |
|---|---|---|---|---|---|
| A | 2 | 1.30 | regular | 250 000 | 120 |
| B | 2 | 1.15 and 1.60 | regular | 250 000 | 240 |
| C | 2 | 1.30 | half size | 250 000 | 120 |
| D | 1 and 3 | 1.30 | regular | 300 000 and 180 000 | 240 |

Reference: aperture integral equation for P, K, R, mode matching for D. Both are formulations independent of the FEM. Error = largest difference of the four complex S entries, relative to the reference solution.

## Frozen rules
1. single ΔS < T
2. ΔS < T in three consecutive passes
3. **candidate:** ΔS < T/7 in three consecutive passes
4. **candidate adapted to the growth:** ΔS < T/c(g) in three consecutive passes, c(g) = (4/3)/(g^(2/3) − 1). Values 13.65 (g = 1.15), 6.98 (1.30), 3.62 (1.60)
5. Rule A (factor of two): U = 2D/(g^(2/3) − 1) < T, D the largest of the last three ΔS, at least three ΔS [translator: the original names the AI tool that suggested this rule as a critical reader; the article calls it "the stricter rule of the protocol with a factor of two"]

Primary target T = 0.02. Secondary targets 0.05, 0.03 and 0.01.

## Decision criteria (T = 0.02, second order)
- **H1, measurement.** If at g = 1.30 the error exceeds T in at least one third of the structures that stop with rule 1, the main claim stands. If it stays below, the main claim falls.
- **H2, simple rule.** If at g = 1.30 the false confidence in the structures that stop with rule 3 is at most 5 % in total and at most 10 % in each family, the rule is recommended. If the share exceeds 10 % in a family, it is not recommended for that family.
- **H3, adaptation to the growth.** At g = 1.15 and 1.60 the criterion of H2 applies to rule 4 without change. Expectation: at g = 1.15 the fixed T/7 gives false confidence, rule 4 does not.
- If fewer than 20 structures of a family can stop, "cannot be decided" is written for that family. The share of structures that cannot stop is given separately for every rule.
- 0 false in 30 structures means at most 9.5 % false confidence with one-sided 95 % confidence. 0 in 120 means at most 2.5 %. The results are written together with this bound; "safe" is not written.

## Secondary outputs
Magnitude error, first and third order, half-size initial mesh, element factor required by the rule T/7, distribution of E/T. These are exploratory and not decision criteria.

## Check of the reference
Every structure that stops with rule 3 but whose error exceeds T, and the first three structures of each family in fixed order (01, 02, 03), are also solved with hp-FEM. If the reference turns out wrong, the structure is not dropped; its reference is corrected and both results are written.

## Execution
Windows (i7-10710U, six workers, one thread each), NGSolve 6.2.2608. The same code was compared on the Mac and on Windows for four structures: in all 63 common passes the number of elements is the same, the largest S difference is 5.7·10⁻¹³ (`kiyas_win/`). The jobs run in a mixed order of the four families by structure number. A failed or incomplete run is run again and not left out.

## Addendum 1 · 27 December, before the FEM runs started
- The code makes at most 40 passes in a run. The runs at g = 1.15 can therefore end before 250 000 unknowns, at about 190 000. The share "cannot stop" is written together with this budget.

## Addendum 2 · 27 December 03.31, before the FEM runs started
After the search for prior work, three comparison rules were added without changing the decision criteria. They count as secondary.
- single ΔS < T/2. The scale recommended in an application article (Srivastava et al., Signal Integrity Journal, 2024).
- ΔS < T/2 in three consecutive passes.
- single ΔS < T/7. Separates whether the condition of three passes or the threshold of one seventh does the work.

Justification of rule 4: since the S error is bounded from above by the product of two field errors, and since on the best adaptive mesh the field error is N^(−min(p/3, λ)), the asymptotic rate of S is at least N^(−2/3) for p ≥ 1 and λ ≥ 1/2. c(g) is the product of the Richardson coefficient of this slowest rate and the safety factor 4/3. It is a special case of a known convergence estimate (GCI) and is not presented as a new formula.

## Addendum 3 · 27 December 06.07, after stage A was seen, before the corrected runs
**Code error.** `kod/fem3.py` also treated the metal frame as open in sheets of zero thickness whose window exceeded half of the cross section. In these structures the FEM solved a guide without the sheet (|S11| ≈ 10⁻⁷).
- **How it was seen:** in three structures ΔS went to zero while the difference from the reference stayed constant at 0.21–0.53.
- **Extent:** `kod/etiket_denet.py` computed the metal area in the 49 structures with thin sheets. Only P04, P21 and P22 are wrong. With the old code the face labels of the other 117 structures and of the earlier 16 structures are correct (`veri/etiket_denet.txt`).
- **Correction:** a face is treated as open if its area and centre are those of the window. The code on Windows was changed at 06.06. The B, C and D runs of these three structures had not started.
- **Re-run:** the three A runs are repeated on the Mac with the corrected code. The faulty records stay in `veri/hatali/` [package: `data/census/faulty_passes.csv`, `faulty_runs.csv`].
- **Unchanged:** structures, references, rules, thresholds and decision criteria. Both results (with the three faulty records and corrected) are written.

## Addendum 4 · 27 December 16.53, after the 720 runs were seen, before the new runs: larger budget for the resonator family
**Reason.** At second order and g = 1.30 only 11 of the 30 structures of family R reached rule 4 with 250 000 unknowns; since the criterion requires at least 20, no decision was possible. Estimate from the last passes of the existing runs: for the 19 structures that cannot stop, the median additional element factor needed is 5.6.
- **Run:** only these 19 structures, second order, g = 1.30, the same code (fem3.py SHA-256 acf0be2d…), the same initial mesh. Budget of unknowns **1 600 000** instead of 250 000. The run ends when rule 4 is satisfied for T = 0.02 or when the budget is exhausted (`kod/ek_R.py`) [package: `code/fem/run_census.py --budget 1600000 --stop-rule`].
- **Unchanged:** structures, references, T, rule 4 and c(g), the family criterion (at least 20 stopped, false confidence at most 10 %).
- **Verdict:** if 20 or more of the 30 structures stop with the large budget, the criterion is applied, passed or failed. If fewer than 20, "cannot be decided" stays. All three results are written; the two budgets are given side by side. Structures or thresholds are not changed and repeated.
- **Check:** the first passes of the new run must give the same number of elements and the same S (difference < 10⁻⁹) as the old run.
- This stage was not in the first protocol; in the article it is described as "a budget extension added afterwards".
