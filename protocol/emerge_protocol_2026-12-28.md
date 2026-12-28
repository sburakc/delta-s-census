# Census in EMerge · Protocol (28 December 2026; frozen at the moment of the commit)

*English translation of the Turkish original. The translation is faithful; notes of the translator are in square brackets. File names refer to the project archive.*

This file, `kod/sayim.py` and `kod/say.py` are frozen in the same commit; the runs start after it. At the moment of the commit the 120 structures of the census and the filter have not been solved with EMerge.

## Question
Does the criterion of a single ΔS < 0.02 also mislead in a program that was not written by us and that uses this criterion by default? Does rule (4) also work there?

## Program
EMerge 3.0.10 (PyPI), source code not changed. Defaults of `adaptive_mesh_refinement`: convergence 0.02 (absolute change of the complex S), one pass, growth 0.3, mixed second-order element (20), initial resolution 0.33 λ. For the recording only the stop and the capping of S are switched off (same meshes and S, rapor.md §1). Budget 250 000 unknowns in total (the second-order budget of the census). The only correction is `align_modes` at the two ports. [package: `code/emerge/emerge_driver.py`, `run_emerge_census.py`]

## Structures
All 120 structures of the census (40 in the draft; enlarged before freezing because the runs are cheap). The references are the same as in the census and are not changed.

## Known before (before the runs; from the pilot structures, rapor.md)
- The E of EMerge decreases as N^−0.41…−0.64 in the pilots with metal edges (family medians P 0.445, K 0.56, R 0.55), slower than our code. The sufficient condition of rule (4) is q ≥ q* = 0.454. Family P is at the limit.
- Expectation therefore: rule (4) is under more strain here than in our code. According to Eq. (5), with a rate of 0.41, E ≤ 1.13 T at the stop; with 0.35, E ≤ 1.36 T: if a false stop occurs, the error is expected to exceed T only slightly.
- No stopping statistics were computed on the pilots.

## Rules (from the same recorded sequence, T = 0.02; also T = 0.05, 0.03, 0.01 secondary)
1. Default criterion: single ΔS < T.
2. Three consecutive ΔS < T.
3. **Rule (4):** three consecutive ΔS < T/c(1.30), c = 6.98. g is taken from the setting of the program.
4. Secondary rule "with the rate measured on the pilots": three consecutive ΔS < T/c', c' = (4/3)/(1.3^0.445 − 1) = 10.77. 0.445 is the median of the slowest family of the pilots; it is not changed according to the census data.
5. Error bar U = c(1.30)·max(last three ΔS), on the last mesh of the runs whose budget ends before rule 3 is satisfied.

## Criteria
- **E1.** If E > 0.02 in at least one third of the runs that stop with rule 1 → "the criterion also misleads in an independent program". If below, the share is written as it is.
- **E2.** Share of false stops among the runs that stop with rule 3 at most 5 % → "the rule transfers without change". If above 5 %, "does not transfer without change" is written; c(g) is NOT ADJUSTED to these data; the result of rule 4 (what happens when the rate is measured) is given next to it.
- **E3.** If false stops occur, the largest E/T is given; expectation ≤ 1.36.
- **E4.** Within the default `max_steps = 6`, in how many of the runs that the program itself would call "converged" is E > 0.02.
- **E5.** Does U contain the true error in at least 95 % of the runs whose budget ends.
- The counts are given family by family. If fewer than 20 runs stop, the number and not the share. Upper bound one-sided 95 % Clopper–Pearson.

## Accuracy
E relative to the reference of the census. EMerge's own lower limit: in D, K, P, E < 0.002 was seen directly; in R the smallest was 0.0105, 0.0013–0.0019 by extrapolation to zero mesh size. E is determined by the mesh error, not by a floor.

## Exclusion
No structure or run is removed by looking at the result. If the program fails, the run is repeated once with the same setting; if it fails again, it is counted as "failed" and its name is written. If a code error is found, the correction and the repetition are recorded openly.

## Filter (separate step)
Two frequencies of adaptation (k0a/π = 1.5000 and 1.5225), second order, budget 600 000 unknowns, the same rules. The four-sheet structure is not yet in the connecting code; when it is written, the volume, ports and faces are checked, then it is run. The reference is the integral equation of `suzgec_26_12_27`.
