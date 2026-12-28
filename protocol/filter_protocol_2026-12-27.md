# Application example (three-cavity iris filter) · Protocol · 27 December 2026

*English translation of the Turkish original, written before any finite element solution of the filter (SHA-256 of the original text recorded at 2026-12-27 17:24:59 +0300: `efcda51dad49041b07365e7395768538a15fe8a3004aff930f011ec36934cc7e`). Addendum 1 (17.51) and Addendum 2 (21.33) follow. The translation is faithful; notes of the translator are in square brackets. File names refer to the project archive.*

This file was written before any finite element solution of the filter, and its SHA-256 was placed in `on_kayit.sha256`. The structure, frequencies, thresholds, rules and the quantities to be reported do not change when the result is seen. If a change is needed, it is written at the end of the file as an additional section with its reason and time; the SHA-256 of the original text is kept.

## Question
In a familiar structure, if the adaptive FEM stops when a single ΔS < T is seen, how far do the |S11| and |S21| curves of the filter deviate from a reference that is independent of the FEM? How far when it stops with the rule of three consecutive ΔS < T/c(g)? This is a single example and does not replace the census of 120 structures.

## Structure (frozen, `veri/tasarim.json` → `yapi`) [package: `data/filter/design.json` → `structure`]
- Rectangular guide a = 1, b = 0.45. Four sheets of zero thickness, three cavities, symmetric in x. The windows are centred in the cross section, z ∈ [0.075, 0.375].
- Outer windows y ∈ [0.28405, 0.71595], inner windows y ∈ [0.37138, 0.62862]. Cavity lengths 0.78293, 0.84468, 0.78293. The ports are at the distance L = 1 from the outer sheets.
- The design was made with the reference solver only (`kod/tasarim.py`, `tasarim_yuvarla.py`, `tasarim_dondur.py`). Goal: centre of the band k0·a/π = 1.5, equal-ripple band [1.4775, 1.5225] (fractional bandwidth 3 %), return loss in the band 20 dB. No FEM result was looked at.
- The frequency is dimensionless: kk = k0·a/π.

## Reference (independent of the FEM)
- Aperture integral equation, Gegenbauer basis with the edge condition, `kod/basvuru_n.py`. Reference value: basis Nb = 16, extrapolation of the mode cut-off M = (2000, 4000, 8000), the same boundary value problem as the FEM (single-mode port condition).
- At the 81 swept points: worst return loss in the band 19.99 dB, −3 dB edges 1.46660 and 1.53616, centre 1.50138, −3 dB bandwidth 0.06956 (`veri/basvuru_tarama.json`) [package: `data/filter/reference_sweep_81.json`].
- Checks (all before the FEM): for N = 2 the difference from the old code ≤ 1.1·10⁻¹⁴; for N = 4 with a long cavity the difference from the TE10 cascade of the single-window S ≤ 7·10⁻¹¹; at the 81 points the difference between two separate settings (Nb = 16, M ≤ 8000 and Nb = 12, M ≤ 4000) at most 1.2·10⁻⁴; 3.0·10⁻⁴ when only the basis changes, 3.7·10⁻⁴ when only M changes; deviation from power conservation ≤ 4.8·10⁻⁵; effect of the port condition 1.8·10⁻⁷.

## FEM set-up
- Code: `kod/fem3.py` (unchanged, SHA-256 acf0be2d…) and its generalization to N sheets `kod/fem3n.py`. Second order, growth g = 1.30, indicator `full`, marking `fixed growth`, regular initial mesh (mesh size min(0.6, λ/3)). These are the settings of stage A.
- **Set-up A (primary):** frequency of adaptation in the centre of the band, kk = 1.5.
- **Set-up B (secondary):** frequency of adaptation at the upper band edge, kk = 1.5225.
- **Budget of unknowns:** 250 000. If rule 4 is not satisfied within this budget, the same run is extended to 600 000 (one process, if at least 8 GB of memory are free) and stops when rule 4 is satisfied. If it is not satisfied at 600 000 either, "not satisfied" is written; the sweep of the last mesh is given as "end of budget" and is not counted as a stop of rule 4. The common passes of the extended run must give the same number of elements and the same S (difference < 10⁻⁹) as the first run.

## Rules (T = 0.02, g = 1.30)
- ΔS_j: largest difference of the four complex S entries at the frequency of adaptation between pass j and the preceding pass.
- **Rule 1:** stop at the first pass with ΔS < T.
- **Rule 4:** ΔS < T/c(g) in three consecutive passes, c(g) = (4/3)/(g^(2/3) − 1) = 6.98, threshold 0.002865.
- Secondary: ΔS < T in three consecutive passes (rule 2). Only the value of E is written, no sweep is made.

## Frequency sweep
- On the meshes of the stops of rule 1 and rule 4, with the same FEM solver, 81 equally spaced points between kk = 1.455 and 1.545 (twice the width of the band). The points in the band have the indices 20–60 (41 points, both edges included).
- If a single solution on a stopping mesh exceeds 3 minutes, the 41 points with even indices of the same grid are solved (the band edges and the centre are on this subgrid).
- If the −3 dB point of the FEM curve falls outside the interval, the sweep is extended in that direction with the same step until the point is found (by at most one bandwidth). The reference is also computed at the same points.
- The S of the sweep at the frequency of adaptation must be the same as the S of the run (same mesh, same frequency).

## Quantities to be reported (`kod/analiz.py`, SHA-256 in `on_kayit.sha256`)
1. **E at the frequency of adaptation:** the largest FEM − reference difference of the four complex S entries; at the stops of rules 1, 2 and 4 and on the last mesh. Together with E/T.
2. **Largest S error in the band:** the largest E(f) at the points in the band; also the largest difference of the magnitudes |S11| and |S21| and the largest dB difference of |S21| (in the band and over the whole sweep).
3. **Worst return loss in the band (dB):** FEM and reference, on the same grid; their difference.
4. **Shift of the centre frequency:** middle of the crossings |S21|² = 1/2 (linear interpolation); FEM − reference, in per cent and relative to the −3 dB bandwidth.
5. **−3 dB bandwidth:** FEM and reference; difference in per cent.
Also for every stop the pass number, the numbers of elements and unknowns, the element factor of rule 4 relative to rule 1, solution times and memory.

## Expectation (not binding)
At the stop of rule 1 the error exceeds T and the filter curve shifts visibly; at the stop of rule 4, E is below T. If the result is smaller than expected or opposite, it is written as it is. The structure, the frequency of adaptation, T or g are not changed and repeated according to the result.

## Check of the FEM (after the protocol, independent of the adaptive runs)
- For N = 2, `fem3n.py` must give the same mesh and the same S as the old `fem3.py` (R01 and R02, first passes).
- The metal area in the planes of the sheets on the initial mesh of the filter is compared with the expected value (check of the label error of Addendum 3 of the census protocol).
- A high-order hp-FEM (geometric refinement towards the edges, three symmetry planes; `kod/hp_n.py`) is compared with the reference at kk = 1.4775, 1.5, 1.5225. If the difference is large, the structure is not dropped; which solver limits the agreement is shown by a sequence of layers and orders, and both results are written.

## Execution
Mac Studio, NGSolve (local virtual environment), at most two processes, at most 4 GB per process (the budget extension as a single process), `nice -n 10`. A failed or incomplete run is run again and not left out.

---

## Addendum 1 · 27 December 17.51, after the adaptive runs were seen, before any of the sweeps of the protocol was finished
The original text was kept as `on_kayit_donmus.md` (SHA-256 efcda51d…, first line of `on_kayit.sha256`). The structure, frequencies, T, g, rules and the quantities to be reported did not change.
- **Seen:** within the budget of 250 000 the smallest ΔS was 0.027 in both set-ups, so rule 1 was not satisfied either. In the extension to 600 000, rule 1 was satisfied in set-up A at pass 17 (last mesh) and in set-up B at pass 15; rule 4 was satisfied in neither set-up. Meshes to be swept according to the protocol: A600 g17 (stop of rule 1 = end of budget), B600 g15 (rule 1), B600 g17 (end of budget; this mesh is also the stop of rule 2).
- **Note on the execution (not a change of method):** the sweeps on large meshes are run in one process with two threads (`kod/tara2.py`: the same `fem3.coz`, inside the task manager of NGSolve). On a mesh with 237 000 unknowns the S difference between one and two threads is 4·10⁻¹², the time 20.3 s → 11.7 s. The protocol's `kod/tara.py` was not changed.
- **Note on the number of unknowns:** the number of unknowns of the run also counts the unused degrees of freedom of the higher-order edges that were split in the refinement (0.7 % more; when the same mesh is loaded again, 23 126 instead of 23 280). S is the same (3·10⁻¹³). The tables use the number of the run (the same definition as in the census of 120 structures).
- **hp-FEM check:** at the 4 GB limit the highest setting is order 4 with 4 edge layers. An additional solution at kk = 1.5 that runs alone (order 4, 5 layers, above 4 GB) is added.
- **Exploration (not in the protocol, reported under a separate heading, not counted as a verdict):** sweeps on coarse meshes of the same runs (g05: first ΔS < 0.05; g10; g14: end of the budget of 250 000), stops for the secondary targets T = 0.05, 0.03, 0.01, the exponent of E against the number of unknowns and the estimate of the budget needed for rule 4. No new adaptive run.

## Addendum 2 (third order) · 27 December 2026 21.33
This addendum was written AFTER the second-order results of the filter were seen and BEFORE any third-order adaptive run on the filter. It is described this way in the article as well. (SHA-256 of the original text: `ab1bc9009322229c7c34edaa5d55e96de6efaa72d7035e2c0ebd06592eff17f2`.)

### Reason
At second order rule 4 was not satisfied at 600 000 unknowns (extrapolation 4.6–5.9 million). In the census of 120 structures the element factor of rule 4 was 13.8 at second order and 3.2 at third order. The same filter is therefore also run with third order.

### Known before
All results of the second order and the third-order hp-FEM solutions of this filter on manually refined meshes (`veri/hp_fem.jsonl`) [package: `data/filter/hp_check.jsonl`] were seen. No third-order adaptive run was seen.

### Frozen settings
- Structure, reference, T = 0.02, g = 1.30, indicator, marking, initial mesh, frequencies of adaptation (A3: kk = 1.5, B3: kk = 1.5225) and the rules are the same as at second order. Only p = 3 changes. Script `kod/kos_p.py` (`kos.py` with p as an argument).
- Budget 600 000 unknowns (Mac). If rule 4 is not satisfied, the same run is extended to 1 600 000 (Windows; the budget of Addendum 4 of the census). If it is not satisfied there either, "not satisfied" is written.
- Sweeps: the same 81 points on the meshes of the stops of rule 1 and rule 4. If rule 4 is not satisfied, the last mesh is swept as "end of budget".

### To be reported
Items 1–5 of the protocol without change. In addition the error bar U_j = c(g)·max(last three ΔS): the number of passes j ≥ 3 with E ≤ U, at the stop of rule 4 and on the last mesh.

### Decision criteria
- If E ≤ T at the stop of rule 4, the rule held in this example; if E > T, it did not hold.
- Expectation for U: E ≤ U at the stop of rule 1, at the stop of rule 4 and on the last mesh. The passes where it does not hold are written with their number.
- Whatever the result, both orders are given in the article. No other order, growth ratio, frequency or structure is tried according to the result.
