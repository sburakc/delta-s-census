# Data card

## Conventions
* **Geometry.** Rectangular waveguide of width a = 1 (along y) and height b = 0.45 (along z); propagation along x. All lengths are in units of a.
* **Frequency.** `k0a_over_pi` = k0·a/π (dimensionless); `k0` = k0 in units of 1/a. Only the TE10 mode propagates (1.2 ≤ k0a/π ≤ 1.81 in the census).
* **S-parameters.** Complex, time convention exp(+jωt), referred to the two port planes at the distance L from the structure. Stored as real and imaginary parts in the order S11, S12, S21, S22 (S12 is the response at port 1 for an excitation at port 2). The port condition is exact for TE10 only; the references solve the same boundary value problem.
* **Error measures** (Eq. (1) of the article): ΔS_j = max over the four entries of |S_j − S_(j−1)|, E_j = max over the four entries of |S_j − S_ref|.
* **Families** (letter of the structure identifier): P window in a sheet of zero thickness (thin window), K window in a wall of finite thickness (thick window), R resonator of two windows, D dielectric block of full width; F (filter only) four sheets of zero thickness.
* **Configurations of the census:** order 1, 2, 3; growth ratio g = 1.15, 1.30, 1.60; initial mesh `regular` or `fine` (half the mesh size). The six configurations are listed in Table I.
* **Numbers** are stored as written by the programs (JSON and CSV use the shortest decimal representation that reproduces the binary64 value). Times are wall-clock seconds of one thread; memory is the peak resident memory of the process (on Windows the peak working set).

## Geometry dictionaries (`geometry`)
| Field | Families | Meaning |
|---|---|---|
| `family` | all | P, K, R, D or F |
| `window` | P, K | aperture [y1, y2, z1, z2] |
| `windows` | R, F | apertures of the sheets or walls, in order along x |
| `thickness` | K, R | wall thickness t (0 for sheets of zero thickness in R) |
| `spacing` | R | distance d between the two sheets or walls (inner faces) |
| `cavity_lengths` | F | distances between successive sheets |
| `length`, `z1`, `z2`, `eps_r` | D | block length along x, lower and upper face, relative permittivity |
| `L` | all | distance of the port planes from the outer faces of the structure (1.0; 1.4 for D) |

## `data/census/`
| File | Content |
|---|---|
| `structures.json` | per family: `structures` (id, geometry, `k0a_over_pi`; for R also `frequency_point` = resonance / upper_half_power / three_bandwidths_off, `k_r` = resonance k0a/π, `Q` = loaded quality factor, `peak_transmission` = \|S21\| at resonance), `rejected` ([candidate number, reason]), `candidates` (number drawn) |
| `reference_S.csv` | reference S of the 120 structures; `self_convergence` = largest difference between the two settings of the reference, `unitarity_error` = max \|S^H S − I\|, `time_s` |
| `passes.csv` | one row per solved mesh of the 720 runs: `structure_id`, `order`, `growth`, `initial_mesh`, `pass` (1 = initial mesh), `elements` (tetrahedra), `unknowns`, S (8 columns), `solve_time_s` (assembly, factorization, two solutions, S), `elapsed_s` (since the start of the run), `peak_memory_GB`, `edge_mesh_segments` (mesh segments along the singular edges), `edge_min_spacing`, `edge_median_spacing` (units of a) |
| `runs.csv` | one row per run: configuration, `k0`, `unknown_budget`, `indicator` (full), `marking` (fixed_growth), `number_of_passes`, `time_s` (total), `peak_memory_GB`, `end_reason` (empty in the census: budget, time or 40 passes) |
| `faulty_passes.csv`, `faulty_runs.csv` | the three faulty records of P04, P21, P22 (second order, g = 1.30) before the correction of the face labels (protocol, Addendum 3) |
| `resonator_extension_passes.csv`, `..._runs.csv` | the 19 resonator runs with a budget of 1.6 million unknowns; `end_reason` = budget or rule |
| `hp_check.jsonl` | hp finite element solutions of 20 structures: geometry, `k0`, `edge_layers` (geometric refinement layers), `order`, `max_h`, `hp_factor`, S, `elements`, `unknowns`, `unknowns_coupling`, `singular_edges`, `symmetry_planes`, `time_s`, `peak_memory_GB`. Later records of the same structure and setting supersede earlier ones (P04, P21, P22 were first solved with the faulty face labels) |

## `data/filter/` (Sec. V)
| File | Content |
|---|---|
| `design.json` | `structure` (frozen filter), `target` (centre `k0a_over_pi_center`, `FBW`, passband edges, return loss, iris height), prototype values (`prototype_g`, `K01`, `K12`, `wl`, `Jk`), `design_trace` (stages of the design with the reference solver), `frozen_equiripple` (ripple of the frozen design) |
| `reference_sweep_81.json` | reference at the 81 points 1.455–1.545: `S`, `S_second_setting`, `setting_difference`, `basis_difference`, `mode_difference`, `raw_last_difference`, `S_extrapolated`, `port_condition_effect`, `unitarity_error(_extrapolated)`, `reciprocity_error`, `symmetry_error` |
| `reference_sweep_fine.json` | reference on a finer grid (Fig. 8) |
| `runs/p{2,3}_k{1.5000,1.5225}.jsonl` | adaptive runs used in Table VI (second order: budget 600 000; third order: extended to 1.6 million); `..._budget250k` and `..._budget600k` are the shorter first runs, whose passes the extended runs reproduce. Header fields: `label` (internal run label), `order`, `growth`, `k0a_over_pi`, `unknown_budget`, `stop_on_rule`, `tolerance`, `rule_threshold` |
| `sweeps/*_usual_stop.jsonl`, `*_last_mesh.jsonl`, `*_three_passes_below_T.jsonl`, `*_exploratory_meshNN.jsonl` | 81-point sweeps with full solutions on the named meshes (`threads` = threads of the solution) |
| `sweeps/p3_*_last_mesh_rom.json`, `band_rom/p3_*_meshNN.json` | 81-point sweeps from a reduced-order model: `node_frequencies` (full solutions forming the basis), `check_frequencies` (full solutions outside the basis), `basis_size`, `singular_values` (normalized), `node_difference`, `check_difference` (largest \|S_model − S_full\|), `points` |
| `hp_check.jsonl` | hp finite element solutions of the filter at the centre and the edges of the passband (`metal_area`: area of the metal sheets, a check of the face labels) |
| `field_cut.npz` | field of Fig. 8(a) at k0a/π = 1.4775, \|E\|/E_inc for a wave of unit amplitude incident from the left, for the mesh of the usual stop (`stop_…`: order 3, adapted at 1.5000) and for the hp solution (`hp_…`: order 4, four edge layers). `…_cut` (400 × 1760, y by x): horizontal centre plane; `…_fr`: front wall below the plane; `…_end`: input cross section below the plane; `…_lines`: element edges in these planes (segments with x, y, z in units of a). `a`, `b`: cross section, `H`: height of the plane, `X`: half length of the drawn part |
| `field_rms.jsonl` | root mean square of \|E\|/E_inc over the horizontal centre section of each cavity, recomputed with a second script and Gauss–Legendre points (8 and 14 per panel), for the usual stop and for five hp settings (`edge_layers`, `order`, `max_h`); `S11` and `return_loss_dB` of the same solutions |

## `data/sharp_resonators/` (Sec. V-D)
| File | Content |
|---|---|
| `reference_<w>_<h>.json` | two symmetric resonators with two identical windows of width w and height h; the third (0.3 × 0.16, Q = 166) was solved but not used. `settings.a` (Nb = 10, M = 1000) and `settings.b` (Nb = 14, M = 3000): `kr`, `ka`, `kb` (resonance and half-power points, k0a/π), `Q`, S at `kr`, `imaginary_residual`, `unitarity_error`; `tight`: convergence of `kr` |
| `runs/<w>_<h>_p<order>[_g115/_g160/_h5].jsonl` | the 12 adaptive runs at the resonance frequency (`initial_mesh_factor` 0.5 = fine start) |
| `sweep_runs/run_<w>.jsonl`, `frequencies_<w>.json`, `sweep_<w>_meshNN.json.gz` | second order, g = 1.30: the run, the 2001 frequencies (±1 % around the resonance) and the reduced-order sweep of every mesh |
| `sweep_reference_<w>.json` | reference S (Nb = 10, M = 1000) at the points of the sweep used for the largest error (`code/reference/sharp_sweep_reference.py`, computed while this archive was prepared) |

## `data/emerge/` (Sec. VI, EMerge 3.0.10)
| File | Content |
|---|---|
| `census/<id>.jsonl` | one run per census structure (recording mode: no stop, raw S, budget 250 000 unknowns). Header: `frequency_Hz` (a = 1 m), port planes `x1`, `x2`, face tags, `volume`, `resolution`, `n_tetrahedra_initial`, `geometry`, `nthreads`, `timestamp`. Passes: `pass`, `n_tetrahedra`, `n_edges`, `n_triangles`, `n_nodes`, `solver`, `unknowns`, `unknowns_free`, `nnz`, `solver_time_s`, S, `column_power`, `pass_time_s`, `total_time_s`, `peak_memory_GB`, `peak_footprint_GB`. End: `end` (reason), `number_of_passes` |
| `filter/filter_k<k0a/π>.jsonl` | the filter, budget 600 000 unknowns |
| `pilot/<P1…D4,R5>.jsonl`, `pilot/reference_S.csv` | 17 pilot structures that are not in the census (connection of the program, rate of convergence before the census) |

The rates of convergence use the number of tetrahedra for the census and the free unknowns for the pilots, as in the article.
