# How often does ΔS mislead? Data and code of a census of 720 adaptive finite element runs

Suleyman Burak Celik, Secretariat of Defence Industries (SSB). Version 1.0.0. DOI: 10.5281/zenodo.25718349.

This archive accompanies the article *How Often Does ΔS Mislead? A Census of 720 Adaptive Finite Element Runs and a Stopping Rule Tied to the Mesh Growth Ratio* by S. B. Celik (manuscript, 2026).

![The same waveguide window with three meshes](figures/fig1_mesh.png)

*One run of the census. A wall with a window divides a waveguide, and the wave comes from the left. The usual criterion accepts the mesh in (b), where the true error is 0.045, more than twice the tolerance of 0.02. The rule of the article continues to the mesh in (c), where it is 0.008.*

**[Try it in your browser](https://sburakc.github.io/delta-s-census/)**: all 720 runs, and the rule for your own values of ΔS. No installation.

**What the article shows.** Adaptive finite element programs stop when the largest change of the S-parameters between two passes, ΔS, falls below a tolerance T. The article compares 720 adaptive runs on 120 random waveguide structures with solutions of an integral equation or of mode matching, which are independent of the finite element method. With second-order elements and 30 % growth per pass, 96 of the 116 runs that stop at ΔS < 0.02 have a true error above 0.02. The rule of three consecutive passes with ΔS < T/c(g), c(g) = (4/3)/(g^(2/3) − 1), reduces the share of such false stops to 0–2.4 % in six configurations. An independent open-source program (EMerge 3.0.10) confirms both results.

![Overview](overview.png)

## Try it in a browser

https://sburakc.github.io/delta-s-census/ shows all 720 runs, recomputes ΔS, the true error and the stops from the raw S-parameters and applies the rule to your own values of ΔS. The same page is stored here as `try_in_browser.html`; it is one file and works without internet.

## Try it in one minute

Python 3 with numpy and scipy (`python -m pip install -r requirements.txt`; matplotlib only for the figures):

    python reproduce_tables.py

It recomputes Tables I–VIII and the numbers stated in the text from the stored records. Each line shows where the number appears, the printed value, the value found and PASS or FAIL; the last line counts the checks (about 1 s). The output of a complete run is stored in `reproduce_tables_output.txt`. `python reproduce_tables.py --tables` also prints the reconstructed tables.

    python make_figures.py

draws Figs. 2–8 into `figures/` (about 3 s). On the computer of the author the PNG files are identical pixel by pixel to those of the manuscript.

**Your own run.** Give the tolerance, the growth setting of your solver and the values of ΔS that it printed:

    python try_the_rule.py --T 0.02 --growth 1.3 --dS 0.024 0.029 0.009 0.008 0.012 0.0049 0.0053 0.0043 0.0024 0.0013 0.0027

The script prints c(g), the tolerance T/c(g), the decision of the rule at every pass and the error bar U = c(g)·max(last three ΔS). If the growth setting is unknown, give the element counts instead (`--elements`); the smallest ratio of the last three passes is then used. `examples/thick_window_run.csv` is the run of Fig. 3 with its true error:

    python try_the_rule.py --csv examples/thick_window_run.csv --T 0.02 --growth 1.3

The usual criterion stops this run at mesh 4 with a true error of 0.045; the rule stops it at mesh 12 with 0.0078.

## Which file belongs to which table and figure

| Part of the article | Data in `data/` | Script |
|---|---|---|
| Fig. 1 | `census/structures.json`, `census/passes.csv` | `code/fem/mesh_figure.py` (NGSolve and PyVista, repeats the run) |
| Sec. III-A, Fig. 2 | `census/structures.json` | `code/reference/generate_structures.py` |
| Sec. III-B, reference solutions | `census/reference_S.csv`, `census/hp_check.jsonl` | `code/reference/aperture_ie.py`, `mode_matching.py` |
| Table I | `census/runs.csv`, `census/passes.csv` | `code/fem/run_census.py` |
| Tables II–V, Figs. 3–7, Sec. IV | `census/passes.csv`, `census/reference_S.csv` | `reproduce_tables.py`, `code/frozen_analysis.py` |
| Sec. III-D, three faulty records | `census/faulty_passes.csv`, `census/faulty_runs.csv` | |
| Table V last row, Sec. IV-E (1.6 million unknowns) | `census/resonator_extension_passes.csv`, `..._runs.csv` | `code/fem/run_census.py --budget 1600000 --stop-rule` |
| Table VI, Fig. 8, Sec. V-A to V-D | `filter/` | `make_figures.py`, `field_view.py` (view of the field in Fig. 8(a)) |
| Sec. V-D, resonators with Q of 2212 and 8891 | `sharp_resonators/` | `code/reference/sharp_sweep_reference.py` |
| Table VII, Sec. VI | `emerge/census/`, `emerge/filter/`, `emerge/pilot/` | `code/emerge/emerge_driver.py`, `run_emerge_census.py` |
| Table VIII | numbers of Table II | |

`DATA_CARD.md` explains every file, column, unit and convention.

## How the results are protected against errors

* **Frozen protocols.** The structures, the stopping rules and the acceptance criteria were committed before the first finite element run (`protocol/`, faithful English translations with the SHA-256 values of the Turkish originals). Analyses that were added after the runs are listed separately in `protocol/analyses_added_after_the_runs.md`. The three faulty records that were corrected during the census are kept, and `reproduce_tables.py` evaluates the rule with them.
* **Independent references.** The true error E is measured against an integral equation (windows, resonators) or mode matching (dielectric blocks); neither uses a volume mesh. The port condition of the finite element model is included in the reference problem, so that E is a pure discretization error. Two settings of the reference differ by at most 3.6 × 10⁻⁴; 20 structures were also solved with an hp finite element code up to fourth order (`census/hp_check.jsonl`).
* **Translated code reproduces the original.** The code was written with Turkish names and comments and translated for this archive. On the same computer the English reference solvers give the stored reference S of four structures bit for bit, `fem_adaptive.py` gives the same meshes and S as the original code bit for bit, and five short runs reproduce the element counts of the census (computed on Windows) exactly and its S within 10⁻¹². The EMerge driver reproduces the 16 meshes of one census run, with S within 10⁻¹³. The recorded data were converted to English field names by a script that checks every number for equality with the original records.

## Contents

| Path | Content |
|---|---|
| `reproduce_tables.py`, `reproduce_tables_output.txt` | recomputes Tables I–VIII and the numbers of the text (numpy, scipy) |
| `make_figures.py`, `field_view.py`, `figures/` | Figs. 2–8 (matplotlib); `overview.png`; Fig. 1 comes from `code/fem/mesh_figure.py` |
| `try_in_browser.html` | the web page of the census, one file, works offline |
| `try_the_rule.py`, `examples/` | the rule and the error bar for your own run |
| `census_data.py` | loaders and stopping rules shared by the scripts |
| `code/reference/` | integral equation and mode matching (references), generator of the 120 structures, reference of the sharp resonators |
| `code/fem/` | adaptive Nédélec finite element solver and census driver (NGSolve 6.2.2608) |
| `code/emerge/` | driver for EMerge 3.0.10 (source of EMerge not changed) |
| `code/frozen_analysis.py` | the analysis of the census protocol, all rules and tolerances |
| `protocol/` | frozen protocols (English translations) and the list of later analyses |
| `data/` | all records; see `DATA_CARD.md` |

## Scope and limits

* Lossless two-ports in a single-mode rectangular waveguide (b = 0.45a), one frequency per structure, loaded quality factors up to 155 in the census. Radiating structures and lossy or anisotropic materials are not included.
* The shares of false stops belong to this population and to the two refinement procedures that were tested. The condition of Eq. (6) does not depend on the population.
* Not included: the meshes, the scripts of the filter (finite element code for four sheets, its reference for four apertures and the design, the reduced-order sweep), the hp finite element scripts and the 16 structures of the pilot study. Their results are in `data/`.

## Requirements

Python 3.10 or newer with numpy (≥ 2.0) and scipy (≥ 1.14) for `reproduce_tables.py` and `try_the_rule.py`; matplotlib (≥ 3.9) for `make_figures.py`. Tested with Python 3.13, numpy 2.5.4, scipy 1.18.1 and matplotlib 3.11.2 on macOS. The solvers need NGSolve 6.2.2608 (`requirements-fem.txt`) and EMerge 3.0.10 (`requirements-emerge.txt`, separate environment).

## AI assistance

The scripts were written with the assistance of AI tools and checked by the author's verification protocol. The article contains the AI use statement.

## Licence and citation

The scripts are under the MIT licence (`LICENSE`), the data, figures and protocols under CC BY 4.0 (`LICENSE-DATA.md`). Please cite the article and this record (`CITATION.cff`).
