# Analyses that were added after the runs

*Not part of the frozen protocols. This list separates them from the pre-registered tests (see README.md in this folder). The wording follows Sec. III-D of the article.*

## Added after the census of 720 runs had been seen
1. **Rates of the S-parameter error (Sec. IV-B, Table IV)** and the share of passes in which the mean rate of the last three passes is below q* (condition (6)).
2. **Comparison with other remedies and divisors (Sec. IV-C, Fig. 5):** minimum number of passes (6 and 8), the published schedule of three passes below 0.01 with at least eight passes, the sweep of the divisor D from 1 to 12, the rule without the factor 4/3, and the comparison on equal runs (usual criterion on the runs that the rule stops and on the runs that it does not stop).
3. **Error bar U_j = c(g) max(last three dS) (Eq. (7), Sec. IV-F).** It was tested in advance afterwards on the two third-order runs of the filter (Addendum 2 of the filter protocol) and in the independent program (rule 5 and criterion E5 of the EMerge protocol).
4. **dS over a frequency sweep (Sec. V-D):** the reduced-order sweeps of the 14 meshes of each third-order filter run within the first budget, and the two symmetric resonators with loaded quality factors of 2212 and 8891 (12 adaptive runs, outside the range Q = 10-200 of the census). These resonators were solved during an internal review of the manuscript; they are not part of any protocol.
5. **Choice of g when the setting is not known (Sec. VII-A):** mean growth of the last three passes against the smallest ratio of the last three passes, in the census and in the independent program.

## Other entries marked in the article
- **Table II, row "one pass, dS < T/c(g)" for g = 1.15 and 1.60:** added after the census (footnote of Table II). The protocol contained single dS < T/7 (Addendum 2), which coincides with T/c(g) only at g = 1.30.
- **Resonator family with a budget of 1.6 million unknowns (Table V, last row):** Addendum 4 of the census protocol, written after the 720 runs had been seen but before the new runs; its acceptance criterion was fixed before the new runs.
- **Third-order runs of the filter:** Addendum 2 of the filter protocol, written after the second-order results of the filter had been seen and before any third-order adaptive run.
- **Correction of three faulty records (Sec. III-D):** Addendum 3 of the census protocol; the faulty records are kept in `data/census/faulty_*.csv`, and `reproduce_tables.py` evaluates the rule with them (5 false stops in 100).

## Pilot study
The divisor 7 of the rule at g = 1.30 was chosen in a pilot study of 16 other structures (Sec. II-C). These structures are not part of the census, and their runs are not included in this package. Seventeen pilot structures (the 16 above and one more resonator) were also used to connect EMerge and to measure its rate before the EMerge census; their EMerge runs and references are in `data/emerge/pilot/`.
