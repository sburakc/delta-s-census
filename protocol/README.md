# Frozen protocols

The protocols were written in Turkish and committed to the author's private version-controlled repository before the runs that they govern. This folder contains faithful English translations. Notes of the translator are in square brackets; file names inside the protocols refer to the project archive, and the corresponding files of this package are named next to them.

| File | Governs | Frozen | SHA-256 of the Turkish source file |
|---|---|---|---|
| `census_protocol_2026-12-27.md` | the 120 structures, the 720 runs, the rules and criteria; Addenda 1-4 | 27 Dec 2026, before the first finite element run; Addenda 1-2 before the runs, 3 after stage A, 4 after the 720 runs | `78b7ea1f2b324371fae8026f2d1c98a50546587e15f53f0c6c2ecdedaa70fa4d` (text with Addenda 1-4) |
| `filter_protocol_2026-12-27.md` | the three-cavity filter (Sec. V) | 27 Dec 2026 17:24 +0300, before any finite element run of the filter; Addendum 1 at 17:51, Addendum 2 (third order) at 21:33 | original `efcda51dad49041b07365e7395768538a15fe8a3004aff930f011ec36934cc7e`; with Addendum 1 `8f19717b158d56f12367d2d6901777bf4165e884f0139ab56dbd22ff4d92848c`; Addendum 2 `ab1bc9009322229c7c34edaa5d55e96de6efaa72d7035e2c0ebd06592eff17f2` |
| `emerge_protocol_2026-12-28.md` | the census in EMerge 3.0.10 and the filter in EMerge (Sec. VI) | 28 Dec 2026, before EMerge solved any census structure | `8e6021ce67589d3f0fa283522ec6af120c16c3722fcfd3783cecf8d279af443c` |
| `analyses_added_after_the_runs.md` | list of the analyses that are not part of a protocol | | |

The finite element code frozen in the census protocol has the SHA-256 `acf0be2dac1da8a600051415591d6038bf7f6c1ce3b6f16bf09d24523f8df450`. `code/fem/fem_adaptive.py` is its English version; only names and comments were translated, and on the same computer it reproduces the meshes and S-parameters of the original bit for bit.
