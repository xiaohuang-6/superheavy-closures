# Verification Log — PC-012453

## Revision (208Pb Calibration and Withdrawal of Proton-Binding Shift)

- Transcribed all 24 experimental $^{208}\mathrm{Pb}$ single-particle and single-hole levels (13 neutron, 11 proton) from Table I of Schwierz, Wiedenhöver, and Volya (`arXiv:0709.3525`, `ws_fit.tex` lines 812–952) into `data/pb208_levels_arxiv0709_3525.json`.
- Fitted the exact repository Hamiltonian (`data/solve.cpp.gz`) at `h = 0.08 fm, L = 24 fm, nr = 300`:
  - Joint 24-level fit (core `(82, 126)`): `r0 = 1.2755 ± 0.0168 fm`, `a = 0.6962 ± 0.0253 fm`, `D = 51.372 ± 1.074 MeV`, `V_so = 33.851 ± 1.938 MeV·fm²`, `RMS = 0.4253 MeV` (`+3.02σ` above old prior upper bound `28.0`).
  - Neutrons only (13 levels): `V_so = 32.512 MeV·fm²` (`RMS = 0.3230 MeV`).
  - Protons only (11 levels): `V_so = 36.885 MeV·fm²` (`RMS = 0.3204 MeV`).
  - Robustness checks: Schwierz `A+1` cores (`V_so = 33.841`), excluding `p 3p1/2` (`V_so = 33.994`), finer mesh `h = 0.05 fm, L = 28 fm` (`V_so = 33.859`).
- Generated `690` constrained parameter records (`5` named optima + `200` covariance-posterior draws + `485` expanded uniform-box `V_so in [16, 48]` draws passing `RMS < 2.0 MeV` out of `1,500`) across the matched `192`-nucleus grid plus `N = 198` checks for `Z in {114, 120, 126}`; saved with `gzip -9 -n` as `data/pb208_constrained_results.jsonl.gz` alongside `data/pb208_constrained_gen.cpp.gz` and `data/pb208_manifest.json`.
- Verified `(114, 184)` leads `(120, 184)` in the covariance posterior (`195/200` vs `0/200` wins; `1.6903 ± 0.1347` vs `0.9845 ± 0.1001 MeV`; paired difference `+0.7058 ± 0.2050 MeV`, 95% bootstrap CI `[+0.6781, +0.7339] MeV`) and across all `RMS < 1.0, 1.5, 2.0 MeV` expanded-box slices.
- Re-audited all 84 archived ensembles against the 24 $^{208}\mathrm{Pb}$ levels, confirming `1/44` changed (`0` lost) for `RMS < 2.0 MeV`, `0/34` for `< 1.5 MeV`, `0/10` for `< 1.0 MeV`, and `31/40` (`18` lost + `13` changed) for `RMS >= 2.0 MeV`. Explicitly withdrew the proton-binding shift claim `(120, 184) -> (114, 184)`.
- Updated `verify.py` (pure Python 3 stdlib) to verify both manifests, audit both datasets, recompute exact 24-level $^{208}\mathrm{Pb}$ RMS on all 84 old ensembles plus 9 constrained draws, recompute 16 archived + 14 constrained superheavy nucleon channels by radial Sturm bisection, and reject `16/16` fail-closed tamper tests.
- Confirmed byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (`check_output.txt` SHA-256: `4400d14851161721a10dc1acb3e8d7b806874d54acb566e2920cfdc1712017c3`).

## Initial Archive Provenance (Unconstrained Prior)

- Compressed 6 source artifacts (`problem.json`, `solve.cpp`, `results_0.json`–`results_3.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests in `data/manifest.json`.
- Audited all 16,384 rows (84 complete matched ensembles of 192 nuclei, `V_so in [16, 28] MeV·fm²`). Retained unmodified for provenance.
