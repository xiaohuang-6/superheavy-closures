# PC-12453: $^{208}\mathrm{Pb}$-Constrained Spherical Woods–Saxon Closure Ranking Beyond Lead-208

Machine-verified partial numerical contribution to Physics Commons problem **`PC-12453`** (*Joint proton and neutron spherical shell closures beyond lead-208*).

## Summary of Revised Verified Results

1. **Calibration to measured $^{208}\mathrm{Pb}$ single-particle levels (`arXiv:0709.3525`, Table I, 24 levels: 13n + 11p):**
   - Fitting the exact repository radial Woods–Saxon + spin–orbit + Coulomb Hamiltonian (`data/solve.cpp.gz`) gives:
     - **Joint 24-level fit (core `82,126`):** `r0 = 1.2755 ± 0.0168 fm`, `a = 0.6962 ± 0.0253 fm`, `D = 51.372 ± 1.074 MeV`, **`V_so = 33.851 ± 1.938 MeV·fm²`**, `RMS = 0.4253 MeV` (`+3.02σ` above the old prior cutoff of `28.0 MeV·fm²`).
     - Neutrons only (13 levels): `V_so = 32.512 MeV·fm²` (`RMS = 0.3230 MeV`).
     - Protons only (11 levels): `V_so = 36.885 MeV·fm²` (`RMS = 0.3204 MeV`).
     - Robustness: Schwierz $A+1$ cores (`V_so = 33.841`, `RMS = 0.4323` at core `82,126` / `0.4453` at $A+1$), excluding $p\,3p_{1/2}$ (`V_so = 33.994`), finer mesh $h=0.05, L=28$ (`V_so = 33.859`).
2. **Primary $^{208}\mathrm{Pb}$-constrained closure ranking (covariance posterior $\mathcal{N}(\hat{\theta}, \Sigma)$, `n = 200`, $^{208}\mathrm{Pb}$ RMS `0.4269–0.5882 MeV`):**
   - **`(114, 184)`**: **195 / 200 wins (97.5%, 95% bootstrap CI `[95.0%, 99.5%]`)**, $\Delta_{\mathrm{joint}} = 1.6903 \pm 0.1347$ MeV (`1.7412` MeV at best fit), strictly bound `200/200`.
   - **`(120, 184)`**: **0 / 200 wins (0.0%, 95% CI `[0.0%, 0.0%]`)**, $\Delta_{\mathrm{joint}} = 0.9845 \pm 0.1001$ MeV (`0.9818` MeV at best fit), strictly bound `200/200`.
   - Paired margin $\Delta_{\mathrm{joint}}(114, 184) - \Delta_{\mathrm{joint}}(120, 184) = \mathbf{+0.7058 \pm 0.2050}$ MeV (95% bootstrap CI `[+0.6781, +0.7339]` MeV), positive in **200 / 200** draws.
   - `(114, 164)`: `5 / 200` (2.5%, high-$V_{\mathrm{so}}$ intruder $1j_{15/2}$ subshell). `(126, 184)`: `0 / 200` ($\Delta_{\mathrm{joint}} = 0.3575 \pm 0.2408$ MeV, unbound `200/200`). $N = 172$ and $N = 198$ have $\Delta_{\mathrm{joint}} = 0$ at the best fit.
   - Broad expanded-box robustness (`V_so ∈ [16, 48]`): `(114, 184)` still exceeds `(120, 184)` at $\mathrm{RMS} < 1.0, 1.5, 2.0$ MeV (`n = 161, 333, 485`; paired margin `+0.3361`, `+0.1906`, `+0.2084` MeV, all 95% CIs strictly positive).
3. **WITHDRAWN claim — proton-binding shift `(120, 184) → (114, 184)`:**
   - The earlier claim of a proton-binding reversal from `(120, 184)` to `(114, 184)` is **withdrawn**:
     - In the $^{208}\mathrm{Pb}$-constrained posterior (`n = 200`): **0 / 200** winners change (`0` lost).
     - In the original 84 archived ensembles (kept for provenance): among the **44 ensembles with $\mathrm{RMS} < 2.0$ MeV**, only **1 / 44** changes (`0` lost) and `(120, 184)` stays ahead (`26 → 25` vs `14 → 15`); for `< 1.5` (`n=34`) and `< 1.0` (`n=10`), **0** change; **31 / 32** of all changed or lost winners come from the **40** ensembles with $\mathrm{RMS} \ge 2.0$ MeV.

*Scope limit:* Independent-particle spherical Woods–Saxon model with fixed $\kappa = 0.63$, $R_{\mathrm{so}} = R$, $a_{\mathrm{so}} = a$, bare nucleon mass, and no pairing, residual interactions, self-consistency, or deformation. Results are conditional on this $^{208}\mathrm{Pb}$-calibrated Hamiltonian; no unconditional experimental or EDF double-magicity claim is made.

## Reproduction

Pure Python 3 standard library only (zero external packages):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **16 / 16 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `4400d14851161721a10dc1acb3e8d7b806874d54acb566e2920cfdc1712017c3`

## Repository Contents

- `proof.md` — Hamiltonian, $^{208}\mathrm{Pb}$ fit & residuals, constrained ranking with uncertainties, withdrawn-shift audit, scope limits, and references
- `verify.py` / `verify.sh` — pure-stdlib verifier covering both the original archive and the $^{208}\mathrm{Pb}$-constrained ensemble + Sturm-bisection spot checks + 16/16 tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results
- `log.md` — verification log
- `data/` — original 16,384-row archive (`manifest.json` + 6 `gzip -9 -n` artifacts, kept for provenance) and new $^{208}\mathrm{Pb}$-constrained dataset (`pb208_manifest.json`, `pb208_levels_arxiv0709_3525.json`, `pb208_constrained_gen.cpp.gz`, `pb208_constrained_results.jsonl.gz`)
