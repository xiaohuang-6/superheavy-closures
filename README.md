# PC-012453: Joint Proton and Neutron Spherical Shell Closures in a Matched Radial Woods–Saxon Ensemble Beyond $^{208}\mathrm{Pb}$

Partial, machine-verified numerical contribution to Physics Commons problem **`PC-012453`** (*Joint proton and neutron spherical shell closures beyond lead-208*).

## Summary of Verified Results

1. **Audited 16,384-row Woods–Saxon spherical shell-gap archive (`data/results_0.json.gz`–`data/results_3.json.gz`):**
   - Four box/mesh tasks: `(h=0.12 fm, L=20 fm, nr=167)`, `(h=0.08 fm, L=20 fm, nr=250)`, `(h=0.12 fm, L=24 fm, nr=200)`, `(h=0.08 fm, L=24 fm, nr=300)`.
   - Grid: `Z ∈ {108, 110, ..., 130}` × `N ∈ {162, 164, ..., 192}` (`192` nuclei per matched parameter draw; **`84` complete ensembles** total).
   - Verified SHA-256 digests of all 6 compressed source artifacts in `data/manifest.json` and independently reproduced `16` nucleon channels (`8` nuclei across all `4` tasks) using a pure-Python radial Sturm-bisection eigensolver (`max_fermi_err = 2.583e-9 MeV`, `max_gap_err = 4.684e-10 MeV`, `max_sumE_err = 2.702e-7 MeV`, `max_rms_err = 1.746e-6 fm²`).
2. **Joint closure ranking ($\Delta_{\mathrm{joint}} = \min(\Delta_n, \Delta_p)$) across all 84 complete ensembles (0 ties, 0 zero-joint):**
   - **`(Z=120, N=184)`**: **52 / 84 (61.9%)** wins; nonzero joint gap in **84 / 84 (100.0%)**; mean $\Delta_{\mathrm{joint}} = 1.1856$ MeV (max `1.5807` MeV); highest occupied proton orbital universally $2f_{5/2}$ (`(l, 2j) = (3, 5)`, `84/84`).
   - **`(Z=114, N=184)`**: **23 / 84 (27.4%)** wins; nonzero joint gap in **82 / 84 (97.6%)**; mean $\Delta_{\mathrm{joint}} = 0.8465$ MeV (max `1.6059` MeV); strongly favored at higher spin-orbit strength ($\overline{V_{\mathrm{so}}} = 26.05$ MeV·fm² vs `21.23` MeV·fm² for `(120, 184)`).
   - **`(Z=120, N=172)`**: **6 / 84 (7.1%)** wins; **`(Z=126, N=184)`**: **2 / 84 (2.4%)** wins; **`(Z=114, N=178)`**: **1 / 84 (1.2%)** wins.
   - **$N = 184$ accounts for 77 / 84 (91.7%)** of all ensemble winners.
3. **Coulomb-quasibound proton sensitivity (explicit scope caveat):**
   - Across all `16,384` rows, `9,550` (`58.3%`) have positive proton Fermi energy $E_{F,p} > 0$ and `265` (`1.6%`) have $E_{F,n} > 0$; only `6,720` (`41.0%`) satisfy both $E_{F,n}, E_{F,p} \le 0$.
   - Restricting strictly to bound states reverses the top winner from `(120, 184)` (`26/84`) to **`(114, 184)` (`33/84`)**, leaves **`18/84` (`21.4%`)** ensembles with no bound joint closure, and drops `(126, 184)` to `0/84` wins (`1/84` bound with joint gap $>0$).
4. **Monotonic cross-species gap dependence:**
   - $\Delta_n(Z, N=184)$ decreases strictly with $Z$: `2.2979 → 2.1619 → 1.9742 → 1.7771` MeV ($Z = 108, 114, 120, 126$).
   - $\Delta_n(Z, N=172)$ increases strictly with $Z$: `0.2123 → 0.2805 → 0.3500 → 0.4237` MeV.
   - $\Delta_p(Z=126, N)$ decreases strictly with $N$: `0.3203 → 0.2588 → 0.2064 → 0.1500` MeV ($N = 172, 178, 184, 192$).
   - $\Delta_p(Z=120, N)$ increases strictly with $N$: `1.2517 → 1.2686 → 1.2799 → 1.2824` MeV.

*Scope limit:* Independent-particle Woods–Saxon level sums are not total binding energies; pairing, residual interactions, self-consistency, and triaxial/octupole deformations are omitted. No experimental or self-consistent double-magicity claim is made.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `b9b0a8545ea5989eaabebd291455abaeaca01addb5d2b2eb6c172c7e90711e81`

## Repository Contents

- `proof.md` — Hamiltonian, Sturm-sequence derivation, verified tables, parameter/binding diagnostics, scope limits, and references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + Sturm recomputation + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
