# PC-012453: $^{208}\mathrm{Pb}$-Constrained Spherical Woods–Saxon Closure Ranking Beyond Lead-208 (and Withdrawal of Unconstrained Proton-Binding Shift Claim)

## 1. Scope, Revision Summary, and Withdrawn Claim

Physics Commons problem **`PC-012453`** (`PC-12453`) asks:

> *Which proton and neutron numbers, $Z$ and $N$, mark the next spherical shell closures beyond $^{208}\mathrm{Pb}$, and do a proton and a neutron closure occur together in a superheavy ground state? ... Predictions include proton gaps at $Z = 114, 120$ or $126$ and neutron gaps at $N = 184$ or $172$. The size of either gap can depend on the number of nucleons of the other species.*

Following peer review, this revision replaces the earlier uncalibrated prior ranking with a **$^{208}\mathrm{Pb}$-constrained Woods–Saxon calibration and uncertainty-quantified ensemble** using the **24 experimental single-particle and single-hole energies around $^{208}\mathrm{Pb}$** tabulated in Schwierz, Wiedenhöver, and Volya (`arXiv:0709.3525`, Table I; stored in `data/pb208_levels_arxiv0709_3525.json`):

1. **Spin–orbit calibration resolves the prior truncation:** Fitting the exact repository Hamiltonian (`solve.cpp`) to all 24 $^{208}\mathrm{Pb}$ levels yields $V_{\mathrm{so}} = 33.85 \pm 1.94\ \mathrm{MeV}\cdot\mathrm{fm}^2$ ($\mathrm{RMS} = 0.4253\ \mathrm{MeV}$), with neutrons alone giving $32.51\ \mathrm{MeV}\cdot\mathrm{fm}^2$ and protons alone giving $36.88\ \mathrm{MeV}\cdot\mathrm{fm}^2$. The fitted coupling lies **$+3.02\sigma$ above** the upper boundary ($28.0\ \mathrm{MeV}\cdot\mathrm{fm}^2$) of the earlier uncalibrated prior (`[16, 28]`).
2. **Constrained closure ranking reverses the uncalibrated leading candidate:** In the $^{208}\mathrm{Pb}$-calibrated covariance posterior ($n = 200$ draws, exact nonlinear $^{208}\mathrm{Pb}$ RMS in $[0.4269, 0.5882]\ \mathrm{MeV}$), **`(114, 184)`** leads unambiguously over **`(120, 184)`**:
   - `(114, 184)`: **195 / 200 (97.5%, 95% bootstrap CI `[95.0%, 99.5%]`)**, $\Delta_{\mathrm{joint}} = 1.6903 \pm 0.1347\ \mathrm{MeV}$ (`1.7412 MeV` at the best fit), strictly bound in **200 / 200** draws.
   - `(120, 184)`: **0 / 200 (0.0%, 95% CI `[0.0%, 0.0%]`)**, $\Delta_{\mathrm{joint}} = 0.9845 \pm 0.1001\ \mathrm{MeV}$ (`0.9818 MeV` at the best fit), strictly bound in **200 / 200** draws.
   - Paired difference $\Delta_{\mathrm{joint}}(114, 184) - \Delta_{\mathrm{joint}}(120, 184) = \mathbf{+0.7058 \pm 0.2050\ \mathrm{MeV}}$ (95% bootstrap CI `[+0.6781, +0.7339] MeV`), positive in **200 / 200 (100.0%)** draws.
   - `(114, 164)`: **5 / 200 (2.5%, 95% CI `[0.5%, 5.0%]`)** — an intruder neutron $1j_{15/2}$ subshell closure at the high-$V_{\mathrm{so}}$ edge (`32.84–40.05 MeV·fm²`).
   - `(126, 184)`: **0 / 200**, $\Delta_{\mathrm{joint}} = 0.3575 \pm 0.2408\ \mathrm{MeV}$, proton-unbound in **200 / 200** draws ($E_{F,p} = +1.149\ \mathrm{MeV}$).
3. **Explicit withdrawal of the proton-binding shift claim `(120, 184) → (114, 184)`:** The earlier title and summary claim that imposing $E_{F,n}, E_{F,p} \le 0$ shifts the leading closure from `(120, 184)` to `(114, 184)` is **WITHDRAWN**:
   - In the $^{208}\mathrm{Pb}$-constrained covariance posterior (`n = 200`), the bound-state cut changes **0 / 200 winners** (`0` lost); both `(114, 184)` and `(120, 184)` are strictly bound in all `200/200` draws.
   - Re-auditing the original 84 archived ensembles against the 24 $^{208}\mathrm{Pb}$ levels reproduces the reviewer's exact split: among the **44 ensembles with $\mathrm{RMS} < 2.0\ \mathrm{MeV}$**, the bound-state cut changes only **1 / 44** winner (`0` lost) and `(120, 184)` stays ahead (`26 → 25` vs `(114, 184)` `14 → 15`); for $\mathrm{RMS} < 1.5\ \mathrm{MeV}$ (`34` ensembles) and $< 1.0\ \mathrm{MeV}$ (`10` ensembles), **0 winners change**. Conversely, the **40 poorly fitting ensembles ($\mathrm{RMS} \ge 2.0\ \mathrm{MeV}$)** account for **31 / 32** of all changed or lost winners (`18 / 18` lost + `13 / 14` changed). Thus the original reversal was an artifact of unrealistic, poorly fitting parameter draws.

**Explicit scope limits (what is NOT claimed):**
- Single-particle level sums $\sum_{i \le F} \varepsilon_i$ are **not** total nuclear binding energies; two-nucleon separation energies ($S_{2p}, S_{2n}$), pairing correlations, residual interactions, effective mass $m^*/m$, and collective/triaxial/octupole deformations are **not** included.
- The 4-parameter fit keeps the repository Hamiltonian structure fixed ($\kappa = 0.63$, $R_{\mathrm{so}} = R$, $a_{\mathrm{so}} = a$, bare nucleon mass $\hbar^2/2m = 20.735\ \mathrm{MeV}\cdot\mathrm{fm}^2$). The `195/200` ranking of `(114, 184)` is therefore **conditional on this $^{208}\mathrm{Pb}$-calibrated spherical Woods–Saxon Hamiltonian**, not an unconditional proof that $^{298}\mathrm{Fl}$ is doubly magic in nature or in self-consistent energy density functionals (Skyrme, Gogny, or relativistic/covariant EDFs).
- The original 16,384-row archive (`data/results_0.json.gz`–`results_3.json.gz`) is retained unaltered solely for provenance and audit of the unconstrained prior.

---

## 2. Model Hamiltonian and Sturm-Sequence Eigensolver

For each nucleus $(Z, N)$ with mass number $A = Z + N$ and nucleon species $\tau \in \{n, p\}$ ($s_\tau = -1$ for neutrons, $+1$ for protons), the radial Schrödinger equation for $u_{nlj}(r) = r R_{nlj}(r)$ on $r \in (0, L]$ with Dirichlet boundary conditions $u(0) = u(L) = 0$ is discretized on a uniform mesh $r_i = i h$ ($i = 1, \dots, n_r$, $n_r = \mathrm{round}(L/h)$):
$$
\left( H_{lj}^{(\tau)} u \right)_i = -t (u_{i+1} - 2 u_i + u_{i-1}) + \left[ V_{\mathrm{WS}}^{(\tau)}(r_i) + V_{\mathrm{so}}(r_i) \langle \mathbf{l}\cdot\mathbf{s} \rangle_{lj} + V_C^{(\tau)}(r_i) + \frac{\hbar^2}{2m} \frac{l(l+1)}{r_i^2} + \epsilon r_i^2 \right] u_i,
$$
where:
- Kinetic parameter: $t = \dfrac{\hbar^2}{2m h^2}$ with $\dfrac{\hbar^2}{2m} = 20.735\ \mathrm{MeV}\cdot\mathrm{fm}^2$.
- Nuclear radius: $R = r_0 A^{1/3}$, Woods–Saxon form factor $w(r) = \bigl[1 + \exp((r-R)/a)\bigr]^{-1}$.
- Isospin-dependent central depth: $V_{\mathrm{WS}}^{(\tau)}(r) = -D \bigl(1 + 0.63\, s_\tau \frac{N - Z}{N + Z}\bigr) w(r)$.
- Derivative spin–orbit term with $\langle \mathbf{l}\cdot\mathbf{s}\rangle_{lj} = \frac{1}{2}l$ ($j = l + \frac{1}{2}$) or $-\frac{1}{2}(l+1)$ ($j = l - \frac{1}{2}$):
  $$
  V_{\mathrm{so}}(r)\langle \mathbf{l}\cdot\mathbf{s}\rangle_{lj} = -V_{\mathrm{so}} \langle \mathbf{l}\cdot\mathbf{s}\rangle_{lj} \frac{w(r)\bigl(1 - w(r)\bigr)}{a r}.
  $$
- Uniformly charged sphere Coulomb potential for protons ($e^2 = 1.43996\ \mathrm{MeV}\cdot\mathrm{fm}$):
  $$
  V_C^{(p)}(r) = e^2 (Z - 1) \begin{cases} \dfrac{3 - r^2/R^2}{2R}, & r < R, \\[6pt] \dfrac{1}{r}, & r \ge R. \end{cases}
  $$
- Angular-momentum cutoff: $l = 0, 1, \dots, 12$, degeneracy $2j + 1$.

The tridiagonal principal-minor Sturm recurrence $q_0 = 1$, $q_i(E) = d_i - E - t^2 / q_{i-1}(E)$ (regularized by $q_i \leftarrow -10^{-15}$ when $|q_i| < 10^{-15}$) counts exact eigenvalues below $E$ by Sylvester's law of inertia. Bisection on $[-110, 18]\ \mathrm{MeV}$ for $40$ steps resolves eigenvalues to $128 \times 2^{-40} \approx 1.16 \times 10^{-10}\ \mathrm{MeV}$. The single-particle shell gap $\Delta_\tau$ is $\varepsilon_{\mathrm{next}} - E_{F,\tau}$ when the Fermi shell is exactly closed and $0$ otherwise; the joint spherical gap is $\Delta_{\mathrm{joint}}(Z, N) = \min(\Delta_n(Z, N), \Delta_p(Z, N))$.

---

## 3. $^{208}\mathrm{Pb}$ Calibration Against `arXiv:0709.3525`

### 3.1 Experimental Single-Particle and Single-Hole Levels

All **24** experimental levels around $^{208}\mathrm{Pb}$ (13 neutron, 11 proton) are transcribed verbatim from Table I of Schwierz, Wiedenhöver, and Volya (`arXiv:0709.3525`, LaTeX source `ws_fit.tex` lines 812–952) into `data/pb208_levels_arxiv0709_3525.json`. At the joint 24-level best fit ($h = 0.08\ \mathrm{fm}$, $L = 24\ \mathrm{fm}$, $n_r = 300$, core $(82, 126)$):

| Species | Kind (source nucleus) | Orbital | $E_{\mathrm{exp}}$ (MeV) | $E_{\mathrm{calc}}$ (MeV) | Residual (MeV) | Source in `arXiv:0709.3525` |
|---|---|---|---:|---:|---:|---|
| n | hole ($^{207}\mathrm{Pb}$) | $1h_{9/2}$ | -11.40 | -11.14 | +0.26 | Gales et al. 1978 |
| n | hole ($^{207}\mathrm{Pb}$) | $2f_{7/2}$ | -9.81 | -10.93 | -1.12 | Gales et al. 1978 |
| n | hole ($^{207}\mathrm{Pb}$) | $1i_{13/2}$ | -9.24 | -9.12 | +0.12 | Gales et al. 1978 |
| n | hole ($^{207}\mathrm{Pb}$) | $3p_{3/2}$ | -8.26 | -8.77 | -0.51 | ENSDF $A=207$ |
| n | hole ($^{207}\mathrm{Pb}$) | $2f_{5/2}$ | -7.94 | -8.49 | -0.55 | ENSDF $A=207$ |
| n | hole ($^{207}\mathrm{Pb}$) | $3p_{1/2}$ | -7.37 | -7.81 | -0.44 | ENSDF $A=207$ |
| n | particle ($^{209}\mathrm{Pb}$) | $2g_{9/2}$ | -3.94 | -4.39 | -0.45 | ENSDF $A=209$ |
| n | particle ($^{209}\mathrm{Pb}$) | $1i_{11/2}$ | -3.16 | -3.28 | -0.12 | ENSDF $A=209$ |
| n | particle ($^{209}\mathrm{Pb}$) | $1j_{15/2}$ | -2.51 | -2.50 | +0.01 | ENSDF $A=209$ |
| n | particle ($^{209}\mathrm{Pb}$) | $3d_{5/2}$ | -2.37 | -2.44 | -0.07 | ENSDF $A=209$ |
| n | particle ($^{209}\mathrm{Pb}$) | $4s_{1/2}$ | -1.90 | -1.73 | +0.17 | ENSDF $A=209$ |
| n | particle ($^{209}\mathrm{Pb}$) | $2g_{7/2}$ | -1.44 | -1.15 | +0.29 | ENSDF $A=209$ |
| n | particle ($^{209}\mathrm{Pb}$) | $3d_{3/2}$ | -1.40 | -1.07 | +0.33 | ENSDF $A=209$ |
| p | hole ($^{207}\mathrm{Tl}$) | $1g_{7/2}$ | -12.00 | -11.84 | +0.16 | Grabmeyer et al. 1992 |
| p | hole ($^{207}\mathrm{Tl}$) | $2d_{5/2}$ | -9.82 | -9.80 | +0.02 | Grabmeyer et al. 1992 |
| p | hole ($^{207}\mathrm{Tl}$) | $1h_{11/2}$ | -9.36 | -8.67 | +0.69 | Grabmeyer et al. 1992 |
| p | hole ($^{207}\mathrm{Tl}$) | $2d_{3/2}$ | -8.36 | -8.31 | +0.05 | Grabmeyer et al. 1992 |
| p | hole ($^{207}\mathrm{Tl}$) | $3s_{1/2}$ | -8.01 | -7.67 | +0.34 | Grabmeyer et al. 1992 |
| p | particle ($^{209}\mathrm{Bi}$) | $1h_{9/2}$ | -3.80 | -4.49 | -0.69 | ENSDF $A=209$ |
| p | particle ($^{209}\mathrm{Bi}$) | $2f_{7/2}$ | -2.90 | -3.10 | -0.20 | ENSDF $A=209$ |
| p | particle ($^{209}\mathrm{Bi}$) | $1i_{13/2}$ | -2.10 | -2.14 | -0.04 | ENSDF $A=209$ |
| p | particle ($^{209}\mathrm{Bi}$) | $2f_{5/2}$ | -0.97 | -0.73 | +0.24 | ENSDF $A=209$ |
| p | particle ($^{209}\mathrm{Bi}$) | $3p_{3/2}$ | -0.68 | -0.38 | +0.30 | ENSDF $A=209$ |
| p | particle ($^{209}\mathrm{Bi}$) | $3p_{1/2}$ | -0.16 | +0.56 | +0.72 | ENSDF $A=209$ |

### 3.2 Fit Summary, Uncertainties, and Robustness Checks

Nonlinear least-squares fits (Nelder–Mead multi-start) to the exact Hamiltonian at $h = 0.08\ \mathrm{fm}$, $L = 24\ \mathrm{fm}$ ($n_r = 300$), plus robustness checks for the particle-core convention of Schwierz et al. (particles at $A+1$), excluding the slightly Coulomb-confined positive-energy $p\,3p_{1/2}$ state, and refining the radial mesh:

| Fit | $r_0$ (fm) | $a$ (fm) | $D$ (MeV) | $V_{\mathrm{so}}$ ($\mathrm{MeV}\cdot\mathrm{fm}^2$) | $\mathrm{RMS}_{\mathrm{all}}$ | $\mathrm{RMS}_n$ | $\mathrm{RMS}_p$ | $\Delta_{\mathrm{joint}}(114,184)$ | $\Delta_{\mathrm{joint}}(120,184)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Joint 24 levels (core `82,126`)** | **1.2755** | **0.6962** | **51.372** | **33.851** | **0.4253** | 0.4418 | 0.4049 | **1.7412** | 0.9818 |
| Neutrons only (13 levels) | 1.3270 | 0.6910 | 47.773 | 32.512 | 0.6557 | **0.3230** | 0.9027 | **1.5425** | 1.0347 |
| Protons only (11 levels) | 1.2625 | 0.7431 | 52.658 | 36.885 | 0.4966 | 0.6069 | **0.3204** | **1.7521** | 0.7799 |
| Schwierz $A+1$ cores (24 levels) | 1.2801 | 0.6964 | 51.188 | 33.841 | 0.4323 | 0.4656 | 0.3892 | **1.7257** | 0.9871 |
| Joint 23 levels (excl. $p\,3p_{1/2}$) | 1.2728 | 0.6873 | 51.434 | 33.994 | 0.4288 | 0.4307 | 0.4265 | **1.7574** | 0.9907 |
| Fine mesh ($h=0.05, L=28$; 24 levels) | 1.2756 | 0.6971 | 51.382 | 33.859 | 0.4255 | — | — | — | — |

Linearized covariance $\Sigma = \hat{\sigma}^2 (J^\top J)^{-1}$ at the 24-level core `(82, 126)` optimum ($\hat{\sigma} = \sqrt{\mathrm{RSS}/20} = 0.4659\ \mathrm{MeV}$, i.e., reduced $\chi^2_\nu = 1$) gives $1\sigma$ uncertainties:
- $r_0 = 1.2755 \pm 0.0168\ \mathrm{fm}$,
- $a = 0.6962 \pm 0.0253\ \mathrm{fm}$,
- $D = 51.372 \pm 1.074\ \mathrm{MeV}$,
- $V_{\mathrm{so}} = 33.851 \pm 1.938\ \mathrm{MeV}\cdot\mathrm{fm}^2$.

The dominant correlation is the standard radius–depth degeneracy $\rho(r_0, D) = -0.982$, while $V_{\mathrm{so}}$ is nearly uncorrelated with the central parameters ($|\rho| \le 0.16$). Box-size convergence of the slightly unbound $p\,3p_{1/2}$ level is verified at `0.5392 MeV` ($h=0.12, L=20/24$), `0.5604 MeV` ($h=0.08, L=20/24$), and `0.5708 MeV` ($h=0.05, L=28/32$). In **all five** named optima, `(114, 184)` exceeds `(120, 184)` by `0.51–0.97 MeV`.

---

## 4. $^{208}\mathrm{Pb}$-Constrained Closure Ranking and Uncertainties

Two constrained ensembles were evaluated on the exact matched grid $Z \in \{108, 110, \dots, 130\} \times N \in \{162, 164, \dots, 192\}$ (`192` nuclei per draw, plus extra $N = 198$ checks for $Z \in \{114, 120, 126\}$, totaling `195` nuclei/draw) at $h = 0.08\ \mathrm{fm}$, $L = 24\ \mathrm{fm}$, $n_r = 300$ (saved in `data/pb208_constrained_results.jsonl.gz`, generated by `data/pb208_constrained_gen.cpp.gz`, NumPy `default_rng(20261225)`):

1. **Primary — Covariance posterior $\mathcal{N}(\hat{\theta}, \Sigma)$ (`n = 200`):** Exact nonlinear $^{208}\mathrm{Pb}$ RMS spans `[0.4269, 0.5882] MeV` (median `0.4605 MeV`); $V_{\mathrm{so}} \in [27.965, 40.055]\ \mathrm{MeV}\cdot\mathrm{fm}^2$ (mean `33.832`).
2. **Robustness — Expanded uniform box (`V_so ∈ [16, 48]`):** `1,500` uniform draws over $r_0 \in [1.18, 1.38]\ \mathrm{fm}$, $a \in [0.55, 0.85]\ \mathrm{fm}$, $D \in [44, 58]\ \mathrm{MeV}$, $V_{\mathrm{so}} \in [16, 48]\ \mathrm{MeV}\cdot\mathrm{fm}^2$, retaining all **485** draws with $\mathrm{RMS} < 2.0\ \mathrm{MeV}$ (`333` with $< 1.5\ \mathrm{MeV}$, `161` with $< 1.0\ \mathrm{MeV}$).

### 4.1 Primary Ranking: Covariance Posterior (`n = 200`, 0 ties, 2000 bootstrap resamples)

| Candidate $(Z, N)$ | Wins (all) [95% CI] | Wins (bound) [95% CI] | Mean $\Delta_{\mathrm{joint}} \pm \mathrm{SD}$ (MeV) | $\overline{\Delta_n}$ | $\overline{\Delta_p}$ | $\overline{E_{F,n}}$ | $\overline{E_{F,p}}$ | Bound & $\Delta_{\mathrm{joint}} > 0$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`(114, 184)`** | **195/200 (97.5%) `[95.0, 99.5]`** | **195/200 (97.5%) `[95.0, 99.5]`** | **1.6903 ± 0.1347** | 2.2052 | 1.6930 | -6.1934 | -5.0632 | **200/200** |
| `(114, 164)` | 5/200 (2.5%) `[0.5, 5.0]` | 5/200 (2.5%) `[0.5, 5.0]` | 1.3344 ± 0.2047 | 1.3345 | 1.7977 | -9.0052 | -1.9070 | 200/200 |
| `(120, 184)` | 0/200 (0.0%) `[0.0, 0.0]` | 0/200 (0.0%) `[0.0, 0.0]` | 0.9845 ± 0.1001 | 2.1740 | 0.9845 | -7.1053 | -1.9381 | 200/200 |
| `(120, 178)` | 0/200 (0.0%) | 0/200 (0.0%) | 0.9437 ± 0.0975 | 1.0095 | 0.9459 | -8.3234 | -0.9973 | 200/200 |
| `(114, 178)` | 0/200 (0.0%) | 0/200 (0.0%) | 0.8881 ± 0.1245 | 0.8881 | 1.7249 | -7.3206 | -4.1492 | 200/200 |
| `(126, 184)` | 0/200 (0.0%) `[0.0, 0.0]` | 0/200 (0.0%) `[0.0, 0.0]` | 0.3575 ± 0.2408 | 2.1218 | 0.3575 | -8.0066 | **+1.1489** | **0/200** |
| `(120, 198)` | 0/200 (0.0%) | 0/200 (0.0%) | 0.0547 ± 0.1312 | 0.0547 | 1.0628 | -4.7029 | -4.0353 | 51/200 |
| `(114, 198)` | 0/200 (0.0%) | 0/200 (0.0%) | 0.0199 ± 0.0836 | 0.0199 | 1.6187 | -3.6242 | -7.0948 | 22/200 |
| `(120, 172)` | 0/200 (0.0%) | 0/200 (0.0%) | 0.0106 ± 0.0400 | 0.0106 | 0.9039 | -8.3736 | -0.0299 | 21/200 |
| `(126, 198)` | 0/200 (0.0%) | 0/200 (0.0%) | 0.0105 ± 0.0279 | 0.1161 | 0.1795 | -5.7579 | -0.9326 | 36/200 |
| `(114, 172)` | 0/200 (0.0%) | 0/200 (0.0%) | 0.0035 ± 0.0227 | 0.0035 | 1.7565 | -7.3474 | -3.2076 | 8/200 |

- **Paired gap margin:** $\Delta_{\mathrm{joint}}(114, 184) - \Delta_{\mathrm{joint}}(120, 184) = +0.7058 \pm 0.2050\ \mathrm{MeV}$ (bootstrap 95% CI `[+0.6781, +0.7339] MeV`), strictly positive in **200 / 200 (100.0%)** draws.
- **Bound-state cut:** **0 / 200** winners change (`0` lost).
- **Highest occupied orbitals:** At `(114, 184)`, neutrons universally close $3d_{3/2}$ (`200/200`), while protons split between $2f_{7/2}$ (`108/200`) and $1i_{13/2}$ (`92/200`). At `(120, 184)`, protons universally close $2f_{5/2}$ (`200/200`) and neutrons close $3d_{3/2}$ (`199/200`). At `(114, 164)` (the 5 high-$V_{\mathrm{so}}$ winners), neutrons close the intruder $1j_{15/2}$ orbital (`5/5`).
- **Constrained cross-species trends (posterior means, MeV):**
  - $\Delta_n(Z, N=184)$ for $Z = 108, 114, 120, 126$: `2.2243 → 2.2052 → 2.1740 → 2.1218` (strictly decreasing, $-4.6\%$; at best fit: `2.2295 → 2.2181 → 2.2111 → 2.2072`, $-1.0\%$).
  - $\Delta_p(Z=126, N)$ for $N = 172, 178, 184, 192, 198$: `0.5629 → 0.4540 → 0.3575 → 0.2474 → 0.1795` (strictly decreasing).
  - $\Delta_p(Z=120, N)$ for $N = 172, 178, 184, 192, 198$: `0.9039 → 0.9459 → 0.9845 → 1.0312 → 1.0628` (strictly increasing).
  - $\Delta_p(Z=114, N)$ for $N = 172, 178, 184, 192, 198$: `1.7565 → 1.7249 → 1.6930 → 1.6503 → 1.6187` (strictly decreasing).
  - Both $N = 172$ and $N = 198$ fail to form persistent spherical closures in the $^{208}\mathrm{Pb}$-calibrated posterior ($\Delta_{\mathrm{joint}} = 0$ at the best fit for all $Z \in \{114, 120, 126\}$).

### 4.2 Broad-Box Robustness (`V_so ∈ [16, 48]`, Filtered by $^{208}\mathrm{Pb}$ RMS)

Even under a broad flat box (which still admits low-$V_{\mathrm{so}}$ draws down to `16–20` as well as extreme high-$V_{\mathrm{so}}$ draws up to `48`), `(114, 184)` exceeds `(120, 184)` in win count and mean $\Delta_{\mathrm{joint}}$ at every RMS threshold:

| Threshold | $n$ | `(114,184)` wins all / bnd | `(120,184)` wins all / bnd | `(114,164)` wins all / bnd | `(126,184)` wins all / bnd | $\Delta_{\mathrm{joint}}(114,184) - (120,184)$ [95% CI] | Bound-cut changed (lost) |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\mathrm{RMS} < 1.0$ | 161 | 49 / 61 (30.4% / 37.9%) | 38 / 45 (23.6% / 28.0%) | 51 / 51 (31.7% / 31.7%) | 19 / 1 (11.8% / 0.6%) | `+0.3361 ± 0.5798` `[+0.2464, +0.4270]` | 19/161 (0) |
| $\mathrm{RMS} < 1.5$ | 333 | 96 / 114 (28.8% / 34.2%) | 88 / 102 (26.4% / 30.6%) | 97 / 97 (29.1% / 29.1%) | 34 / 3 (10.2% / 0.9%) | `+0.1906 ± 0.6864` `[+0.1171, +0.2641]` | 34/333 (0) |
| $\mathrm{RMS} < 2.0$ | 485 | 140 / 174 (28.9% / 35.9%) | 129 / 147 (26.6% / 30.3%) | 145 / 136 (29.9% / 28.0%) | 45 / 4 (9.3% / 0.8%) | `+0.2084 ± 0.7051` `[+0.1454, +0.2692]` | 55/485 (0) |

Crucially, the bound-state transitions in the broad uniform sample are **dominated by proton-unbound `(126, 184)`**, not a `(120, 184) → (114, 184)` shift:
- At $\mathrm{RMS} < 1.0\ \mathrm{MeV}$: `18/19` transitions come from `(126, 184)` (`11 → (114, 184)`, `7 → (120, 184)`), `1/19` from `(126, 164) → (114, 184)`, and **`0/19` from `(120, 184)`**.
- At $\mathrm{RMS} < 2.0\ \mathrm{MeV}$: `41/55` transitions come from `(126, 184)` (`22 → (114, 184)`, `19 → (120, 184)`), `9/55` from `(114, 164) → (114, 184)`, `3/55` from `(120, 172)`, `1/55` from `(126, 164)`, and only **`1/55` from `(120, 184) → (114, 184)`**.
- `(114, 164)` wins in the extreme high-$V_{\mathrm{so}}$ tail (`mean V_so = 37.65 MeV·fm²` at `< 1.0`, `39.43` at `< 2.0`), while `(120, 184)` wins exclusively below the $^{208}\mathrm{Pb}$ optimum (`V_so <= 30.24 MeV·fm²`).

---

## 5. Provenance Audit of the Original Uncalibrated 84-Ensemble Archive

The original 16,384-row archive (`data/results_0.json.gz`–`data/results_3.json.gz`; four `(h, L)` tasks with `21` complete matched ensembles of `192` nuclei each, sampled uniformly over $r_0 \in [1.20, 1.30]\ \mathrm{fm}$, $a \in [0.57, 0.74]\ \mathrm{fm}$, $D \in [48, 54]\ \mathrm{MeV}$, $V_{\mathrm{so}} \in [16, 28]\ \mathrm{MeV}\cdot\mathrm{fm}^2$) is preserved unchanged for provenance. Evaluating the exact 24-level $^{208}\mathrm{Pb}$ RMS (range `[0.6471, 5.9602] MeV`, median `1.8899 MeV`) on all 84 ensembles yields:

| Archived subset | Ensembles | Winners (all) | Winners (bound only) | Changed or lost | Lost |
|---|---:|---|---|---:|---:|
| **All 84 (unconstrained prior)** | 84 | `(120,184)`: 52, `(114,184)`: 23, `(120,172)`: 6, `(126,184)`: 2, `(114,178)`: 1 | `(114,184)`: 33, `(120,184)`: 26, `(120,172)`: 6, `(114,178)`: 1, none: 18 | 32 | 18 |
| $\mathrm{RMS} < 2.0\ \mathrm{MeV}$ | 44 | `(120,184)`: 26, `(114,184)`: 14, `(120,172)`: 3, `(114,178)`: 1 | `(120,184)`: 25, `(114,184)`: 15, `(120,172)`: 3, `(114,178)`: 1 | **1** | **0** |
| $\mathrm{RMS} \ge 2.0\ \mathrm{MeV}$ | 40 | `(120,184)`: 26, `(114,184)`: 9, `(120,172)`: 3, `(126,184)`: 2 | `(114,184)`: 18, none: 18, `(120,172)`: 3, `(120,184)`: 1 | **31** | **18** |
| $\mathrm{RMS} < 1.5\ \mathrm{MeV}$ | 34 | `(120,184)`: 20, `(114,184)`: 12, `(120,172)`: 2 | identical | **0** | **0** |
| $\mathrm{RMS} < 1.0\ \mathrm{MeV}$ | 10 | `(120,184)`: 6, `(114,184)`: 3, `(120,172)`: 1 | identical | **0** | **0** |

The Schwierz $A+1$ core convention yields the **exact same** `44 / 40` split and `1 / 31` changed-or-lost counts at `2.0 MeV`. Even within the `44` old ensembles with $\mathrm{RMS} < 2.0\ \mathrm{MeV}$, `(120, 184)` stayed ahead only because the old prior truncated $V_{\mathrm{so}} \le 28.0\ \mathrm{MeV}\cdot\mathrm{fm}^2$, excluding the true $^{208}\mathrm{Pb}$ optimum ($33.85 \pm 1.94\ \mathrm{MeV}\cdot\mathrm{fm}^2$).

---

## 6. Independent Verification (`verify.py` / `verify.sh`)

`PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (pure Python 3 stdlib, zero external packages) verifies:
- SHA-256 digests and sizes of all 6 original archive files (`data/manifest.json`) and all 3 new $^{208}\mathrm{Pb}$-constrained files (`data/pb208_manifest.json`).
- Full audit of all `16,384` archived rows and `84` matched ensembles, including exact recomputation of the 24-level $^{208}\mathrm{Pb}$ RMS (both core `(82, 126)` and Schwierz $A+1$) on all `84` ensembles.
- Full audit of all `690` constrained records (`5` named optima, `200` covariance-posterior draws, `485` expanded-box draws with $\mathrm{RMS} < 2.0\ \mathrm{MeV}$), exact grid ordering, winner counts, bound-cut transitions, deterministic 2000-resample bootstrap 95% CIs, paired gap differences, and monotonic cross-species trends.
- Pure-Python radial Sturm-bisection recomputation of:
  - `16` archived nucleon channels (`max_fermi_err = 2.583e-9 MeV`, `max_gap_err = 4.684e-10 MeV`, `max_sumE_err = 2.702e-7 MeV`, `max_rms_err = 1.746e-6 fm²`),
  - `9` constrained draws' 24-level $^{208}\mathrm{Pb}$ RMS (`max_pb208_rms_err = 2.557e-6 MeV`),
  - `14` constrained superheavy nucleon channels (`max_fermi_err = 7.068e-7 MeV`, `max_gap_err = 2.687e-7 MeV`).
- **16 / 16 fail-closed tamper tests** rejected; byte-identical output across two consecutive runs (`check_output.txt` SHA-256: `4400d14851161721a10dc1acb3e8d7b806874d54acb566e2920cfdc1712017c3`).

---

## 7. References (Verified)

1. N. Schwierz, I. Wiedenhöver, and A. Volya, *"Parameterization of the Woods-Saxon Potential for Shell-Model Calculations"*, arXiv:[0709.3525](https://arxiv.org/abs/0709.3525) (2007), Table I ($^{208}\mathrm{Pb}$ single-particle levels; underlying sources: M. J. Martin, Nucl. Data Sheets **70**, 315 (1993) [$A=207$]; M. J. Martin, Nucl. Data Sheets **63**, 723 (1991) [$A=209$]; S. Gales, G. M. Crawley, D. Weber, and B. Zwieglinki, Phys. Rev. C **18**, 2475 (1978); P. Grabmeyer *et al.*, J. Phys. G **18**, 1753 (1992)).
2. M. Bender, K. Rutz, P.-G. Reinhard, J. A. Maruhn, and W. Greiner, *"Shell structure of superheavy nuclei in self-consistent mean-field models"*, Phys. Rev. C **60**, 034304 (1999), DOI: [10.1103/PhysRevC.60.034304](https://doi.org/10.1103/PhysRevC.60.034304), arXiv:[nucl-th/9906030](https://arxiv.org/abs/nucl-th/9906030).
3. J. Warbinek *et al.*, *"Smooth trends in fermium charge radii and the impact of shell effects"*, Nature **634**, 1075–1079 (2024), DOI: [10.1038/s41586-024-08062-z](https://www.nature.com/articles/s41586-024-08062-z).
4. D. Ackermann, *"Decay spectroscopy of heavy and superheavy nuclei"*, Prog. Part. Nucl. Phys. **147**, 104215 (2026), arXiv:[2501.04053](https://arxiv.org/abs/2501.04053).
5. X. Q. Yang, R. Y. Hu, R. N. Mao, J. Xiang, and Z. P. Li, *"Systematic study of superheavy nuclei within a microscopic collective Hamiltonian: Impact of quantum shape fluctuations"*, arXiv:[2603.10361](https://arxiv.org/abs/2603.10361) (2026).
6. Y.-M. Jiang, X. Lu, T. M. Shneidman, N. V. Antonenko, and S.-G. Zhou, *"Flat 'Island of Stability' of Superheavy Nuclei"*, arXiv:[2611.09099](https://arxiv.org/abs/2611.09099) (2026).
