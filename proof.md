# PC-012453: Joint Proton and Neutron Spherical Shell Closures in a Matched Radial Woods–Saxon Ensemble Beyond $^{208}\mathrm{Pb}$

## 1. Scope and Problem Statement

Physics Commons problem **`PC-012453`** (`PC-12453`) asks:

> *Which proton and neutron numbers, $Z$ and $N$, mark the next spherical shell closures beyond $^{208}\mathrm{Pb}$, and do a proton and a neutron closure occur together in a superheavy ground state? ... Predictions include proton gaps at $Z = 114, 120$ or $126$ and neutron gaps at $N = 184$ or $172$. The size of either gap can depend on the number of nucleons of the other species.*

This submission provides a **machine-verified partial numerical result** based on an independent-particle spherical Woods–Saxon Hamiltonian solved across a matched grid of $Z \in \{108, 110, \dots, 130\}$ and $N \in \{162, 164, \dots, 192\}$ ($192$ nuclei per parameter draw; $84$ complete matched ensembles totaling $16{,}384$ rows across four mesh/box configurations).

**Explicit scope limits (what is NOT claimed):**
- Single-particle level sums $\sum_{i \le F} \varepsilon_i$ are **not** total nuclear binding energies; two-nucleon separation energies ($S_{2p}, S_{2n}$), pairing correlations, residual interactions, and collective/triaxial/octupole deformations are **not** included.
- The Woods–Saxon parameters $(r_0, a, D, V_{\mathrm{so}})$ sample an **uncalibrated sensitivity prior** over `r0 in [1.2012, 1.2997] fm`, `a in [0.5706, 0.7391] fm`, `D in [48.1343, 53.9164] MeV`, and `V_so in [16.0107, 27.9501] MeV fm^2` (extracted directly across all 16,384 archived rows, `q = 0`, 84 complete matched ensembles) rather than fitting a self-consistent density functional (Skyrme, Gogny, or covariant/relativistic EDF) or experimental $^{208}\mathrm{Pb}$ single-particle spectra/spin-orbit splittings. **All ensemble win fractions and rankings between $(120, 184)$, $(114, 184)$, and $(126, 184)$ are therefore reported strictly as properties conditional on this chosen prior, not as unconditional predictions of the leading joint shell closure.**
- Therefore, this work **does not settle** the experimental or self-consistent ground-state double magicity of $^{298}\mathrm{Fl}$ ($Z=114, N=184$), $^{304}120$ ($Z=120, N=184$), or $^{310}126$ ($Z=126, N=184$). It delivers a reproducible, exact audit of how spherical joint gaps behave under parameter variation, species interdependence, and proton-binding thresholds.

---

## 2. Model Hamiltonian and Sturm-Sequence Eigensolver

For each nucleus $(Z, N)$ with mass number $A = Z + N$ and nucleon species $\tau \in \{n, p\}$ ($s_\tau = -1$ for neutrons, $+1$ for protons), the radial Schrödinger equation for $u_{nlj}(r) = r R_{nlj}(r)$ on $r \in (0, L]$ with Dirichlet boundary conditions $u(0) = u(L) = 0$ is discretized on a uniform mesh $r_i = i h$ ($i = 1, \dots, n_r$, $n_r = \mathrm{round}(L/h)$):
$$
\left( H_{lj}^{(\tau)} u \right)_i = -t (u_{i+1} - 2 u_i + u_{i-1}) + \left[ V_{\mathrm{WS}}^{(\tau)}(r_i) + V_{\mathrm{so}}(r_i) \langle \mathbf{l}\cdot\mathbf{s} \rangle_{lj} + V_C^{(\tau)}(r_i) + \frac{\hbar^2}{2m} \frac{l(l+1)}{r_i^2} + \epsilon r_i^2 \right] u_i,
$$
where:
- Kinetic parameter: $t = \dfrac{\hbar^2}{2m h^2}$ with $\dfrac{\hbar^2}{2m} = 20.735\ \mathrm{MeV}\cdot\mathrm{fm}^2$.
- Nuclear radius: $R = r_0 A^{1/3}$, Woods–Saxon form factor $w(r) = \bigl[1 + \exp((r-R)/a)\bigr]^{-1}$.
- Isospin-dependent central depth:
  $$
  V_{\mathrm{WS}}^{(\tau)}(r) = -D \left( 1 + 0.63\, s_\tau \frac{N - Z}{N + Z} \right) w(r).
  $$
- Derivative spin-orbit term with $\langle \mathbf{l}\cdot\mathbf{s}\rangle_{lj} = \frac{1}{2}l$ for $j = l + \frac{1}{2}$ and $-\frac{1}{2}(l+1)$ for $j = l - \frac{1}{2}$ ($l \ge 1$):
  $$
  V_{\mathrm{so}}(r)\langle \mathbf{l}\cdot\mathbf{s}\rangle_{lj} = -V_{\mathrm{so}} \langle \mathbf{l}\cdot\mathbf{s}\rangle_{lj} \frac{w(r)\bigl(1 - w(r)\bigr)}{a r}.
  $$
  Note that $w'(r) = -w(1-w)/a$, so $-V_{\mathrm{so}} \langle \mathbf{l}\cdot\mathbf{s}\rangle \frac{1}{r}\frac{dw}{dr}$ has the standard attractive sign for aligned spin-orbit states ($j = l + \frac{1}{2}$, lowering e.g. $1h_{11/2}$, $1i_{13/2}$, $1j_{15/2}$).
- Uniformly charged sphere Coulomb potential for protons ($\tau = p$, $e^2 = 1.43996\ \mathrm{MeV}\cdot\mathrm{fm}$):
  $$
  V_C^{(p)}(r) = e^2 (Z - 1) \begin{cases} \dfrac{3 - r^2/R^2}{2R}, & r < R, \\[6pt] \dfrac{1}{r}, & r \ge R. \end{cases}
  $$
- Angular-momentum cutoff: $l = 0, 1, \dots, 12$, with degeneracy $2j + 1 = 2l + s + 1$ ($s = \pm 1$; $s = +1$ only for $l = 0$).

### 2.1 Tridiagonal Sturm Sequence Property
For each partial wave $(l, j)$, $H_{lj}^{(\tau)}$ is a real symmetric tridiagonal matrix with diagonal $d_i$ and constant nonzero off-diagonal $-t$. The principal-minor ratio recurrence
$$
q_0 = 1, \qquad q_i(E) = d_i - E - \frac{t^2}{q_{i-1}(E)} \quad (i = 1, \dots, n_r)
$$
(regularized by setting $q_i \leftarrow -10^{-15}$ if $|q_i| < 10^{-15}$) computes the exact LDL$^\top$ pivot signs of $H_{lj}^{(\tau)} - E I$. By Sylvester's law of inertia, the count of strictly negative pivots $\#\{i : q_i(E) < 0\}$ equals the exact number of eigenvalues strictly below $E$. Bisection on $[-110, 18]\ \mathrm{MeV}$ for $40$ steps resolves each eigenvalue to resolution $128 \times 2^{-40} \approx 1.16 \times 10^{-10}\ \mathrm{MeV}$.

### 2.2 Shell Gap and Hellmann–Feynman Radius
Filling single-particle states in ascending energy order until particle count $M \in \{N, Z\}$ is exhausted yields the Fermi energy $E_{F,\tau}$, highest occupied orbital $(l, 2j)$, occupied energy sum $S_\tau = \sum_k n_k \varepsilon_k$, and single-particle shell gap
$$
\Delta_\tau = \begin{cases} \varepsilon_{\mathrm{next}} - E_{F,\tau}, & \text{if the Fermi shell is exactly closed}, \\ 0, & \text{otherwise.} \end{cases}
$$
The joint spherical closure metric on a nucleus $(Z, N)$ is
$$
\Delta_{\mathrm{joint}}(Z, N) = \min\!\bigl(\Delta_n(Z, N),\; \Delta_p(Z, N)\bigr).
$$
With perturbation $\epsilon r^2$ ($\epsilon = 10^{-5}\ \mathrm{MeV}\cdot\mathrm{fm}^{-2}$, $q = 0$), the centered finite difference $(S_\tau(+\epsilon) - S_\tau(-\epsilon)) / (2\epsilon M)$ gives the mean-square orbital radius $\langle r^2 \rangle_\tau$ by the Hellmann–Feynman theorem.

---

## 3. Ensemble Design and Independent Verification

The archive `data/results_0.json.gz`–`data/results_3.json.gz` contains four tasks, each with $4{,}096$ rows spanning $21$ complete matched ensembles of $192$ nuclei ($21 \times 192 = 4{,}032$) plus one trailing partial group of $64$ nuclei:

| Task | Mesh $h$ (fm) | Box $L$ (fm) | Grid points $n_r$ | Rows | Complete ensembles |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.12 | 20 | 167 | 4,096 | 21 |
| 1 | 0.08 | 20 | 250 | 4,096 | 21 |
| 2 | 0.12 | 24 | 200 | 4,096 | 21 |
| 3 | 0.08 | 24 | 300 | 4,096 | 21 |

Within each ensemble, all $192$ nuclei share a single uniform random draw:
- $r_0 \in [1.20, 1.30]\ \mathrm{fm}$,
- $a \in [0.57, 0.74]\ \mathrm{fm}$,
- $D \in [48.0, 54.0]\ \mathrm{MeV}$,
- $V_{\mathrm{so}} \in [16.0, 28.0]\ \mathrm{MeV}\cdot\mathrm{fm}^2$.

**Methodological note on PRNG seeding:** In `solve.cpp`, the seed is `12453 * 10^7 + 10^5 * task + group`. Different `(h, L)` tasks therefore draw *independent* parameter realizations rather than reusing the same potentials across meshes/boxes. Task-to-task comparison accordingly tests ensemble-mean stability rather than pointwise discretization convergence.

**Independent Python verification (`verify.py`):**
- Recomputes SHA-256 digests and sizes of all 6 compressed artifacts against `data/manifest.json`.
- Audits all `16,384` rows for exact `(Z, N)` grid ordering, finiteness, parameter bounds, non-negative gaps, valid `(l, 2j)`, positive `rms`, negative `nSum`, and intra-ensemble parameter identity across all `84` complete ensembles.
- Independently re-runs the radial Woods–Saxon Sturm-bisection eigensolver (and Hellmann–Feynman finite difference) in pure Python stdlib on `8` representative nuclei (`(108,162)` and `(120,184)` across all 4 tasks, `16` nucleon channels total), reproducing every reported Fermi energy, gap, quantum number `(l, 2j)`, energy sum, and `rms` radius to floating-point/JSON-truncation precision.
- Runs **12/12 fail-closed tamper tests**.

---

## 4. Verified Results

### 4.1 Joint Closure Candidates Across All 84 Complete Ensembles

Maximizing $\Delta_{\mathrm{joint}} = \min(\Delta_n, \Delta_p)$ within each of the $84$ complete matched ensembles yields **0 ties** and **0 zero-joint ensembles**:

| Candidate $(Z, N)$ | Ensemble wins (all) | Joint $>0$ (all) | Mean $\Delta_{\mathrm{joint}}$ (MeV) | Max $\Delta_{\mathrm{joint}}$ (MeV) | Mean $\Delta_n$ (nz) | Mean $\Delta_p$ (nz) | Strictly bound $(E_{F,n}, E_{F,p} \le 0)$ | Wins (bound only) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`(120, 184)`** | **52 / 84 (61.9%)** | **84 / 84 (100.0%)** | **1.1856** | 1.5807 | 1.9742 | 1.2799 | 45 / 84 (45 joint $>0$) | 26 / 84 (31.0%) |
| **`(114, 184)`** | **23 / 84 (27.4%)** | **82 / 84 (97.6%)** | **0.8465** | **1.6059** | 2.1570 | 0.8916 | 66 / 84 (64 joint $>0$) | **33 / 84 (39.3%)** |
| `(120, 172)` | 6 / 84 (7.1%) | 64 / 84 (76.2%) | 0.3474 | 1.0902 | 0.4594 | 1.3028 | 22 / 84 (22 joint $>0$) | 6 / 84 (7.1%) |
| `(126, 184)` | 2 / 84 (2.4%) | 36 / 84 (42.9%) | 0.2064 | 1.2027 | 2.5710 | 0.4817 | 18 / 84 (1 joint $>0$) | 0 / 84 (0.0%) |
| `(114, 178)` | 1 / 84 (1.2%) | 79 / 84 (94.0%) | 0.6885 | 1.1709 | 0.8047 | 0.9259 | — | 1 / 84 (1.2%) |

Key structural findings:
1. **$N = 184$ dominates:** $77 / 84$ ($91.7\%$) of all ensemble winners lie at $N = 184$, versus $6 / 84$ at $N = 172$ and $1 / 84$ at $N = 178$.
2. **Parameter regime splitting $Z = 120$ vs $Z = 114$ vs $N = 172$:**
   - `(120, 184)` wins across moderate spin-orbit coupling ($\overline{V_{\mathrm{so}}} = 21.23\ \mathrm{MeV}\cdot\mathrm{fm}^2$, range $[16.01, 27.70]$) and larger diffusivity ($\bar{a} = 0.682\ \mathrm{fm}$). Its highest occupied proton orbital is universally $2f_{5/2}$ (`(l, 2j) = (3, 5)`, $84/84$ ensembles); its neutron orbital alternates between $4s_{1/2}$ ($47/84$) and $3d_{3/2}$ ($37/84$).
   - `(114, 184)` wins at **stronger spin-orbit coupling** ($\overline{V_{\mathrm{so}}} = 26.05\ \mathrm{MeV}\cdot\mathrm{fm}^2$, range $[21.17, 27.95]$), where the $1i_{11/2}$–$2f_{7/2}$ proton spacing opens above $Z = 114$.
   - `(120, 172)` wins exclusively at **weak spin-orbit and small diffusivity** ($\overline{V_{\mathrm{so}}} = 17.93\ \mathrm{MeV}\cdot\mathrm{fm}^2$, $\bar{a} = 0.595\ \mathrm{fm}$).
3. **Coulomb-confined quasibound proton Fermi levels (crucial caveat):** Across all $16{,}384$ rows, **$9{,}550$ ($58.3\%$)** have $E_{F,p} > 0$ and **$265$ ($1.6\%$)** have $E_{F,n} > 0$; only **$6{,}720$ ($41.0\%$)** satisfy both $E_{F,n} \le 0$ and $E_{F,p} \le 0$. Restricting strictly to bound states reverses the top-line winner from `(120, 184)` (`26/84`) to **`(114, 184)` (`33/84`)**, leaves **`18/84` (`21.4%`)** ensembles with no strictly bound nucleus having a positive joint gap, and eliminates `(126, 184)` (`0/84` wins; mean $E_{F,p} = +2.625\ \mathrm{MeV}$, only `1/84` bound with joint gap $>0$).
4. **Ensemble stability across box/mesh tasks:** `(120, 184)` maintains mean $\Delta_{\mathrm{joint}} \in [1.1765, 1.2005]\ \mathrm{MeV}$ across all four $(h, L)$ tasks:
   - `t0 (h=0.12, L=20)`: `1.1846` MeV (13 wins)
   - `t1 (h=0.08, L=20)`: `1.2005` MeV (15 wins)
   - `t2 (h=0.12, L=24)`: `1.1765` MeV (13 wins)
   - `t3 (h=0.08, L=24)`: `1.1807` MeV (11 wins)

### 4.2 Monotonic Cross-Species Gap Dependence

The isospin depth term $\pm 0.63 (N - Z)/(N + Z)$ and the Coulomb potential produce strictly monotonic opposite-sign cross-species trends across the ensemble means:

| Observable | Sequence (all ensemble means, MeV) | Monotonic trend |
|---|---|---|
| $\Delta_n(Z, N=184)$ at $Z = 108, 114, 120, 126$ | `2.2979 → 2.1619 → 1.9742 → 1.7771` | **Strictly decreasing** in $Z$ |
| $\Delta_n(Z, N=172)$ at $Z = 108, 114, 120, 126$ | `0.2123 → 0.2805 → 0.3500 → 0.4237` | **Strictly increasing** in $Z$ |
| $\Delta_p(Z=126, N)$ at $N = 172, 178, 184, 192$ | `0.3203 → 0.2588 → 0.2064 → 0.1500` | **Strictly decreasing** in $N$ |
| $\Delta_p(Z=120, N)$ at $N = 172, 178, 184, 192$ | `1.2517 → 1.2686 → 1.2799 → 1.2824` | **Strictly increasing** in $N$ |

At $N = 184$, moving from $Z = 108$ toward $Z = 126$ monotonically **weakens** the neutron gap by $0.5208\ \mathrm{MeV}$ ($22.7\%$), while at $Z = 126$ adding neutrons from $N = 172$ to $N = 192$ more than halves the proton gap ($0.3203 \to 0.1500\ \mathrm{MeV}$). This provides a transparent independent-particle benchmark for the species interdependence highlighted in `PC-012453` and qualitatively echoes the suppression of doubly-magic indicators discussed in self-consistent studies (Jiang et al. 2026, arXiv:2611.09099), though self-consistent density rearrangement, deformation, and pairing are outside this Woods–Saxon model.

---

## 5. References (Verified)

1. M. Bender, K. Rutz, P.-G. Reinhard, J. A. Maruhn, and W. Greiner, *"Shell structure of superheavy nuclei in self-consistent mean-field models"*, Phys. Rev. C **60**, 034304 (1999), DOI: [10.1103/PhysRevC.60.034304](https://doi.org/10.1103/PhysRevC.60.034304), arXiv:[nucl-th/9906030](https://arxiv.org/abs/nucl-th/9906030).
2. J. Warbinek *et al.*, *"Smooth trends in fermium charge radii and the impact of shell effects"*, Nature **634**, 1075–1079 (2024), DOI: [10.1038/s41586-024-08062-z](https://www.nature.com/articles/s41586-024-08062-z).
3. D. Ackermann, *"Decay spectroscopy of heavy and superheavy nuclei"*, Prog. Part. Nucl. Phys. **147**, 104215 (2026), arXiv:[2501.04053](https://arxiv.org/abs/2501.04053).
4. X. Q. Yang, R. Y. Hu, R. N. Mao, J. Xiang, and Z. P. Li, *"Systematic study of superheavy nuclei within a microscopic collective Hamiltonian: Impact of quantum shape fluctuations"*, arXiv:[2603.10361](https://arxiv.org/abs/2603.10361) (2026).
5. Y.-M. Jiang, X. Lu, T. M. Shneidman, N. V. Antonenko, and S.-G. Zhou, *"Flat 'Island of Stability' of Superheavy Nuclei"*, arXiv:[2611.09099](https://arxiv.org/abs/2611.09099) (2026).
