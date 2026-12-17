# Methods: models, likelihood, statistics, tests and reproduction

**What this document is.** The technical companion to [STUDY.md](STUDY.md): the equations of the models used for the
final results, the likelihood, how limits and intervals are computed and calibrated, how the code was validated, and
the commands that reproduce every number and figure. Longer derivations are in
[../theory/THEORY.md](../theory/THEORY.md); section numbers "THEORY §n" point there. Status: 17 December 2026.

**Contents**

1. [Conventions and units](#1-conventions-and-units)
2. [Data preparation](#2-data-preparation)
3. [Distribution-function models](#3-distribution-function-models)
4. [The Jeans model](#4-the-jeans-model)
5. [The likelihood](#5-the-likelihood)
6. [Physical conditions and the f ≥ 0 check](#6-physical-conditions-and-the-f--0-check)
7. [Parameters and priors](#7-parameters-and-priors)
8. [Limits, intervals and their calibration](#8-limits-intervals-and-their-calibration)
9. [Diagnostics used in the dark-mass questions](#9-diagnostics-used-in-the-dark-mass-questions)
10. [Validation of the code](#10-validation-of-the-code)
11. [Reproducing the results](#11-reproducing-the-results)
12. [Code map](#12-code-map)

---

## 1. Conventions and units

| Quantity | Symbol and unit |
|---|---|
| Projected radius on the sky | R, in arcmin; x = r in arcmin for 3D radii |
| Distance | D in kpc; 1′ = c pc with c = 0.29089 D |
| Proper motion → velocity | v [km/s] = k μ [mas/yr], k = 4.7405 D |
| Masses | in units of the stellar mass M_*: black hole μ, dark component μ_d |
| Velocity dispersions | σ_R, σ_T on the sky (radial, tangential), σ_los along the line of sight; σ_r, σ_θ in 3D |
| Anisotropy | β = 1 − σ_θ²/σ_r²; β > 0 radial, β < 0 tangential |
| Energies in DF models | ε = Φ(r_crit) − E, so bound stars have ε > 0 |

Working in arcmin makes the distance enter only through c and k, so D is fitted without rebuilding the radial grid.

---

## 2. Data preparation

Full detail in [DATA.md](DATA.md).

- **Frame.** Orthographic projection about the cluster centre (held at the catalogue position). Proper motions are
  corrected exactly for perspective using the cluster's full space velocity, then expressed relative to the systemic
  motion and split into radial (μ_R) and tangential (μ_T) components.
- **Gaia.** DR4 `gaia_source`, G < 19, quality and parallax cuts, 2.07′–60′, 39,427 stars. No membership cut: field
  stars are part of the likelihood. Each star carries its 2×2 proper-motion error covariance (scaled per the error
  model fitted in the DF stage) and the field density b_i at its position and proper motion. The survey
  completeness enters through the footprint integral (§5). A circle of 8′ around NGC 6144 is masked.
- **HST.** HACKS proper motions (3,200 stars, F606W < 19, inner ~2.5′; relative proper motions, no perspective term)
  and counts (3,463 stars, F606W 14–19, R < 1.6′). The HST error scale is 1.057 ± 0.058, measured from 460 stars
  present in both catalogues, not from the cluster's dispersion.
- **Line of sight.** 2,981 velocities from a published compilation and Gaia DR4, with a perspective term removed, an
  outlier fraction (0.33%) and a field term.
- **Cache.** `scripts/jeans_prep.py` writes everything the Jeans likelihood needs to
  `data/interim/jeans_<tag>.npz` (18 s), for M4 (`real`) and for every fake cluster.

---

## 3. Distribution-function models

The DF models (`gcdf/`) are used for three things in the final results: the reference density, drawing the fake
clusters, and checking that each Jeans solution has an f ≥ 0.

**Density with unbound stars** (THEORY §20, `gcdf/escapers.py`). An isotropic lowered isothermal model with a smooth
tail of stars above the escape energy (in the spirit of SPES models):

$$ f(\varepsilon) = A\left[e^{\varepsilon}P(g,\varepsilon)\,\theta(\varepsilon) + q\,t(\varepsilon)\right],\quad
t(\varepsilon) = \begin{cases}1+\varepsilon/\eta^2 & \varepsilon>0\\ e^{\varepsilon/\eta^2} & -\varepsilon_{\rm cut}<\varepsilon<0\end{cases} $$

with P the regularised incomplete gamma function. Five parameters (W₀, g, r₀, q, η). Fitted to the HST and Gaia counts
only, it gives M4's reference density ν_ref(r): W₀ = 8.08, g = 1.54, r₀ = 0.99′, projected half-density radius 1.00′,
5.3% unbound.

**Anisotropy at fixed density** (THEORY §17, `gcdf/clcore.py`). Cuddeford–Louis form for the bound stars,

$$ f(\varepsilon, L) = g(\varepsilon)\left[1 + \frac{L^2}{2 r_a^2 (\varepsilon+\varepsilon_{\rm cut})}\right]^{-\alpha}, $$

with g(ε) found by inverting ρ(r) in the full potential (stars, BH and dark components). Energy in the bracket is
counted from the top of the unbound stars, because counting from the escape energy makes the bracket singular there.

**Black hole and cusp** (THEORY §11.3, §23). A point mass in Φ, with the stellar density multiplied by a cusp factor
(the same form as T.53 below), so that the inversion gives f ≥ 0.

**Multimass models** (THEORY §14, `gcdf/multimass.py`). Lowered isothermal components f_j(E/s_j²) with
s_j ∝ m_j^(−δ), δ = ½ (LIMEPY conventions; validated against LIMEPY), iterated until each component holds its target
mass. Mass function from `gcdf/massfunction.py`: broken power-law main sequence below a turn-off of 0.85 M☉, white
dwarfs from an initial–final mass relation, 5% of neutron stars, and a chosen fraction of stellar BHs.

---

## 4. The Jeans model

THEORY §24; code `gcdf/jeans.py`. All radii in arcmin; masses per M_*; the model is dimensionless in G M_*/c until the
data are compared.

**Tracer density** (T.49): the reference density times a smooth correction,

$$ \nu(x) = \nu_{\rm ref}(x)\,\exp\Big(\sum_{k=0}^{7} c_k B_k(\ln x)\Big), $$

with 8 B-spline functions B_k on 0.02′–40′ and a prior c_k ~ N(0, 1). This lets the density move within what the counts
allow; holding it fixed made the BH limit fail its calibration (STUDY §5).

**Anisotropy** (T.50, Baes & van Hese 2007):

$$ \beta(x) = \frac{\beta_0 + \beta_\infty y}{1 + y}, \qquad y = (x/x_a)^n . $$

**Mass** (T.51): mass follows light, plus a point mass and a Plummer sphere,

$$ m(x) = m_*(x) + \mu + \mu_d\,\frac{x^3}{(x^2 + a_d^2)^{3/2}} . $$

**Jeans equation** (T.52), integrated inward from the outer edge:

$$ \nu\sigma_r^2(x) = \frac{G M_*}{c}\int_x^{\rm edge} \frac{F(s)}{F(x)}\,\frac{\nu(s)\,m(s)}{s^2}\,ds, \qquad \ln F = \int \frac{2\beta}{x}\,dx . $$

**Cusp around the BH** (T.53): when μ > 0,

$$ \nu \to \nu\,\big[1 + (x/x_j)^{-2\gamma_c}\big]^{1/2}, \qquad x_j = k\,\mu/s_0, $$

where s_0 is the central σ_r² of the reference model, so x_j = k·GM_•/σ₀² grows smoothly from zero with μ. Inside
x_j the density rises as r^(−γ_c). γ_c ∈ [0.75, 1.75] (the lower bound from f ≥ 0, §6), k ∈ [0.5, 8].

**Projection** (Binney & Mamon 1982). σ_R², σ_T² and σ_los² on a grid of 160 projected radii are fixed matrices (P0, P2)
applied to ν σ_r² and ν σ_r² β on 1200 radii (r = R cosh t, 96 Gauss–Legendre nodes). Building them once per cluster
makes a model cost 0.4 ms.

**Main approximation.** The velocity distributions are taken as Gaussian with these dispersions. The fakes are drawn
from DFs with non-Gaussian velocity distributions, so the calibration measures the cost of this approximation.

---

## 5. The likelihood

Code `gcdf/jeanslike.py`. The data see a model only through four curves on the projected grid,
V = (ln Σ, ln s_R, ln s_T, ln s_los), interpolated linearly in ln R to each star.

- **Gaia** (positions and proper motions): an inhomogeneous Poisson process over the footprint,
  ln L = Σ_i ln(N a_i + n b_i) − N G − n H, where a_i = Σ(R_i) p_cl(u_i | R_i) is the cluster density times the
  probability of the star's proper motion u_i, b_i the field density, G = ∫c(R)Σ dA and H = ∫c dA with c(R) the
  completeness. N and n (cluster and field numbers) are maximised analytically inside (Newton steps).
- **Cluster proper-motion distribution:** a 2D Gaussian with covariance diag(σ_R², σ_T²)/k² plus the star's error
  covariance.
- **HST proper motions and LOS velocities:** per-cell mixtures e p_cl + (1 − e) b of cluster and field, with the
  cluster fraction e of each spatial cell maximised inside and a weak prior logit e ~ N(4, 3²). LOS velocities include
  an outlier term.
- **HST counts:** p(R) ∝ R Σ(R) inside R_HST = 1.6′.
- **Gradient.** dlnL/dV is exact (one pass over the stars, numba kernels); dV/dθ comes from finite differences of the
  Jeans model, which is cheap. The nuisance amounts add no terms at their maximum (envelope theorem). Likelihood 6 ms,
  with gradient 23–26 ms; it agrees with brute-force differences to 10⁻⁵.

---

## 6. Physical conditions and the f ≥ 0 check

A Jeans solution need not come from any distribution function f ≥ 0. Two necessary conditions are imposed as a steep
penalty (10⁴ × excess²):

1. β(r) ≤ γ(r)/2 at 10⁻³–30′, with γ = −d ln ν/d ln r (An & Evans 2006; Ciotti & Morganti 2010).
2. γ ≥ β + ½ wherever the BH holds more mass than the stars inside r (a Kepler potential needs it).

They are not sufficient, so the best models are also checked exactly (`scripts/jeans_df_check.py`). A Cuddeford–Louis
DF is built with the same density, cusp and BH; its (r_a, α) are fitted to the Jeans β inside 12′; then f is
inverted, and min f / max f, the β mismatch and the dispersion-shape mismatch are reported. Beyond ~12′ the DF's
unbound stars are isotropic, so the comparison stops there. The scan that fixed γ_c ≥ 0.75 (μ = 1.25%):

| γ_c | 0.55 | 0.75 | 1.0 | 1.25 | 1.5 | 1.75 |
|---|---|---|---|---|---|---|
| min f / max f | −0.04 to −0.10 | +4 to +6 × 10⁻⁵ | > 0 | > 0 | > 0 | 0 ± 3 × 10⁻⁴ |

---

## 7. Parameters and priors

19 parameters (`PAR` in `scripts/jeans_fit.py`). Flat priors inside the bounds unless stated.

| Parameter | Range | Meaning |
|---|---|---|
| ln M_* | ln 10⁴ – ln 10⁶ M☉ | stellar mass |
| ln D | ln 1 – ln 3 kpc | distance; Gaussian prior 1.85 ± 0.037 kpc |
| β₀, β∞ | −3 to 0.9, −5 to 0.9 | central and outer anisotropy |
| ln x_a, ln n | x_a 0.05–100′, n 0.5–6 | anisotropy radius and sharpness |
| c₀ … c₇ | ±4, prior N(0, 1) | density corrections |
| μ | 0–0.1 | BH mass / M_* |
| μ_d, ln a_d | 0–2; a_d 0.005–300′ | dark Plummer mass / M_* and scale |
| γ_c, ln k | 0.75–1.75; k 0.5–8 | cusp slope and cusp radius scale |

In a BH profile or MCMC the dark component is fixed at zero, and in a dark-mass profile the BH is fixed at zero.

---

## 8. Limits, intervals and their calibration

**Profile likelihood.** At each value of the parameter of interest on a grid (μ: 0–1.5% in steps of 0.25%, then 2,
2.5, 3, 4%; μ_d: 0–1.5 of M_* in 12 steps), every other parameter is maximised by L-BFGS-B with the exact gradient, from several starts (one maximisation
3–4 s, a profile 4–10 min). The one-sided 95% upper limit is where ln L falls 1.353 below its maximum, found by
interpolation.

**MCMC.** emcee affine-invariant ensemble, 48 walkers, 5000 steps, started in a small ball around the profile's best
point, burn-in one third. Flat priors (so an upper limit is not pulled down by a log prior). Every step is saved to
HDF5 and a run resumes from its last step. Convergence: acceptance fraction and integrated autocorrelation times τ
(M4: acceptance 0.19, τ = 230–310 steps; kept chain 11–14 τ).

**Fake clusters.** Drawn by `scripts/fixed_rho_mocks.py` (`Setup.draw`) from a Cuddeford–Louis DF with M4's
counts-only density, M4's anisotropy (r_a = 3 r_h, α = −2), and optionally a BH (with its cusp) and extended dark
components. Each fake uses the real stars' positions, errors, field model and selection. The true HST error scale
scatters by its own uncertainty, while the analysis uses the measured value. Every fake is then analysed exactly like
M4, from `jeans_prep.py` onwards.

| Calibration set | Fakes | Result |
|---|---|---|
| BH limit (truth 0, 0.5, 1%) | 33 | 33/33 limits above truth; biases ≤ 0.1% |
| Remnant cluster, no BH (1.2% at 0.1′ or 0.5′) | 10 | fitted as BH up to 1.5%; extended fit better by 0–3.2 |
| Dark matter at 30′, all stars (truth 0 or 0.3) | 11 + 5 | no false signal (gains ≤ 1.2); truth covered only 3/5 → no outer limit claimed |
| Dark matter inside 15′, cut at 15′ (truth 0 or 0.2 at 10′) | 11 + 5 | 16/16 limits above truth |

**How results are stated** (THEORY §22): limits only with measured coverage; detections as p = (1 + k)/(1 + n) from
refitted fakes; pre-set tests marked as such; Holm correction for several tests; M4 cannot confirm models it suggested.

---

## 9. Diagnostics used in the dark-mass questions

- **Binned dispersions** (`scripts/jeans_outer_diag.py`). In radial bins, maximise Σ_i ln[N Σ(R_i) p_cl(u_i | s_R, s_T)
  + n b_i] over one (s_R, s_T) per bin, with the cluster and field amounts held at the best no-dark-matter fit. Errors
  come from the curvature. Repeated for the stars with errors below and above the median.
- **Radial cut** (`scripts/jeans_cut.py`). Drops Gaia and LOS stars beyond R_cut and ends the footprint integral
  (completeness × area) exactly at R_cut, so the Poisson term stays consistent.
- **Dark mass inside the cut.** Data inside 15′ constrain M_d(<15′) = μ_d · 15³/(15² + a_d²)^(3/2), which is used to
  compare scales.
- **Jacobi radius.** r_J = (G M R²/2V²)^(1/3) for a flat rotation curve, V = 220 km/s, at pericentre
  (0.62 kpc; orbit from Baumgardt's catalogue).
- **Segregation excess** (`scripts/segregation_excess.py`). excess(r) = [M_tot(<r) − M_tot N_tr(<r)/N_tr]/M_tot in
  multimass models, with tracers = main-sequence components of 0.5–0.9 M☉.

---

## 10. Validation of the code

`tests/validate_jeans.py`, 24/24 pass:

| Test | Checks | Accuracy |
|---|---|---|
| J1 | Isotropic Plummer: σ_r² and projected dispersions vs analytic | < 0.08% |
| J2 | Osipkov–Merritt Plummer vs brute-force line-of-sight integration | < 0.17% |
| J3 | M4's DF model with a 1% BH, cusp and two anisotropy zones | σ_r² to 0.1%; projected dispersions to 0.03% |
| J4 | Speed | 0.39 ms per model |
| J5 | Cusp: inner slope = γ_c; continuity at μ → 0; Kepler σ_r² r/GM = 1/(1 + γ_c) | 2 × 10⁻⁴, 1.2 × 10⁻⁵, 6 × 10⁻⁵ |

The DF engine is validated separately against *Stellar Dynamics for Physicists* (§3.2) and LIMEPY
(`tests/validate_*.py`; summary in [../r_updates/UPDATE.md](../r_updates/UPDATE.md), Appendix C).

---

## 11. Reproducing the results

All commands are run from the repository root with `PYTHONPATH=.` and `.venv/Scripts/python -u`. Times are for a
laptop under moderate load.

| Result | Command | Output | Time |
|---|---|---|---|
| Cache M4 / fakes | `scripts/jeans_prep.py real`, `0.01:20003`, `dark:0.012:0.1:20201` | `data/interim/jeans_<tag>.npz` | ~10 s each |
| Tests | `tests/validate_jeans.py` | 24/24 pass | – |
| BH profile of M4 | `scripts/jeans_fit.py profile real --which mu` | `jeans_real_mu.json` | 5–10 min |
| BH calibration (33 fakes) | `bash scripts/jeans_calib.sh 4 mu`, then `scripts/jeans_calib_summary.py` | `jeans_calibration.json`, Figure 5 of STUDY | ~1.5 h |
| MCMC of M4 | `scripts/jeans_fit.py mcmc real --steps 5000` | `jeans_real_mu_mcmc.{json,h5}`, `logs/jeans_mcmc_real_v3.log` | 47 min |
| f ≥ 0 check | `scripts/jeans_df_check.py real` | `jeans_df_check_real.json` | 3 min |
| Dark-mass profiles and remnant fakes | `bash scripts/jeans_queue.sh 2` | `jeans_*_mu_d*.json` | ~2 h |
| Outer-dispersion diagnostic | `scripts/jeans_outer_diag.py` | Figure 7 of STUDY | 3 min |
| 15′ cut and its calibration | `scripts/jeans_cut.py <tag> 15`; `bash scripts/jeans_queue_r15.sh 3` | `jeans_*_r15_mu_d_a10.json` | ~1 h |
| Dark-mass summary | `scripts/jeans_dark_summary.py` | `jeans_dark_tests.json`, Figure 6 of STUDY | seconds |
| Mass segregation | `scripts/segregation_excess.py`; `... 0.1,0.2 6,7`; `... plot` | `segregation_excess.json`, Figure 8 of STUDY | ~1.5 h |

Figures are written to `r_updates/figures/`. Earlier result sets are archived in `data/interim/jeans_v1/` (no cusp)
and `jeans_v2/` (cusp slope down to 0.55).

---

## 12. Code map

| File | Role |
|---|---|
| `gcdf/jeans.py` | Jeans model: grid, projection matrices, density correction, cusp, moments |
| `gcdf/jeanslike.py` | Star-by-star likelihood and its gradient |
| `scripts/jeans_fit.py` | Parameters, priors, conditions, maximisation, profiles, MCMC |
| `scripts/jeans_prep.py` | Per-star arrays for M4 and fakes |
| `scripts/fixed_rho_mocks.py` | Drawing fake clusters from DF models |
| `gcdf/clcore.py`, `gcdf/escapers.py` | DF at fixed density; density with unbound stars |
| `gcdf/multimass.py`, `gcdf/massfunction.py` | Multimass models and mass function |
| `scripts/jeans_df_check.py` | Exact f ≥ 0 check |
| `scripts/jeans_outer_diag.py`, `scripts/jeans_cut.py` | Outer-dispersion diagnostic; radial cut |
| `scripts/jeans_calib_summary.py`, `scripts/jeans_dark_summary.py`, `scripts/segregation_excess.py` | Summaries and figures |
| `tests/validate_jeans.py` | Validation of the Jeans model |
