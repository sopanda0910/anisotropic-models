# How much dark mass can M4 hide? A study of black holes, dark matter and anisotropy with Gaia DR4

**What this document is.** The whole study in one place, written to be read from start to finish: the questions, the
data, the models, how the approach changed and why, every result with its calibration, what was withdrawn, and what
is still open. The equations, the likelihood, the tests and the commands that reproduce each number are in the
companion document, [METHODS.md](METHODS.md). Status: 17 December 2026. Test cluster: M4 (NGC 6121).

**Contents**

1. [Summary of results](#1-summary-of-results)
2. [The questions](#2-the-questions)
3. [The cluster and the data](#3-the-cluster-and-the-data)
4. [Before modelling: what 28 clusters show](#4-before-modelling-what-28-clusters-show)
5. [How the approach developed](#5-how-the-approach-developed)
6. [The density and the anisotropy of M4](#6-the-density-and-the-anisotropy-of-m4)
7. [A central black hole](#7-a-central-black-hole)
8. [Black hole or a cluster of dark remnants?](#8-black-hole-or-a-cluster-of-dark-remnants)
9. [Dark matter at large radius](#9-dark-matter-at-large-radius)
10. [Mass segregation](#10-mass-segregation)
11. [How the results are stated, and what they assume](#11-how-the-results-are-stated-and-what-they-assume)
12. [Results withdrawn along the way](#12-results-withdrawn-along-the-way)
13. [Open questions and next steps](#13-open-questions-and-next-steps)
14. [Where everything is](#14-where-everything-is)

---

## 1. Summary of results

| Question | Result for M4 | How far to trust it |
|---|---|---|
| Is there a central black hole (BH)? | About 1% of the stellar mass in extra central mass is preferred (Δln L = 7.1 over none). MCMC: μ = 1.03% (+0.28/−0.29) of M_* ≈ 790 ± 220 M☉. | The 95% limit is calibrated (33 of 33 fake clusters). Whether the extra mass is one BH or a compact cluster of remnants cannot be decided (§8). |
| Upper limit on a BH | **1.51% of M_* ≈ 1150 M☉ (MCMC), 1.63% (profile likelihood), at 95%** | Calibrated; every model at the limit has a distribution function f ≥ 0. |
| Upper limit on dark matter | **Dark mass inside 15′ (7.8 pc, ~2 half-mass radii) < 0.12 M_* ≈ 9 × 10³ M☉, at 95%** | Calibrated inside 15′ (16 of 16 fake clusters). No limit further out (§9). |
| Apparent dark halo at large radius | With all stars, M4 seems to want ~80% of M_* at a 30′ scale. | **Not dark matter**: stars beyond M4's Jacobi radius at pericentre (~22′) are tidally heated (§9). |
| Can mass segregation imitate the BH? | Ordinary segregation works against it; stellar BHs holding 1–2% of the mass give an excess ~10 times too extended. | Equilibrium multimass models only; a compact, decoupled BH subsystem is not excluded (§10). |
| Velocity anisotropy | Isotropic in the core, tangentially biased outside: σ_T/σ_R ≈ 1.14 at 12–20′; Jeans β∞ = −0.79 (+0.27/−0.65). Radial bias strongly disfavoured. | Found with every model family tried; the sign matches the tidal-filling trend in 28 clusters. |

The main lessons, in order of importance:

1. **The core density decides the BH question.** Early models extrapolated the density inward from Gaia counts and
   made the core too shallow; that alone produced a spurious "2% central dark mass" with Δln L = 21 (§12).
2. **A limit is only as good as its calibration.** A method that looked fine on three fake clusters failed on a
   fourth (§5). Every limit quoted above has been tested on 16–33 fake clusters analysed exactly like M4.
3. **Beyond ~15′ the Galactic tide, not dark matter, sets M4's kinematics.** A steady spherical model can only
   imitate tidally heated stars by adding mass.

---

## 2. The questions

The brief from the project's advisor (8 December 2026; full text in [BRIEF.md](BRIEF.md)):

1. What is the upper limit on a black hole that could be concealed in a particular globular cluster?
2. What is the upper limit on the contribution of dark matter to its gravity?

The BH shows up at the centre, dark matter mostly at large radius, so the two questions are nearly independent. The
suggested route: hold the density ρ(r) fixed from star counts; vary the anisotropy with Cuddeford–Louis models; use
the likelihood of Gaia's positions, proper motions and line-of-sight velocities; test everything on pseudo-data;
find which f are acceptable and how wrong ones fail; then ask how much BH or dark matter can be added before the
data object. A BH must sit in a Bahcall–Wolf cusp, and "where is the centre really?" may matter.

A follow-up request from the advisor came on 12 December, passed on by a collaborator working on NGC 3201: find *classes* of acceptable models with
confidence intervals, and take **mass segregation** into account.

**Why the two questions are hard.** Mass and anisotropy trade off: a central rise in velocity dispersion can come
from extra mass or from radial orbits, and an outer one from a halo or from tangential orbits. Proper motions help,
because they measure two velocity components on the sky (radial σ_R and tangential σ_T) and so constrain the
anisotropy directly. The limit on a dark component is the largest mass allowed by *any* acceptable anisotropy.

---

## 3. The cluster and the data

**M4 (NGC 6121)** is the nearest globular cluster: 1.85 kpc (catalogue; our fits give 1.805 ± 0.012 kpc), stellar mass
≈ 7.6 × 10⁴ M☉ in our fits, projected half-light radius 4.65′, core radius 0.84′, 3D half-mass radius 3.95 pc = 7.3′.
At this distance 1′ = 0.54 pc and 1 mas/yr = 8.8 km/s. Its orbit is eccentric: pericentre 0.62 kpc, apocentre
6.5 kpc from the Galactic centre, so the tide squeezes it hard once per orbit. It barely rotates (⟨v_T⟩ ≈ 0.2 km/s).

| Data set | Source | Stars used | Where |
|---|---|---|---|
| Gaia proper motions and positions | DR4 `gaia_source`, G < 19, quality and parallax cuts | 39,427 including field stars (≈ 13,000 likely members) | 2.07′–60′ |
| HST proper motions | HACKS catalogue (Libralato et al. 2022), F606W < 19 | 3,200 | inner ~2.5′ |
| HST star counts | same catalogue, F606W 14–19 | 3,463 | R < 1.6′ |
| Line-of-sight (LOS) velocities | Baumgardt's compilation and Gaia DR4 | 2,981 | mostly inside 15′ |

What these are: a **proper motion** is a star's angular motion across the sky (mas/yr), which times the distance gives
the two sky components of its velocity; a **line-of-sight velocity** is the third component, from Doppler shifts.
The data preparation ([DATA.md](DATA.md)) puts everything in a cluster-centred frame, corrects proper motions exactly for
perspective (important for a nearby, fast cluster: ~0.15 mas/yr at 30′), and keeps field stars in the sample, where
the likelihood models them, rather than cutting on membership. A circle of 8′ around the background cluster NGC 6144,
57.5′ from M4, is masked. HST errors are scaled by 1.057 ± 0.058, measured from 460 stars in both catalogues.

![Binned velocity dispersions of M4](../r_updates/figures/m4_dispersions.png)

*Figure 1. Purpose: the kinematics the models must explain. Velocity dispersion against projected radius along the line
of sight (top), radially on the sky (middle) and tangentially on the sky (bottom); coloured points are our measurements,
grey ones published values, bars 1σ. Beyond the half-light radius the tangential dispersion exceeds the radial one.*

---

## 4. Before modelling: what 28 clusters show

To decide which features a model needs, 28 clusters were first compared using binned kinematics only
([SURVEY.md](SURVEY.md), [GAIA_QUALITATIVE.md](GAIA_QUALITATIVE.md), [POPULATION.md](POPULATION.md)):

- **Centres are isotropic** in every cluster with usable HST data (27 of 28).
- **Rotation must be modelled.** Several clusters look radially biased about the mean motion but are isotropic or
  tangential once rotation is included.
- **Anisotropy follows tidal filling.** Among slow rotators, compact clusters lean radial and clusters that fill
  their Roche lobe lean tangential (found in 10 clusters, confirmed on 10 new ones: rank correlation +0.65, p = 0.04).
  M4 is among the most tidally filling clusters, and it is tangential without rotating.

![Anisotropy against tidal filling](../r_updates/figures/survey_roche_filling.png)

*Figure 2. Purpose: does the tide set the anisotropy? Mean anisotropy at 1–8 r_h (rotation included) against half-mass
radius over Jacobi radius at pericentre; each point is a cluster, filled symbols are the slow rotators used in the
correlation; bars are 1σ.*

---

## 5. How the approach developed

The study went through three stages. Each one was abandoned for a concrete reason, and the reasons are part of the
result.

**Stage 1: self-consistent distribution-function (DF) models (4–15 December).** A library of f(E, L) families was
built and validated against *Stellar Dynamics for Physicists* and LIMEPY: King, Wilson, Woolley, Michie, Osipkov–Merritt, Cuddeford–Louis
(CL), the book's circularity form, multi-mass and rotating versions. The first idea, f = L^(−2β(E)) f₁(E), was dropped
because it always forces a central density cusp (stars of every energy pass through the centre). M4 was then fitted
star by star with families of growing freedom: King grids, multi-mass grids, CL anisotropy, a free-form f made of
non-negative tiles in energy and circularity, a tail of unbound stars (which improved ln L by 81), an uneven field,
and a central dark mass of free size. These fits found a strong central-mass signal (Δln L = 21) that passed several
pre-set tests on fake clusters, but it later turned out to come mostly from a wrong core density (§12).

**Stage 2: density fixed from the counts, as in the brief (16 December).** Fitting the counts alone, with HST counts in
the core, gave a much steeper core (half-density radius 1.00′ instead of 1.97′). At that density, with the anisotropy
varied, most of the central-mass signal disappeared (§6, §7). But a calibration test on three fake clusters failed: for
a cluster with a true 1% BH, the "95% limit" came out at 0.83%. The cause was the error in ρ(r) itself: holding the
density fixed at the best fit to the counts ignores its uncertainty, and the joint fit that let it move took only a
single step and missed the true solution. Fixing this inside the DF framework would have cost hours per profile.

**Stage 3: fast Jeans models, calibrated on many fake clusters (17 December).** Following Vitral et al. (2022, MNRAS;
arXiv:2202.01599), the mass question moved to the spherical Jeans equation. One model takes 0.4 ms, a likelihood
evaluation with its exact gradient 25 ms, and a full profile in BH mass 5–10 minutes, so every limit can be calibrated
on dozens of fake clusters. The density varies within what the counts allow (8 smooth correction terms with priors),
and the anisotropy, distance, mass, BH, cusp and dark halo are all fitted together. The DF models were kept for what
the Jeans equation cannot do: checking that a distribution function f ≥ 0 exists for each Jeans solution, and
generating the fake clusters (which are drawn from DFs, so the Jeans approximation is tested on every fake).

---

## 6. The density and the anisotropy of M4

**Density.** The HST counts reject the old core: the old density (projected half-density radius 1.97′) gives χ² = 174
for 7 rings; the density fitted to HST and Gaia counts together (half-density radius 1.00′; W₀ = 8.08, g = 1.54,
5.3% of the stars unbound) gives χ² = 2.4 (HST, 7 rings) and 8.9 (Gaia, 14 rings).

![Star counts in M4](../r_updates/figures/m4_density.png)

*Figure 3. Purpose: the old core was wrong. Left: old and new projected densities. Right: counted over predicted stars,
with Poisson errors (1 is agreement); filled symbols HST, open symbols Gaia with the field included.*

**Anisotropy.** At fixed density, the best CL model (r_a = 3 r_h, α = −2) beats the isotropic one by 63 in ln L, and
every radial model is worse. r_a and α trade off along a ridge, but the predicted σ_T/σ_R is robust: 1.00, 1.03, 1.09
and 1.14 at 0–1′, 2–6′, 6–12′ and 12–20′. The Jeans fits agree: β₀ = 0.00 ± 0.06 at the centre, β∞ = −0.79
(+0.27/−0.65) outside, with the transition near 17′ (11–42′). The tangential bias is not rotation, survives a
free-form f, unbound stars and an uneven field, and its sign matches the tidal-filling trend of §4.

![Anisotropy of M4](../r_updates/figures/m4_anisotropy.png)

*Figure 4. Purpose: which f are acceptable at fixed density. Left: ln L of CL models relative to isotropic (each line one
anisotropy radius; higher is better). Right: σ_T/σ_R on the sky for three models with binned data (1σ bars).*

How a wrong f fails (the brief's "what discrepancies arise when f is too wrong"): blurring each model's predictions
with the real errors and counting stars in cells of radius, speed and direction, the isotropic model predicts too few
tangentially moving stars at 11–21′ and too many radial ones; the radial model makes the same errors, larger; the
tangential model removes them (χ² 218 → 152 for 136 cells).

---

## 7. A central black hole

**Model.** A point mass μ M_* at the centre, surrounded by a stellar cusp ν ∝ r^(−γ_c) joined to the core at
k·GM_•/σ₀² (THEORY §24.1). The slope γ_c is free: the classical Bahcall–Wolf value is 7/4, but the data may prefer
less. Two physical conditions are imposed on every model: β ≤ γ/2 (a necessary condition for f ≥ 0; An & Evans 2006),
and γ ≥ β + ½ where the BH dominates the mass. These are necessary but not sufficient, so the best models were also
checked with an exact DF: with γ_c = 0.55, which the fit first chose, f < 0; a scan showed f ≥ 0 only for γ_c ≥ 0.75,
which is now the lower bound. The final best models have f ≥ 0, and the exact DF reproduces the Jeans β inside 12′ to
0.03–0.06 and the dispersion profiles' shapes to 2–3.5%.

**Calibration first.** 33 fake clusters were drawn from DF models with M4's density, anisotropy, errors, field and
selection, with true BHs of 0, 0.5 and 1% of M_* (11 each), and analysed exactly like M4:

| True BH | Fakes | Limit above truth | Mean (best − truth) | Mean 95% limit | Median Δln L(best − none) |
|---|---|---|---|---|---|
| 0 | 11 | 11 | +0.09% | 0.43% | 0.0 |
| 0.5% | 11 | 11 | +0.09% | 1.06% | 4.1 |
| 1% | 11 | 11 | −0.02% | 1.52% | 18.1 |

All 33 limits lie above the truth (a valid 95% limit should fail about once in 20; 33 of 33 means it is valid here and
somewhat conservative). Fakes without a BH gain at most 1.3 in ln L from one.

![Calibration of the black-hole limit](../r_updates/figures/jeans_calibration.png)

*Figure 5. Purpose: can the BH limit be trusted? Left: best fit (circles) and 95% limit (triangles) against the true BH
mass for 33 fake clusters (bars mark the truth; dotted line M4's limit). Right: how much a BH improves ln L, by true
mass; the dotted line is M4.*

**M4, profile likelihood** (maximise over all other parameters at each BH mass): best 1.25% of M_*, 95% upper limit
1.63%, Δln L = 7.1 over no BH. M4's gain lies between the fakes with 0.5% and 1%. Keeping only stars inside 15′ gives
the same (1.25%, 1.61%), so the outer stars of §9 do not affect it.

**M4, MCMC** (posterior with flat priors on every parameter; emcee, 48 walkers, 5000 steps, burn-in 1667):

| Parameter | Median and 68% interval |
|---|---|
| BH mass μ | **1.03% (0.74–1.31%) of M_*; 95% upper 1.51%; 2.5% quantile 0.40%** |
| BH mass in M☉ | **≈ 790 (570–1000) M☉; 95% upper ≈ 1150 M☉** |
| Stellar mass M_* | 7.6 × 10⁴ M☉ (7.35–7.9 × 10⁴) |
| Distance D | 1.805 kpc (1.78–1.83; prior 1.85 ± 0.037) |
| Central anisotropy β₀ | 0.00 (−0.05 to +0.07): isotropic |
| Outer anisotropy β∞ | −0.79 (−1.44 to −0.52): tangential |
| Anisotropy radius x_a | 17′ (11–42′) |
| Cusp slope γ_c | 1.07 (0.83–1.40): weaker than Bahcall–Wolf's 1.75 |
| Cusp scale k | 0.85 (0.59–1.38), in units of GM_•/σ₀² |

How the two agree: the MCMC median (1.03%) is below the profile's best (1.25%) because at smaller μ the cusp
parameters have more room, which adds posterior volume; the two limits (1.51% and 1.63%) differ by less than their
uncertainty. The chain is adequate but not long: acceptance 0.19, autocorrelation times 230–310 steps, so the kept
3333 steps are 11–14 autocorrelation times (≈ 500–700 independent samples). That is enough for medians and the 95%
quantile; a chain 3–4 times longer would firm up the tails. The first MCMC, run before the stellar cusp was added,
gave 1.26% (+0.34/−0.31) and a limit of 1.82%; the physical cusp (f ≥ 0) lowered and tightened the result.

**Reading it.** At 95% the data exclude both no extra central mass (the 2.5% quantile is 0.40%) and more than ~1150 M☉.
The BH's sphere of influence, GM_•/σ² ≈ 16″ for 1%, holds only ~160 of the 3,200 HST stars, which is why the cusp and
the core density matter so much.

---

## 8. Black hole or a cluster of dark remnants?

Old clusters keep part of their white dwarfs, neutron stars and stellar-mass BHs, which sink to the centre. A compact
group of such remnants acts on the stars much like one BH. To see whether the data can tell them apart, 10 fake
clusters were made with **no BH** but 1.2% of M_* in an extended dark component (Plummer scale 0.1′ or 0.5′), and each
was fitted both as a BH and as an extended mass of free size:

- Fitted as a BH, the compact (0.1′) remnant clusters give "BHs" of 0.75–1.5%, with gains of 1–10 in ln L.
- The extended fit is better by only 0–3.2 in ln L.
- M4: an extended mass of 2% of M_* with scale 0.24′ (0.13 pc) beats the BH by 1.3. With one extra parameter
  (the scale) that is no preference (the Akaike criterion needs more than 1).

So the data detect about 1% of M_* in extra central mass, but cannot say whether it is one intermediate-mass BH or a
compact cluster of remnants. Vitral et al. reached the same conclusion for NGC 6397.

![Dark-mass tests](../r_updates/figures/jeans_dark_tests.png)

*Figure 6. Purpose: what the data can and cannot say about dark mass. (a) Fake clusters with remnants and no BH: gain
from a BH (x) against the extra gain from an extended mass (y); the star is M4, the dotted line where one extra parameter
pays for itself. (b) M4: ln L against the dark mass inside 15′ for Plummer scales 10′, 30′ and 100′, with all stars
(dashed) and only stars inside 15′ (solid). (c) Fake clusters cut at 15′: best fit and 95% limit against the true
dark mass inside 15′; dotted line M4's limit.*

---

## 9. Dark matter at large radius

**The apparent signal.** Adding a dark Plummer sphere with the BH set to zero, M4 seems to want a lot of it: about 80%
of M_* at a 30′ scale (Δln L = 18.9), 20% at 10′ (5.7), and ever more at 100′. No fake cluster without dark matter
gained more than 1.2. Almost all of the gain comes from the Gaia proper motions.

**Why it is not dark matter.**

1. *Where.* Dispersions fitted in radial bins, without any model for the dispersion profile, decline smoothly and
   flatten beyond ~15′; the no-dark-matter fit falls below them at 20–28′ (Figure 7). In a fake cluster the bins
   follow the model everywhere.
2. *Not the errors.* Stars with errors below and above the median give the same dispersions in every bin; errors that
   were too small would inflate the outer, small dispersions most.
3. *The tide.* For M4's pericentre (0.62 kpc) and a flat rotation curve of 220 km/s, the Jacobi radius
   r_J = (GMR²/2V²)^(1/3) is about 12 pc ≈ 22′ (at apocentre ~55 pc ≈ 100′, matching Baumgardt's tidal radius of 54 pc).
   The stars at 20–40′ are outside the pericentric Jacobi radius: tidally heated, potential escapers or already
   unbound. Such stars keep the velocity dispersion high at large radius (Küpper et al. 2010; Claydon et al. 2017).
   A steady, spherical Jeans model has no tide, so it can only reproduce them with extra mass. The same effect is
   why adding unbound stars to the DF models improved ln L by 81.
4. *The test.* Keeping only stars inside 15′ (about 0.7 r_J at pericentre, 2 half-light radii) removes the signal:
   Δln L = 0.5 at a 10′ scale and 2.9 at 30′. The BH result is unchanged.

![Outer dispersions](../r_updates/figures/jeans_outer_dispersion.png)

*Figure 7. Purpose: to locate the apparent dark-matter signal. Gaia proper-motion dispersions, radial (top) and
tangential (bottom), against projected radius. Points: fitted in radial bins without a dispersion model, for all stars
(black) and for stars with smaller (blue) and larger (orange) errors. Curves: Jeans fits without dark matter (solid)
and with the preferred halo (dashed). Left M4; right a fake cluster without dark matter.*

**The limit.** Data inside 15′ measure the dark mass *inside 15′*, M_d(<15′), whatever its scale; for the 10′ and
30′ scales this gives the same 95% limit, 0.12 and 0.13 M_*. Calibration: 16 fake clusters cut at 15′, 11 without dark
matter (limits 0.07–0.31 in μ_d, gains 0–2.0) and 5 with 20% of M_* at 10′ (0.12 M_* inside 15′; best fits 0.2–0.3):
all 16 limits lie above the truth. M4 behaves like the fakes without dark matter.

> **Dark mass inside 15′ (7.8 pc) < 0.12 M_* ≈ 9 × 10³ M☉ at 95%.**

**What is not claimed.** A halo with most of its mass beyond 15′ is not limited: there the tidally heated stars and
the outer anisotropy β∞ both mimic it, and even on fake clusters without a tide (30% at a 30′ scale, all stars) the
limit fell below the truth in 2 of 5. A limit there needs a model of the tidally heated stars.

---

## 10. Mass segregation

The Jeans fit assumes that mass follows the tracer stars, which are main-sequence stars near the turn-off
(0.5–0.9 M☉). In a mass-segregated cluster the heaviest objects sink and the lightest move out. Whatever mass sits at
the centre beyond the mass-follows-light assumption is what the fitted "BH" could absorb. Multimass King models
(LIMEPY conventions, δ = ½, with white dwarfs, 5% of neutron stars retained, and a variable fraction of stellar BHs)
give that excess directly (THEORY §24.3):

| Stellar BHs (of the mass) | W₀ | Excess central mass at 0.05 r_h | 0.1 r_h | 0.2 r_h |
|---|---|---|---|---|
| none | 5–8 | −0.17 to +0.07% | −0.25 to −0.96% | −1.4 to −2.9% |
| 0.1% | 5–8 | +0.02 to +0.05% | −0.1 to −0.3% | −1.1 to −1.7% |
| 1% | 6, 7 | +0.22% | +0.41% | +0.65% |
| 2% | 6, 7 | +0.32% | +0.62% | +1.10% |

(r_h = 3D half-mass radius = 7.3′ for M4.)

- **Ordinary segregation cannot fake the signal.** The turn-off tracers are among the heaviest luminous stars, more
  concentrated than the total mass, so mass-follows-light puts slightly *too much* mass at the centre.
- **Stellar BHs in equilibrium do not either.** With 1–2% of the mass in stellar BHs, the excess is spread over
  ~0.3 r_h ≈ 2′ and reaches only 0.2–0.3% inside 0.05 r_h (0.37′). M4's signal is point-like (or 0.24′ ≈ 0.03 r_h).
- **Not excluded:** a compact subsystem of BHs or neutron stars decoupled from the stars, as happens in N-body models
  after the Spitzer instability. Multimass King models do not describe it. It is the "remnant cluster" of §8, which
  the data cannot tell from one BH.

![Mass segregation](../r_updates/figures/segregation_excess.png)

*Figure 8. Purpose: can mass segregation produce M4's central mass? Mass inside r beyond the mass-follows-light
prediction, in % of the total, against r over the 3D half-mass radius, for multimass King models with W₀ = 6 (solid)
and 7 (dashed); colours give the mass fraction in stellar BHs. Grey band: M4's central mass; dotted line: the scale of
M4's best extended dark mass.*

---

## 11. How the results are stated, and what they assume

**Rules adopted on 14 December** (THEORY §22), applied to everything above:

- A 95% limit is where ln L falls 1.353 below its maximum (one-sided), and it is quoted only with its **measured
  coverage** on fake clusters drawn from DF models and analysed exactly like M4.
- A detection is a p-value from refitted fake clusters, p = (1 + k)/(1 + n), never a Gaussian σ read off ln L.
- Tests are fixed before running where possible, and the text says when they were not. M4 suggested these models, so
  M4 alone cannot confirm them; a second cluster is needed (§13).

**Assumptions behind every number:**

| Assumption | Effect, and what was checked |
|---|---|
| Spherical, steady, non-rotating cluster | M4 barely rotates (0.2 km/s). Beyond ~15′ the cluster is not steady (§9), so the outer stars are excluded from the dark-matter limit. |
| Gaussian velocity distributions in the Jeans fit | The fakes are drawn from DFs, whose velocity distributions are not Gaussian, so the calibration includes this error. |
| Mass follows the tracer stars | Tested with multimass models (§10). |
| Centre at the catalogue position | Not yet varied. The HST counts' centroid lies ~3″ away, while the influence radius of a 1% BH is ~16″. |
| HST error scale 1.057 ± 0.058 (from 460 stars in both catalogues) | Errors that rise towards the crowded centre can fake a small central mass (tested in the DF stage: up to Δln L ≈ 14 for strongly rising errors). |
| Distance prior 1.85 ± 0.037 kpc | Fitted 1.805 ± 0.012 kpc, 1.2σ below the prior. |

---

## 12. Results withdrawn along the way

Some of these were shared before they were withdrawn.

| Earlier result | Why it was withdrawn |
|---|---|
| A central dark mass of ~2% (1500 M☉) in M4, Δln L = 21, p < 1/41 against fake clusters | Mostly the wrong core density (§6). The fakes were built with the same wrong density, so they could not reveal it. |
| A 95% BH limit of 1.58% | Same cause. |
| A 95% BH limit of 0.84–0.91% at fixed density | Failed its calibration: 0.83% for a fake cluster with a true 1% BH (§5). |
| First Jeans BH results: limit 1.70%, MCMC 1.26% (limit 1.82%); then 1.64% with a free cusp | The first had no stellar cusp around the BH; the cusp the second chose (slope 0.55) has f < 0. Replaced by 1.63% and 1.03% (§7). |
| "M4 prefers a dark halo" (Δln L = 19) | Tidally heated outer stars (§9). |
| Early BH sensitivities from pseudo-data | The cusp was joined much too far out and held several times the BH mass. |
| Rankings of W₀, g and r_t from the first M4 grids | A star-count area error; refitting barely changed the ranking. |

---

## 13. Open questions and next steps

1. **Vary the centre** within its uncertainty. It matters at the 16″ scale of the BH's influence.
2. **Model the tidally heated stars** beyond ~15′ (for example with the unbound-star DFs, or in the frame co-rotating
   with the orbit, THEORY §16), so that a halo at large radius can be tested.
3. **A second cluster.** M4 shaped the models, so it cannot confirm them independently. NGC 6397 would allow a direct
   comparison with Vitral et al.
4. **A longer MCMC** (15–20 k steps) for the tails, and a joint run with both the BH and an extended dark mass free.
5. **A remnant subsystem out of equilibrium** (N-body-like), to see how compact a BH subsystem must be to imitate M4's
   signal and whether that is plausible for a tidally stripped cluster like M4.
6. **Questions for the advisor:** is a free cusp slope (best 1.07, bounded below by f ≥ 0) acceptable in place of a
   fixed Bahcall–Wolf 7/4? Is a tangential bias of this size, starting near r_h, plausible from tidal loss of radial
   orbits alone?

---

## 14. Where everything is

| Document | Content |
|---|---|
| [METHODS.md](METHODS.md) | Equations, likelihood, statistics, tests, and the commands that reproduce every number and figure here |
| [BRIEF.md](BRIEF.md) | The advisor's brief and follow-up request, word for word |
| [DATA.md](DATA.md) | Data sources, cuts, frames, perspective correction, membership |
| [SURVEY.md](SURVEY.md), [GAIA_QUALITATIVE.md](GAIA_QUALITATIVE.md), [POPULATION.md](POPULATION.md) | The 28-cluster survey before modelling |
| [../theory/THEORY.md](../theory/THEORY.md) | Full derivations (§24 is the Jeans model, §24.1–24.3 the results of §7–10 here) |
| [../PLAN.md](../PLAN.md) | Dated log of every run, including failed attempts and pre-set criteria |
| [../r_updates/UPDATE.md](../r_updates/UPDATE.md) | The progress update for the advisor |
