# Black holes and dark matter in globular clusters with f(E, L) models: progress update

16 December 2026; §8.6 and the summary added 17 December. Test cluster: M4 (NGC 6121). Data: Gaia DR4, HST proper motions, line-of-sight velocities.

**Contents**

1. [Summary](#1-summary)
2. [The questions and the method](#2-the-questions-and-the-method)
3. [Data](#3-data)
4. [What 28 clusters look like before any modelling](#4-what-28-clusters-look-like-before-any-modelling)
5. [Models](#5-models)
6. [Comparing a model with the stars](#6-comparing-a-model-with-the-stars)
7. [Pseudo-data: what a wrong f looks like](#7-pseudo-data-what-a-wrong-f-looks-like)
8. [Results for M4](#8-results-for-m4)
9. [Results I have withdrawn](#9-results-i-have-withdrawn)
10. [Open problems, next steps and questions for you](#10-open-problems-next-steps-and-questions-for-you)
11. [Notes on SDfP §3.2](#11-notes-on-sdfp-32)

Appendices: [A. Derivations](#appendix-a-derivations) · [B. Code](#appendix-b-code) · [C. Tests](#appendix-c-tests) · [D. Files](#appendix-d-files)

---

## 1. Summary

I followed your scheme on M4: take ρ(r) from star counts, hold it fixed, vary the anisotropy with Cuddeford–Louis (CL) models, and only then add a central mass.

| Question | Answer so far | Status |
|---|---|---|
| Which f are acceptable for M4? | Isotropic inside, tangentially biased outside: σ_T/σ_R rises from 1.00 in the core to about 1.14 at 12–20′ (3–4 r_h). Radial bias is strongly disfavoured. | Firm, given the assumptions in §10 |
| Upper limit on a black hole | Jeans models (§8.6): 95% limit 1.63% of M_* (profile), 1.51% (MCMC); M_• = 790 ± 220 M☉, < 1150 M☉. About 1% of extra central mass is preferred, but a remnant cluster fits as well. | **Calibrated**: 33/33 fake clusters have limits above the truth. Models checked for f ≥ 0 |
| Upper limit on dark matter at large r | Dark mass inside 15′ (7.8 pc) < 0.12 M_* ≈ 9 × 10³ M☉ (95%). The apparent halo signal at larger radii comes from tidally heated stars beyond the pericentric Jacobi radius (≈ 22′) (§8.6). | **Calibrated** inside 15′ (16/16 fakes). No limit beyond 15′ without a tidal model |
| Where is the centre? | Held at the catalogue position. | Not yet varied |
| Mass segregation | Ordinary segregation cannot fake the central mass; stellar BHs (1–2% of the mass) give a much more extended excess (§8.6). | Done in equilibrium multimass models; a compact BH subsystem remains possible |

The main lesson is that **the core density matters more than anything else I tried**. My earlier models extrapolated ρ(r) inward from Gaia counts at R > 2′ and made the core too shallow. That alone produced a spurious signal of a central dark mass of about 2%. With HST counts in the core, most of it disappeared (§8.1, §8.3). The remaining error in ρ(r) made the DF limit of §8.4 unreliable.

The Jeans models of §8.6 (added 17 December) let ρ(r) move within the counts. They are fast enough to calibrate every limit on 16–33 fake clusters, and the limits in the table come from them. Two lessons from §8.6:
- **The black-hole limit is calibrated.** It holds in every fake cluster tried.
- **Beyond about 15′ the tide dominates.** M4's tidal heating at pericentre, not dark matter, sets the outer kinematics, so the dark-matter limit can only be stated inside 15′.

---

## 2. The questions and the method

1. How massive a black hole (BH) could be hidden in a given cluster?
2. How much could dark matter contribute to its gravity?

The steps:

1. Fix ρ(r) from star counts. This fixes the gravity of the stars.
2. Vary the anisotropy at that ρ(r).
3. Blur each model with the measurement errors and compare it with the data. Find which f are acceptable and how the others fail.
4. Ask whether every acceptable f without a dark component misses the data in the same way.
5. Add a BH (with a Bahcall–Wolf cusp) or a dark halo. The limit is the largest mass that *any* acceptable f allows.

---

## 3. Data

| Set | Source | M4 stars used | Where |
|---|---|---|---|
| Gaia proper motions and counts | DR4 `gaia_source`, G < 19, quality and parallax cuts | 39,427, field stars included (about 13,000 likely members) | 2.07′–60′ |
| HST proper motions | HACKS catalogue (Libralato et al. 2022), F606W < 19 | 3,200 | inner ~2.5′ |
| HST counts | same catalogue, F606W 14–19 | 3,463 | R < 1.6′ |
| Line-of-sight velocities | Baumgardt's compilation and Gaia DR4 | 2,981 | mostly inside ~15′ |

- Proper motions are corrected for perspective, using the cluster's full space velocity.
- The fits do not use a prior membership cut on Gaia proper motions. Field stars are part of the model, so fast members are not discarded.
- A circle of 8′ around NGC 6144, which lies 57.5′ from M4, is cut out (523 stars).
- Catalogue values for M4: D = 1.85 kpc, projected half-light radius r_h = 4.65′, r_c = 0.84′.

![Proper motions of stars around M4](figures/m4_vector_point.png)

*Figure 1. Purpose: to show that members can be told apart by their motion. Gaia DR4 proper motions relative to M4's mean, in mas/yr (x east, y north; 1 mas/yr = 8.8 km/s at 1.85 kpc). Right: zoom on the cluster. The cluster moves about 19 mas/yr relative to most field stars, so it separates cleanly.*

![Velocity dispersions in M4](figures/m4_dispersions.png)

*Figure 2. Purpose: the binned data that the models must explain. Velocity dispersion against projected radius, along the line of sight (top), radially on the sky (middle) and tangentially on the sky (bottom). Coloured points are my measurements, grey ones are published values; bars are 1σ errors. r_c, r_h and r_t are the catalogue core, half-light and tidal radii. Beyond r_h the tangential dispersion lies above the radial one.*

---

## 4. What 28 clusters look like before any modelling

I first compared 28 clusters using binned kinematics only, to see which features a model must have.

![Anisotropy in 28 clusters](figures/survey_anisotropy.png)

*Figure 3. Purpose: to see which anisotropy is common before choosing models. Ratio of tangential to radial proper-motion dispersion against radius in units of r_h; 1 is isotropic on the sky. Groups: core-collapsed (Harris catalogue flag), concentrated (log r_t/r_c ≥ 1.85) and extended core (the rest). Left: all bins, with 1σ errors. Middle: group means, measured about the mean rotation. Right: rotation included, √(σ_T² + ⟨v_T⟩²)/σ_R, Gaia only. Errors on the means are enlarged where the clusters in a group scatter by more than their errors. Much of the apparent radial bias beyond r_h in the middle panel is rotation.*

- **Centres are isotropic** in every cluster with usable HST data (27 of 28). This is the condition ∂f/∂L → 0 as L → 0 of your (3.47).
- **Rotation must be included.** Several clusters that look radially biased about the mean are isotropic or tangential once ⟨v_T⟩ is included. Mild radial bias (β ≲ 0.2) survives in a few slow rotators, such as NGC 3201 and M13.
- **No central rise in σ** above about 15% is seen at 2–18″. For most clusters that does not reach inside the influence radius of a 0.5% BH, so it is not a strong limit.
- **Anisotropy follows tidal filling.** Among slow rotators, compact clusters tend to be radial and clusters that fill their Roche lobe tangential (Figure 4). I found this in 10 clusters, then tested it on 10 new ones: rank correlation +0.65, p = 0.04.

![Anisotropy against Roche filling](figures/survey_roche_filling.png)

*Figure 4. Purpose: to test whether the tide sets the anisotropy. Mean anisotropy at 1–8 r_h, rotation included, against half-mass radius over Jacobi radius at pericentre. Each point is a cluster; filled symbols are slow rotators, the only ones used in the correlation; bars are 1σ errors. M4 is among the most tidally filling clusters and is tangential without rotating.*

**Rotation (side study, 47 Tuc).** In 47 Tuc the distribution of v_T is skewed, with h₃ ≈ −0.23 relative to the sense of rotation. Adding an odd part κ tanh(L_z/L₀) to f gives only about −0.05. A rotating-frame form in which tightly bound stars rotate faster, f(E − Ω(E)L_z) with Ω ∝ (binding energy)^1.5–2, gives −0.17 to −0.20 with roughly the right rotation curve. No family reproduces everything: the models are still too round. M4 barely rotates (⟨v_T⟩ ≈ 0.2 km/s at 6–12′), so none of this enters the M4 results.

---

## 5. Models

Energies are measured from the critical (tidal) energy: ε = Φ(r_crit) − E, so bound stars have ε > 0.

### 5.1 My first idea, and why it fails

I started from f = L^(−2β(E)) f₁(E), with β(E) → 0 for tightly bound stars. This does not give an isotropic centre. Stars of *every* energy pass through the centre, each contributing ρ ∝ r^(−2β(E)), so any energy with β(E) > 0 forces a cusp (derivation A.2).

![Central cusp of the naive model](figures/naive_betaE_cusp.png)

*Figure 5. Purpose: to show why this form was dropped. Logarithmic density slope of f = L^(−2β(E)) f₁(E) in a Plummer potential of scale b, where β rises from 0 for the most bound stars to β_out for the least bound. A cored model would tend to zero at small r. These curves turn down instead, towards −2β_out, though only logarithmically slowly.*

### 5.2 Families built

Cuddeford–Louis fixes this, because the factor depends on L² divided by an energy-dependent scale and tends to 1 as L → 0. I built and tested:

- King, Wilson and Woolley models (isotropic);
- Michie and Osipkov–Merritt;
- Cuddeford–Louis, also with α depending on energy;
- your circularity form [1 + h(c)] f₁(E), equation (3.67);
- multi-mass versions;
- several rotating versions.

![Model families](figures/model_families.png)

*Figure 6. Purpose: to show which observable separates the families. Seven non-rotating models with W₀ = 7; upper panels are in space (radius r), lower panels in projection (radius R). Most differ little in density but clearly in σ_T/σ_R outside r_h (bottom right), which is what proper motions measure.*

### 5.3 The models used for M4

**Density and gravity.** An isotropic lowered model with a smooth transition to unbound stars, in the spirit of SPES (Claydon et al. 2019):

$$
f(\varepsilon)=A\left[e^{\varepsilon}P(g,\varepsilon)\,\theta(\varepsilon)+q\,t(\varepsilon)\right],\qquad
t(\varepsilon)=\begin{cases}1+\varepsilon/\eta^2 & \varepsilon>0\\ e^{\varepsilon/\eta^2} & -\varepsilon_{\rm cut}<\varepsilon<0\end{cases}
$$

Here P is the regularised incomplete gamma function and ε is in units of σ². The second term describes stars above the escape energy that have not yet left. It depends on E only, so it is a steady state by Jeans' theorem. The approximation is that escaping stars are replaced as fast as they leave. The density has five parameters: W₀, g, r₀, q, η.

**Anisotropy.** At that fixed density, the bound stars follow

$$
f(\varepsilon,L)=g(\varepsilon)\left[1+\frac{L^2}{2r_a^2(\varepsilon+\varepsilon_{\rm cut})}\right]^{-\alpha}
$$

with α > 0 radial and α < 0 tangential. The function g(ε) follows from ρ(r) by inversion in the full potential. I count the energy in the bracket from the top of the unbound stars rather than from the escape energy, because otherwise the bracket is singular at the escape energy (A.4).

**Black hole.** A point mass is added to Φ, with a Bahcall–Wolf cusp ρ ∝ r^(−7/4) joined to the stellar density at r ≈ GM_•/σ². Some cusp is required: with a flat core around a point mass the inversion gives f < 0. I first tried your nesting recipe (§3.1.7). It gives the correct cusp, but a 1% BH lowered the density at 0.9 r_t by 20%, which would mix up the BH with the tidal edge.

![Models with a central black hole](figures/model_black_hole.png)

*Figure 7. Purpose: to show where a BH becomes visible. King models (W₀ = 7) with a central BH of 0.1, 0.3 and 1% of the stellar mass. σ and r₀ are the King velocity scale and core radius. These are self-consistent models, not the fixed-density ones used for M4. Dotted lines mark the radius where the enclosed stellar mass is 2M_•. The projected dispersion (bottom left) rises only well inside it.*

For M4, GM_•/σ² is about 8″ for a 0.5% BH (370 M☉) and 16″ for 1%. Only 37 and 158 of the 3,200 HST proper-motion stars lie inside those radii.

---

## 6. Comparing a model with the stars

**Likelihood, star by star.** For each model I compute the distribution of the velocity components at each projected radius, convolve it with each star's own error ellipse, and add a field-star term. The positions of the Gaia stars enter through a Poisson term that includes the survey's completeness (A.6). The velocity scale and distance are refitted for every model.

**Blurred comparison.** To see *how* a model fails, I draw velocities from it at the position of every real star, with that star's error and the fitted field fraction. I then count stars in cells of radius, speed and direction, and do the same for the data.

**Error scales.** Underestimated HST errors look like a hot core. I therefore fixed the HST error scale from 460 stars measured by both HST and Gaia, not from the cluster's dispersion. The quoted errors need multiplying by 1.057 ± 0.058.

---

## 7. Pseudo-data: what a wrong f looks like

I made a fake M4 from an isotropic King model, with the real stars' positions, errors and field, and fitted it with CL models of the same density. The table gives ln L relative to the truth.

| α | r_a = 1 r_h | r_a = 3 r_h | r_a = 10 r_h |
|---|---|---|---|
| −1 | −208 | −42 | +0.9 |
| −0.5 | −59 | −7.6 | +1.4 |
| −0.25 | −14 | −0.2 | +0.9 |
| +0.25 | −26 | −7.3 | −1.2 |
| +0.5 | −100 | −21 | −2.8 |
| +1 | −382 | −68 | −6.5 |

- Anisotropy that sets in inside about 3 r_h is detectable, unless it is very mild. Beyond about 10 r_h it is nearly invisible.
- Almost all the information comes from Gaia proper motions. Line-of-sight velocities add little.

The same study with a dark Plummer halo of scale 3 r_h:

| Dark mass inside r_t, in units of M_* | 0.09 | 0.26 | 0.86 | 2.6 |
|---|---|---|---|---|
| ln L relative to the truth | −2.7 | −23 | −177 | −818 |

**Caveat:** this used one fake cluster, with the distance and error scales held at their true values and no unbound stars. The real sensitivity will be worse.

---

## 8. Results for M4

### 8.1 The density

![Star counts in M4](figures/m4_density.png)

*Figure 8. Purpose: to show that the old density was wrong in the core. Left: the old and new projected densities. Right: stars counted over stars predicted, with Poisson errors; 1 is agreement. Filled symbols are HST counts, open symbols are Gaia counts with the field included.*

- The old model had a projected half-density radius of 1.97′. The HST counts reject it: χ² = 174 for 7 degrees of freedom.
- The new model is fitted to HST and Gaia counts together. Velocities are used only to weight membership. Its half-density radius is 1.00′, with χ² = 2.4 for 7 (HST) and 8.9 for 14 rings (Gaia).
- Parameters: W₀ = 8.08, g = 1.54, r₀ = 0.99′, r_crit = 30′ (15.7 pc), with 5.3% of the mass in unbound stars. Four starting points agree.

### 8.2 The anisotropy

![Anisotropy of M4](figures/m4_anisotropy.png)

*Figure 9. Purpose: to find which f are acceptable at fixed ρ(r). Left: ln L of CL models relative to the isotropic one; each line is one anisotropy radius, and higher is better. Right: σ_T/σ_R on the sky for three of these models, with binned data and 1σ errors. The models were fitted to individual stars, not to these points.*

- The best model on the grid, r_a = 3 r_h and α = −2, is better than the isotropic one by 63 in ln L. All the radial models are worse.
- r_a and α are not measured separately. Along a ridge from (1 r_h, −0.5) to (5 r_h, −4.6), ln L changes by only about 10, and the predicted σ_T/σ_R at 12–20′ stays between 1.10 and 1.15. The best r_a is at the edge of my grid.
- The predicted σ_T/σ_R for the best grid model is 1.00, 1.03, 1.09 and 1.14 at 0–1′, 2–6′, 6–12′ and 12–20′.

![How wrong models fail](figures/m4_blurred_gaia.png)

*Figure 10. Purpose: to see how a wrong f fails. Each number is (stars observed − stars predicted)/expected noise in one cell, so ±1 is normal scatter. Rows are rings in radius. Columns are six classes of speed on the sky, chosen in each ring to hold equal numbers of stars in the isotropic model. Their limits are 2.8, 4.2, 5.4, 6.8 and 8.7 km/s at 2.1–5.7′; 2.4, 3.6, 4.8, 6.1 and 9.1 km/s at 5.7–11.2′; and 2.5, 4.2, 111, 153 and 178 km/s at 11.2–21′, where only classes 1–3 contain cluster stars. Beyond 21′ even the slowest class reaches 115 km/s, so those rows mostly test the field model. χ² includes a third, intermediate direction that is not shown: 144 cells in 8 rings, so 136 degrees of freedom.*

This answers "what discrepancies arise when f is too wrong". The isotropic model predicts too few stars moving tangentially at 11–21′ and too many moving radially. The radial model makes the same errors, only larger. The tangential model removes them: χ² falls from 218 to 152 for 136 degrees of freedom. I have not yet calibrated whether 152 is acceptable.

**Is it real?**

- It is not rotation: ⟨v_T⟩ is about 0.2 km/s at 6–12′.
- It does not depend on the CL form. A free-form f(E, L), built from 12 × 5 non-negative tiles in energy and circularity, gave 1.06 ± 0.01 at 6–12′ and 1.09 ± 0.01 at 12–20′. None of 25 isotropic fake clusters gave more than 1.02 and 1.03. That test used the old density and needs repeating.
- It survives adding unbound stars and an uneven field.
- The sign agrees with the tidal-filling trend in Figure 4, as expected if the tide removes radial orbits preferentially.

### 8.3 A central black hole

![Black-hole profiles](figures/m4_black_hole.png)

*Figure 11. Purpose: to test whether the BH limit can be trusted. Left: ln L against BH mass for M4, relative to no BH. Right: 95% upper limits found for three fake clusters of known BH mass. A valid limit lies above the diagonal in 95% of cases. Points at the same true mass are offset slightly for clarity.*

| BH mass, % of M_* | 0.25 | 0.5 | 0.75 | 1 | 1.5 |
|---|---|---|---|---|---|
| Old density, isotropic | +9.9 | +17.4 | +23.5 | +27.7 | +28.4 |
| New density, isotropic | +2.5 | +3.3 | +1.5 | −4.4 | −34.0 |
| New density, best anisotropy | +3.7 | +5.7 | +5.7 | +2.0 | −22.2 |

- With the wrong density a BH of 1–1.5% looked strongly preferred. With the density from the counts, the gain drops to about 6.
- **I do not claim a detection.** The star-to-star uncertainty on that gain is 3–5, and extended dark masses of 0.25′ do almost as well.
- The stellar mass in these fits is about 7.5 × 10⁴ M☉, so 0.5% is about 370 M☉.

### 8.4 Does the limit work? Not yet

I made three fake clusters with M4's density, anisotropy, errors and field, with BHs of 0, 0.5% and 1%. I analysed each exactly like M4, including refitting ρ(r). The limit is where ln L has fallen 1.353 below its maximum (one-sided 95%).

| 95% limit, % of M_* | True 0 | True 0.5 | True 1 | M4 |
|---|---|---|---|---|
| ρ(r) fixed at the best fit to the counts | 0.45 | 0.66 | **0.83** | 0.84 |
| same, HST error scale free | 0.44 | 0.67 | **0.84** | 0.85 |
| ρ(r) free within the counts (one step) | 0.45 | 0.72 | **0.88** | 0.91 |
| true ρ(r) used | 0.39 | 0.80 | 1.02 | – |

- For the 1% cluster the limit falls below the true mass. The HST error scale is not the cause; the error in ρ(r) is.
- Letting ρ(r) move helps, but my implementation takes a single step from the best fit to the counts and misses a second good solution near the true density.
- That cluster is also an unlucky draw: its counts alone disfavour the true density at about the 4% level. Three clusters cannot separate bad luck from bias.
- The anisotropy is recovered well in all three: σ_T/σ_R at 12–20′ is 1.135, 1.145 and 1.159, against a true 1.139.

So M4's 0.84–0.91% should not be quoted as a 95% limit.

### 8.5 Unbound stars and mass segregation

These fits came before the density correction, so their numbers will change.

- **Unbound stars.** Adding the tail improved ln L by 81. None of 16 fake clusters without unbound stars gained more than 8. In fake clusters that contain them, leaving them out gives a false tidal edge 2–3 times too far out. This matters for any dark-matter limit, because unbound stars also keep σ high at large r.
- **Mass segregation.** Multi-mass models with s_j ∝ m_j^(−δ) did not beat single-mass models in M4: the best δ = 0.2 model was 9 worse in ln L. This is not evidence that M4 is unsegregated, because the mass function and remnants were assumed, the models were isotropic, and only Gaia counts were used.

### 8.6 Jeans models with calibrated limits (added 17 December)

You suggested Vitral et al. (2022, MNRAS; arXiv:2202.01599). Following it, I moved the mass question to spherical Jeans models fitted star by star. Each model takes 0.4 ms, so a full profile in the BH mass takes 5–10 minutes and a large set of fake clusters is affordable. The DF models remain the check that a Jeans solution has an f ≥ 0. THEORY §24 has the details.

- **Tracer density.** ν(r) is the counts-based density of §8.1, times a smooth correction exp Σ c_k B_k(ln r) with 8 B-spline terms, each with a N(0, 1) prior. So ρ(r) varies within what the counts allow, as §8.4 showed it must.
- **Anisotropy.** β(r) = (β₀ + β∞ y)/(1 + y), with y = (r/r_a)^n (Baes & van Hese 2007).
- **Mass.** Mass follows light, plus a point mass μM_*, plus a dark Plummer sphere μ_d M_* of scale a_d.
- **Cusp.** With a BH, ν carries a stellar cusp of free slope γ_c joined at k·GM_•/σ₀², as you suggested.
- **Data.** The same data as before. Distance D has the catalogue prior; M_* is free.
- **Necessary conditions.** Every model must satisfy β ≤ γ/2 (An & Evans 2006), and γ ≥ β + ½ where the BH dominates.
- **f ≥ 0 check.** I checked the best models with the exact DF (CL anisotropy fitted to the Jeans β). With γ_c = 0.55, which the fit first chose, f < 0. A scan gave f ≥ 0 only for γ_c ≥ 0.75, so that is now the lower bound. The new best models have f ≥ 0. Inside 12′ the DF reproduces the Jeans β to 0.03–0.06 and the shapes of the dispersion profiles to 2–3.5%.

![Calibration of the black-hole limit](figures/jeans_calibration.png)

*Figure 12. Purpose: to show that the BH limit can now be trusted. Left: best fit (circles) and 95% upper limit (triangles) against the true BH mass for 33 fake clusters with M4's density, anisotropy, errors and field. Bars mark the true masses; the dotted line is M4's limit. Right: how much a BH improves ln L, by true mass; the dotted line is M4.*

**Black hole.**

- **Calibration on fake clusters.** Every one of 33 fake clusters (11 each at 0, 0.5 and 1%) has its limit above the true mass. Mean biases are below 0.1%. Fakes without a BH gain 0–1.3 in ln L from one.
- **M4.** Best 1.25% of M_*, 95% limit 1.63%, gain 7.1. Keeping only stars inside 15′ gives the same: 1.25%, 1.61%.
- **MCMC.** With flat priors: μ = 1.03% (+0.28/−0.29), 95% upper limit 1.51%. With M_* = 7.6 × 10⁴ M☉ that is **790 ± 220 M☉, below 1150 M☉ at 95%**, and γ_c = 1.07 (0.83–1.40). The full posterior is in the table below.

| Parameter | Median and 68% interval |
|---|---|
| BH mass μ | 1.03% (0.74–1.31%) of M_*; 95% upper 1.51%; 2.5% quantile 0.40% |
| BH mass | ≈ 790 (570–1000) M☉; 95% upper ≈ 1150 M☉ |
| M_* | 7.6 × 10⁴ M☉ (7.35–7.9 × 10⁴) |
| D | 1.805 kpc (1.78–1.83; prior 1.85 ± 0.037) |
| β₀ (centre) | 0.00 (−0.05 to +0.07) |
| β∞ (outside) | −0.79 (−1.44 to −0.52) |
| anisotropy radius | 17′ (11–42′) |
| cusp slope γ_c | 1.07 (0.83–1.40) |
| cusp radius k, in GM_•/σ₀² | 0.85 (0.59–1.38) |

The run used emcee with 48 walkers and 5000 steps, keeping the last 3333. Acceptance was 0.19 and autocorrelation times 230–310 steps, so the kept chain is 11–14 autocorrelation times: enough for medians and the 95% quantile, while a longer chain would firm up the tails.

The MCMC median lies below the profile's best (1.25%) because the cusp parameters have more room at smaller μ. Before the stellar cusp was added, the MCMC gave 1.26% (+0.34/−0.31) with a 95% limit of 1.82%.

**Black hole or remnants?** The data need about 1% of M_* of extra central mass but cannot say what it is (Figure 13a).

- Fake clusters with no BH, but 1.2% of M_* in a remnant cluster of scale 0.1′ or 0.5′, are fitted as a BH of up to 1.5%.
- An extended dark mass fits those fakes better, but only by 0–3 in ln L.
- M4 prefers 2% of M_* at 0.24′ (0.13 pc) over the BH by 1.3. With one extra parameter, that is no preference.
- Vitral et al. reached the same conclusion for NGC 6397.

![Dark-mass tests](figures/jeans_dark_tests.png)

*Figure 13. Purpose: to show what the data can and cannot say about dark mass. (a) Fake clusters with a remnant cluster and no BH: gain from a BH (x) against the extra gain from an extended mass (y); the star is M4, and the dotted line is where one extra parameter pays for itself. (b) M4: ln L against the dark mass inside 15′, for Plummer scales 10′, 30′ and 100′, with all stars (dashed) and with only stars inside 15′ (solid). (c) Fake clusters cut at 15′: best fit and 95% limit against the true dark mass inside 15′; the dotted line is M4's limit.*

**Dark matter at large radius.**

- **What all the stars seem to show.** With all stars, M4 seems to want a halo of about 80% of M_* at scale 30′ (a gain of 19, almost all from the Gaia proper motions). No fake cluster without dark matter gains more than 1.2. I do not believe it is dark matter.
- **Where it comes from (Figure 14).** Binned Gaia dispersions flatten beyond about 15′, and the no-dark-matter model falls below them at 20–28′.
- **Not the errors.** Stars with errors above and below the median give the same dispersions in every bin.
- **The tide.** M4's pericentre is 0.62 kpc. With a flat rotation curve, its Jacobi radius there is about 12 pc ≈ 22′, against about 100′ at apocentre (Baumgardt's r_t). The stars at 20–40′ are therefore tidally heated or unbound, as in §8.5. A steady spherical model can imitate their larger σ only with extra mass.
- **Test.** Keeping only stars inside 15′ (about 0.7 r_J at pericentre, 2 r_h) removes the signal: the gains drop to 0.5 at a 10′ scale and 2.9 at 30′.
- **Limit.** The data inside 15′ constrain the dark mass inside 15′. Both scales give the same limit: **less than 0.12 M_* (about 9 × 10³ M☉) inside 7.8 pc, at 95%**.
- **Calibration.** 16 fake clusters were cut the same way (11 without dark matter, 5 with 0.12 M_* inside 15′). All 16 limits lie above the truth (Figure 13c).
- **No limit on an outer halo.** A halo mostly outside 15′ cannot be constrained without modelling the tide. Uncut fakes with 30% at 30′ were covered only 3 times in 5.

![Outer dispersions](figures/jeans_outer_dispersion.png)

*Figure 14. Purpose: to locate the apparent dark-matter signal. Gaia proper-motion dispersions, radial (top) and tangential (bottom), against projected radius. Points are fitted in radial bins without a dispersion model: all stars (black), and stars with smaller (blue) and larger (orange) errors. Curves are Jeans fits without dark matter (solid) and with the preferred halo (dashed). Left: M4. Right: a fake cluster without dark matter, for comparison.*

**Mass segregation.** The Jeans fit assumes that mass follows the tracer stars (0.5–0.9 M☉, near the turn-off). In multimass King models (δ = ½, W₀ = 5–8, white dwarfs and 5% of neutron stars retained) I measured how much more mass lies inside r than that assumption gives (Figure 15).

- **No stellar BHs.** There is no excess: at most +0.07% inside 0.05 r_h, and negative further out. The turn-off tracers are more concentrated than the total mass, so ordinary segregation works *against* a false BH.
- **Stellar BHs holding 1–2% of the mass.** The excess is spread over about 0.3 r_h (≈ 2′): +0.2–0.3% inside 0.05 r_h and +0.4–0.6% inside 0.1 r_h. That is far less concentrated than M4's point-like 1.25%.
- **What is not excluded.** A compact dark subsystem of stellar BHs or neutron stars, decoupled from the stars as in N-body models, is not described by these models. It is the extended-mass alternative of Figure 13a, which the data cannot tell from a single BH.

![Mass segregation](figures/segregation_excess.png)

*Figure 15. Purpose: to test whether mass segregation can produce M4's central mass. Mass inside r beyond the mass-follows-light prediction, in % of the total, against r over the 3D half-mass radius (3.95 pc = 7.3′ for M4), for multimass King models with W₀ = 6 (solid) and 7 (dashed). Colours give the mass fraction in stellar BHs. Grey band: M4's central mass from the Jeans fit. Dotted line: the scale of M4's best extended dark mass.*

---

## 9. Results I have withdrawn

You may have heard some of these.

| Earlier result | Why it is withdrawn |
|---|---|
| A central dark mass of about 2% (1,500 M☉) in M4, gain 21 in ln L | Mostly caused by the wrong core density |
| A 95% BH limit of 1.58% | Same cause, although it had passed a test on fake clusters. Those clusters were built with the same wrong density, so they could not reveal it |
| First BH sensitivities from pseudo-data | The cusp was joined much too far out and held several times the BH mass |
| W₀, g, r_t and mass-segregation rankings from the first M4 grids | The counts were integrated to 100′ though the Gaia download stops at 60′. Refitting barely changed the ranking, but those fits also lacked unbound stars |

---

## 10. Open problems, next steps and questions for you

**Assumptions behind every M4 result**

- The cluster is spherical, steady and non-rotating.
- Bright stars trace the mass. Heavy remnants sink to the centre and can imitate a BH.
- The centre is the catalogue position. The HST counts centre about 3″ away, with no error estimate yet, while the influence radius of a 0.5% BH is about 8″.

**Next steps, in order**

*Done 17 December (§8.6):*
- Joint fit of ρ(r), anisotropy, scales, distance and BH, with limits calibrated on 33 fakes.
- An extended dark mass competing with the BH.
- A dark halo, limited to inside 15′.
- The size of the excess central mass that mass segregation can produce.

*Still to do:*
1. Let the centre vary within its uncertainty.
2. Model the tidally heated stars beyond about 15′, for example with the unbound-star DFs of §8.5, so that a halo at larger radii can be tested.
3. Repeat on a second cluster (NGC 6397 would allow a direct comparison with Vitral et al.). The models were developed on M4, so M4 cannot confirm them independently.

**Questions for you**

1. You suggested holding ρ(r) fixed. Are you happy for it to vary within the errors of the counts? The fake clusters suggest this is needed for an honest limit.
2. The BH limit depends on the cusp. Is a Bahcall–Wolf cusp joined at GM_•/σ² the right default, or should its strength be a free parameter?
3. For mass segregation, would you start from LIMEPY-style components, f_j(E/s_j²), or fix each ρ_j(r) and invert for each f_j separately?
4. Is a tangential bias of this size, starting near r_h, plausible from tidal loss of radial orbits alone?

---

## 11. Notes on SDfP §3.2

While testing the code against the book I found three things you may want to check. [check_textbook_equations.py](check_textbook_equations.py) reproduces the first two from scratch and converts our β for the third.

1. **Equation (3.43).** The last coefficient should be 3/2, not 3: f₁ ∝ (−Ẽ)³(5 + 5Ẽ + **(3/2)**Ẽ²)/(1 + Ẽ)⁴. As printed, f gives a density 54% too high at r = 0.1b and 7% too high at r = b. With 3/2 it is exact (A.3).
2. **Equation (3.61b).** The prefactor should be 2^(5/2)π, not 2^(3/2)π. The change of variables from (v_r, v_t) to (H, k) covers v_r > 0 only, so the factor 2 for both signs is missing from (3.57) onwards (A.1). This affects only the normalisation of g.
3. **Figure 3.11, lower panel.** The caption's β is 1 − ⟨v_t²⟩/⟨v_t²/2 + v_r²⟩, which equals β/(2 − β) in terms of the usual β. Our models match the figure with that definition. In the usual definition they reach +0.69 and −0.95 at 10b, closer to the limits β → ±1 from (3.55).

I also could not reproduce one model in Figure 3.10. For ψ(0)/σ² = 7 I find that Michie models stop having an edge below r_a = 4.05b, and LIMEPY gives the same value. The figure shows no edge at r_a = 5b. Could its r_a be in different units?

---

## Appendix A. Derivations

### A.1 Density of a Cuddeford–Louis model, and the factor 2

With v_r = v cos η and v_t = v sin η, d³v = 2πv² sin η dv dη, where η runs from 0 to π and so includes both signs of v_r. At fixed r, v dv = dE and v = √(2(E − Φ)), so for f = g(E)[1 + L²/(2r_a²|E|)]^(−α):

$$
\rho(r)=2\pi\int_\Phi^0 dE\,g(E)\sqrt{2(E-\Phi)}\int_0^{\pi}d\eta\,\sin\eta\,\left[1+\chi\sin^2\eta\right]^{-\alpha},
\qquad \chi=\frac{(E-\Phi)\,r^2}{|E|\,r_a^2}.
$$

The integrand is symmetric about π/2, so

$$
\rho=\int_\Phi^0 dE\,g(E)K(E,\Phi),\qquad K=2^{5/2}\pi\,(E-\Phi)^{1/2}\int_0^{\pi/2}d\eta\,\sin\eta\,(1+\chi\sin^2\eta)^{-\alpha}.
$$

Check: for α = 0 the η integral is 1 and K = 4π√(2(E − Φ)), the standard ergodic result.

### A.2 Why f = L^(−2β(E)) f₁(E) has a cusp

The integrals over η are done at fixed E, so they go through as for constant β:

$$
\rho(r)=2\pi^{3/2}\int_\Phi^0 dE\;r^{-2\beta(E)}\,[2(E-\Phi)]^{1/2-\beta(E)}\,\frac{\Gamma(1-\beta(E))}{\Gamma(3/2-\beta(E))}\,f_1(E).
$$

As r → 0 the largest occupied β(E) wins, so ρ ∝ r^(−2β_max) up to logarithms, however small β is for the most bound stars. Since σ_t²/σ_r² = 2(1 − β(E)) for each energy, β(r) is the average of β(E) weighted by each energy's contribution to ρσ_r². The model therefore behaves as intended away from the centre and fails only there.

### A.3 Equation (3.43)

For β = −½, f = L f₁(E) and ∫₀^π sin²η dη = π/2, so ρ = 2π²r ∫_Φ^0 (E − Φ) f₁ dE. Differentiating twice with respect to Φ:

$$
f_1(E)=\frac{1}{2\pi^2}\frac{d^2}{d\Phi^2}\left(\frac{\rho}{r}\right)\bigg|_{\Phi=E}.
$$

For the Hernquist sphere with G = M = b = 1 and ψ = −Φ = 1/(1 + r), ρ/r = ψ⁵/[2π(1 − ψ)²]. Then

$$
\frac{d^2}{d\psi^2}\frac{\psi^5}{(1-\psi)^2}=\frac{\psi^3\,(20-20\psi+6\psi^2)}{(1-\psi)^4}
\quad\Rightarrow\quad
f_1=\frac{\psi^3\left(5-5\psi+\tfrac32\psi^2\right)}{\pi^3(1-\psi)^4}.
$$

### A.4 Cuddeford–Louis anisotropy when some stars are unbound

With the energy counted from the escape energy, the bracket is 1 + L²/(2r_a²ε). For ordinary truncated models this is harmless because g(ε) → 0 as ε → 0. With unbound stars present, the density of stars at ε = 0 is not zero, and for α < 0 the factor diverges as ε^(−|α|). Using ε + ε_cut keeps it finite for every star with ε > 0. The result is still a function of E and L only, so it is still a steady state. It is still isotropic at small L.

For the bound stars I then solve, at fixed target density ρ_b(r),

$$
\rho_b(\psi)=4\pi\int_0^{\psi}d\varepsilon\;g(\varepsilon)\sqrt{2(\psi-\varepsilon)}\int_0^{\pi/2}d\eta\,\sin\eta\left[1+\frac{(\psi-\varepsilon)\,r^2\sin^2\eta}{r_a^2(\varepsilon+\varepsilon_{\rm cut})}\right]^{-\alpha},
$$

where ψ(r) = Φ(r_crit) − Φ(r) includes the BH. The unbound stars stay isotropic.

**Solving it.** The marching scheme (3.62) was unstable for me when β ≤ 0 at the centre, because the kernel vanishes at ε = ψ and the diagonal elements are O(δH^(3/2)). Instead I write g = f_Edd × s, where f_Edd is the isotropic Eddington solution for the same density and s is a sum of linear hat functions. I solve for s by least squares on relative residuals. For an isotropic model s = 1 exactly, so the unknowns are well scaled.

### A.5 Black-hole cusp

In ψ = GM_•/r, an isotropic f ∝ ε^p gives

$$
\rho\propto\int_0^\psi \varepsilon^p\sqrt{\psi-\varepsilon}\,d\varepsilon\propto r^{-(3/2+p)},\qquad
\langle v^2\rangle=2\psi\,\frac{B(\tfrac52,p+1)}{B(\tfrac32,p+1)}=\frac{3\psi}{p+5/2}.
$$

For p = ¼: ρ ∝ r^(−7/4) and ⟨v²⟩ = (12/11) GM_•/r ≈ 1.09 GM_•/r, in agreement with your (8.38). The cusp is attached to the fixed density by

$$
\rho(r)=\rho_*(r)\left[1+\left(\frac{r}{r_{\rm join}}\right)^{-7/2}\right]^{1/2},\qquad r_{\rm join}=\frac{GM_\bullet}{\sigma_0^2},
$$

which tends to ρ_* (r/r_join)^(−7/4) inside and to ρ_* outside. Any remaining negative f is set to a small positive value. The model returns smoothly to the one without a BH as M_• → 0. An earlier version did not, and that had made ln L jagged in M_•.

### A.6 Likelihood

For a star at projected radius R_i with velocity u_i and error covariance C_i, the cluster term is

$$
p_{\rm cl}(u_i|R_i)=\int P(v|R_i)\,N(u_i-v;\,s^2C_i)\,d^2v,
$$

where P is f integrated along the line of sight, at fixed sky velocity, and normalised, and s is the error scale. For the Gaia stars, positions are included as a Poisson process:

$$
\ln\mathcal L=\sum_i\ln\left[N\hat\Sigma(R_i)\,p_{\rm cl}(u_i|R_i)+n\,h(x_i)\,p_{\rm f}(u_i)\right]-N\int\hat\Sigma\,c\,dA-n\int h\,c\,dA .
$$

- N and n are the numbers of cluster and field stars, both maximised exactly.
- c(R) is the fraction of stars that survive the quality cuts.
- h(x) is the uneven field density, measured from stars moving too fast to be members (> 3 mas/yr from M4).
- For HST and line-of-sight stars, where selection is irregular, only p(u | R) is used, with a free cluster fraction in each radial cell.

When ρ(r) is allowed to vary, the HST count term Σ ln[Σ̂(R_i)/∫Σ̂ dA] is added. Gaia positions are already in the likelihood, so nothing is counted twice.

### A.7 Limit on a mass that cannot be negative

For one parameter M_• ≥ 0 and a good normal approximation, the one-sided 95% limit is 1.645σ above the best value. This is where ln L has dropped by 1.645²/2 = 1.353. The formula ignores boundary effects and any nuisance parameter held fixed, which is why I test it on fake clusters.

---

## Appendix B. Code

Short excerpts, lightly reformatted. The package is `gcdf/` in the repository.

**Kernel of the integral equation** (`gcdf/inversion.py`), the discrete form of A.1:

```python
def kernel(E, r, phi_r, h, neta=48):
    """K(E, r) for arrays E (energies > phi_r) at a single radius r."""
    E = np.atleast_1d(E)
    eta, deta = eta_rule(6, 7)                       # quadrature nodes on 0..pi/2
    v = np.sqrt(np.maximum(2 * (E - phi_r), 0.0))
    L = r * v[:, None] * np.sin(eta)[None, :]
    hv = h(np.broadcast_to(E[:, None], L.shape), L)  # any anisotropy factor h(E, L)
    return 4 * np.pi * v * np.sum(hv * np.sin(eta)[None, :] * deta[None, :], axis=1)
```

**Bound and unbound stars** (`gcdf/escapers.py`), the model of §5.3:

```python
def lowered(eps, g):                                 # bound stars: e^eps P(g, eps), zero for eps <= 0
    e = np.maximum(eps, 0.0)
    return np.exp(e) * gammainc(g, e)                # g = 1 King, g = 2 Wilson

def tail(eps, eta, E_cut):                           # stars near and above escape, cut at eps = -E_cut
    i = 1.0 / eta**2
    return np.where(eps > 0, 1 + eps * i, np.exp(np.minimum(eps, 0) * i)) * (eps > -E_cut)
```

**Cuddeford–Louis at fixed density** (`gcdf/clcore.py`):

```python
rho = lambda r: np.maximum(target(np.minimum(r, base.rc * (1 - 1e-9))), 1e-300)   # density to keep
g = volterra(rho, m.pot, h_cuddeford_louis(ra, alpha, E_max=m.E_cut), E_max=0.0,  # m.pot includes the BH
             N=N, f_ref=fe, end_frac=min(1e-6, 1e-5 * m.psi0 / emax))             # fe: isotropic Eddington f
```

**Reading a limit from a profile** (the rule of A.7; the project code also interpolates linearly between masses):

```python
def upper_limit(mass, lnL, drop=1.353):
    mass, lnL = np.array(mass), np.array(lnL)
    i = lnL.argmax()                                 # best mass
    target = lnL[i] - drop                           # 1.353 = 1.645^2 / 2, one-sided 95%
    for a in range(i, len(mass) - 1):
        if lnL[a + 1] < target:
            t = (lnL[a] - target) / (lnL[a] - lnL[a + 1])
            return mass[a] + t * (mass[a + 1] - mass[a])
    return np.inf                                    # grid too short

upper_limit([0, .25, .5, .75, 1, 1.25, 1.5], [0, 3.7, 5.7, 5.7, 2.0, -7.1, -22.2])   # M4: 0.84
```

**Running the main steps** (from the repository root):

```
PYTHONPATH=. python scripts/fixed_rho.py density                              # rho(r) from counts
PYTHONPATH=. python scripts/fixed_rho.py few                                  # blurred comparison
PYTHONPATH=. python scripts/fixed_rho_mocks.py real                           # M4: anisotropy and BH profile
PYTHONPATH=. python scripts/fixed_rho_mocks.py check --bh 0.01 --seed 20003   # one fake cluster
PYTHONPATH=. python scripts/fixed_rho_joint.py                                # rho(r) free within the counts
PYTHONPATH=.:scripts python scripts/binney_update_figures.py                  # Figures 8-11
```

---

## Appendix C. Tests

### C.1 Code validation

I reran all six suites for this update: **260 of 260 checks pass**. Full output is in [test_results/](test_results/).

| Suite | Checks | What it covers | Typical agreement |
|---|---|---|---|
| [validate_binney](test_results/validate_binney.txt) | 22 | Hernquist and Plummer DFs, Eddington and CL inversion, Figures 3.7 and 3.11 | density from analytic f to 10⁻¹¹; CL inversion to better than 1% |
| [validate_families](test_results/validate_families.txt) | 93 | King, Michie, Osipkov–Merritt, CL, circularity, rotation, BH cusp | Michie r_t against LIMEPY to 10⁻⁵; Jeans equation to ~3 × 10⁻⁴ (median) |
| [validate_mode1](test_results/validate_mode1.txt) | 53 | Fixed-density models with CL, BH and dark matter | ρ to 0.3%; cusp slope 7/4; ⟨v²⟩r/GM_• = 1.091 |
| [validate_multimass](test_results/validate_multimass.txt) | 19 | Multi-mass models against LIMEPY | ≤ 1% in density, 0.2% in ⟨v²⟩ |
| [validate_observe](test_results/validate_observe.txt) | 20 | Projection and rotation against Monte Carlo | σ to ~1% |
| [validate_fastlike](test_results/validate_fastlike.txt) | 53 | Fast likelihood against a slow reference | ln L to 10⁻⁹ |

The suites do not cover the newest code directly: the CL models with unbound stars, and the joint fit. I checked those by comparing finer grids, different starting points and slower versions of the same steps.

### C.2 Textbook equations

Output of `check_textbook_equations.py`, as ratios of recovered to true Hernquist density:

```
1. density from f = L f1(E) divided by the Hernquist density
   r =  0.1 b:  3 E^2 (as printed) 1.537046    (3/2) E^2 1.000000
   r =  1.0 b:  3 E^2 (as printed) 1.065970    (3/2) E^2 1.000000
   r = 10.0 b:  3 E^2 (as printed) 1.001297    (3/2) E^2 1.000000
2. density from the ergodic DF, alpha = 0, divided by the Hernquist density
   every radius:  2^(3/2) pi (as printed) 0.500000    2^(5/2) pi 1.000000
3. Figure 3.11 at r = 10 b
   alpha = +1: beta = +0.694, beta/(2 - beta) = +0.531, read off the figure +0.53
   alpha = -1: beta = -0.948, beta/(2 - beta) = -0.322, read off the figure -0.32
```

### C.3 Tests of the analysis on fake clusters

| Test | Result | Passed? |
|---|---|---|
| Free-form f(E, L): finds anisotropy only when it is there (15 clusters) | σ_T/σ_R recovered to about 0.01 | yes |
| Unbound stars: not invented, and found when present | at most 8 in ln L when absent; 38–81 when present | yes |
| BH limit, density fixed at the counts fit (3 clusters) | below the truth in the 1% cluster | **no** |
| BH limit, density free within the counts, one step (3 clusters) | below the truth in the 1% cluster | **no** |

The first two tests used the old density.

---

## Appendix D. Files

| File | Content |
|---|---|
| [figures/](figures/) | All figures in this document |
| [test_results/](test_results/) | Validation output, M4 fits and fake-cluster logs |
| [check_textbook_equations.py](check_textbook_equations.py) | Stand-alone check for §11 (numpy and scipy only) |

The Jeans work of §8.6 is in the repository as:
- `gcdf/jeans.py` (model), `gcdf/jeanslike.py` (likelihood), `scripts/jeans_fit.py` (profiles and MCMC) and `tests/validate_jeans.py` (24 tests against Plummer, Osipkov–Merritt and the DF models);
- `scripts/jeans_df_check.py` (the f ≥ 0 check), `scripts/jeans_outer_diag.py` (Figure 14), `scripts/jeans_cut.py` (the 15′ cut) and `scripts/segregation_excess.py` (Figure 15);
- `scripts/jeans_calib_summary.py` and `scripts/jeans_dark_summary.py` (Figures 12 and 13).

In the repository, `theory/THEORY.md` has the full theory notes, `PLAN.md` the dated log including failed attempts, and `docs/` the data and survey reports.
