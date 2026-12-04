# GAIA_QUALITATIVE: what else the Gaia DR4 star-level data say

**Purpose.** [SURVEY.md](SURVEY.md) compared the clusters using a few binned numbers per
radius: the proper-motion (PM) dispersions σ_R (radial, on the sky) and σ_T (tangential), the
mean rotation ⟨v_T⟩ and the line-of-sight (LOS) dispersion. Models tuned only to those
numbers could be over-fitted to a small part of the information. This document looks at
the *individual-star* Gaia data for things those summaries do not capture:

1. the **shape** of the velocity distribution (is it flat-topped, Gaussian, or peaked with long
   wings?);
2. **high-velocity stars** close to or above the escape speed;
3. whether stars of **different mass** move differently (inside Gaia alone);
4. **non-spherical / non-equilibrium** structure (tilted velocity ellipsoids, expansion,
   position-angle dependence, alignment with the Galactic centre and the orbit);
5. the **outskirts** near and beyond the tidal radius;
6. anything else (here: the blue vs red half of the red-giant branch).

**No model was fitted.** The model curves are fixed reference models from `gcdf`, used only
for their qualitative shapes.

Everything is reproducible:

```
PYTHONPATH=. .venv/Scripts/python scripts/gaia_qualitative.py models   # reference-model shapes
PYTHONPATH=. .venv/Scripts/python scripts/gaia_qualitative.py run      # all 15 clusters (slow; can be split)
PYTHONPATH=. .venv/Scripts/python scripts/gaia_qualitative.py figs     # figures + summary table
```

Outputs are in `figures/gaia_qual/`. Per cluster there are `<NGC>_{shape,tail,mass,pa,density,pops}.csv`
and `<NGC>_result.json`. The model shapes are in `model_ref.csv`, the one-row-per-cluster
summary is in `summary_table.csv` / `summary.json`, and the outskirts counts are in
`outskirts_excess.csv`.

---

## 1. Data and the two biggest pitfalls

The input is the processed Gaia DR4 table of each cluster (`data/interim/<NGC>_gaia.csv.gz`;
frames, cuts and membership in [DATA.md](DATA.md) §2–4). We use stars that pass all quality
cuts (`pass_kin`, G < 19), outside the Gaia crowding limit R_gaia,min (SURVEY §1). PMs are
perspective-corrected, relative to the cluster's mean motion, and split into a radial (v_R)
and a tangential (v_T) component on the sky.

**Pitfall 1: membership.** The catalogue's membership probability `p_mem` came from a model
in which the cluster's PM distribution is a Gaussian. A star in a genuinely non-Gaussian wing
is then more likely to be called "field", which would bias exactly the statistics studied
here. **We therefore do not use `p_mem`.** In each radial ring we take *all* quality stars
within a PM window (|μ| < ~6–7 σ) and fit

  (fraction η) × cluster distribution + (1 − η) × field distribution.

The field distribution has the shape of the existing field model (the Gaia field-star
mixture, convolved with each star's errors), but is **renormalised inside the window**. Its
amount is therefore set locally by the stars in the window itself: the field is nearly flat
across the small window, so it is pinned by the stars in the window's outer parts (a
"sideband"). The cluster distribution is flexible (see below), so wing stars stay in the
cluster if that fits better.

*How much it matters.* We compare with the "naive" method (p_mem > 0.5 stars only, no field
term). The two agree within ≈ 0.01–0.02 in kurtosis in most rings. Differences of 0.05–0.15,
in both directions, appear in the outermost, field-dominated ring of 47 Tuc, NGC 6752, M4 and
M22, and in the inner ring of the bulge-field clusters M12 and M10. For example, M4 at
3.9 r_h gives κ_R −0.29 (robust) against −0.15 (naive). So the membership bias is small where
the data are rich and matters only where the field dominates. The robust numbers are quoted
throughout.

**Pitfall 2: measurement errors.** Every star has its own error ellipse. All statistics are
error-*deconvolved*: each star's likelihood includes its own errors. Errors larger than
0.7 σ (or 0.03 mas/yr, whichever is larger) are excluded from the shape and tail analyses.
This is a cut on errors, not on velocities, so it does not bias the shape. Gaia errors may be
underestimated by up to ~1.3× in crowded areas (DATA.md §8), so **every analysis was repeated
with all errors inflated by 1.3**. Where a conclusion changes under this test, it is flagged.

**Other systematics to keep in mind.**
* Gaia is blind in the cores (R < R_gaia,min = 0.2–2.6 r_h; SURVEY §1).
* Distant clusters have few members: M15, M30, NGC 288 and NGC 362 have one or two usable rings
  only.
* Field contamination is worst towards the bulge (M22, M4, M10, M12, M55) and behind 47 Tuc
  and NGC 362 (the SMC; its PM is far outside the window).
* Spatially correlated Gaia systematics (~0.01–0.02 mas/yr) were not modelled.

Symbols: r_h = projected half-light radius; r_t = Baumgardt's tidal (Jacobi) radius.
"Robust" means a ≥ 4σ result that survives the error-inflation and naive-membership tests,
or a pattern seen in several clusters. "Marginal" means 2–4σ or seen in one cluster only.
"Systematic?" means plausibly an artefact.

---

## 2. Velocity-distribution shape (kurtosis)

### What was measured

The **excess kurtosis** κ describes the shape of the distribution at fixed width. κ = 0 is a
Gaussian. κ < 0 is *flat-topped* with short tails, as when there is a hard upper speed limit.
κ > 0 is *peaked* with long tails, as when the distribution is a mixture of a cold and a hot
group.

* **Main estimator: a generalized Gaussian**, exp(−|v/a|^β), fitted per component inside the
  mixture above and convolved numerically with each star's errors. Its κ follows from β alone.
  It is always a valid (positive) distribution. On simulated data with Gaia-like errors it
  recovered the input κ for κ from −0.7 to +0.8 (`fit_gg`).
* **Cross-check 1:** error-corrected moments, m₄ − 6m₂⟨e²⟩ − 3⟨e⁴⟩, with bootstrap errors. They
  agree with the main estimator within errors in almost every ring.
* **Cross-check 2:** a Gram–Charlier (h₃, h₄) fit, used here only for the skewness h₃. Its κ is
  biased high in magnitude for flat-topped shapes (on simulated data: −1.0 against a true −0.7),
  so its κ values are not quoted.
* σ and ⟨v_T⟩ change across a ring. Mixing hotter and colder stars would fake κ > 0, so each
  star's PM is first rescaled to the ring's median radius, using a smooth σ(R) and ⟨v_T⟩(R) fit
  to the existing binned profiles.

**Reference models** (`model_ref.csv`) were sampled with `gcdf.sample` (400k stars each),
projected, and measured with the same estimator. κ at R ≈ 1 / 2 / 4 R_h:

| model | κ(v_R) | κ(v_T) | σ_T/σ_R at 2–4 R_h |
|---|---|---|---|
| isotropic King W0 = 7 (W0 = 5, 9 similar) | −0.33 / −0.40 / −0.49 | −0.28 / −0.39 / −0.44 | 1.00 |
| Wilson-like (g = 2), W0 = 7 | −0.29 / −0.34 / −0.34 | −0.29 / −0.34 / −0.37 | 1.00 |
| Michie, r_a = 8 r₀ (mild radial) | −0.22 / −0.36 / −0.35 | −0.15 / −0.19 / −0.09 | 0.91–0.82 |
| Michie, r_a = 5 r₀ (strong radial, untruncated) | −0.15 / −0.19 / −0.21 | +0.02 / +0.29 / +0.47 | 0.69–0.56 |
| Cuddeford–Louis tangential (α = −0.5) | −0.43 / −0.54 / −0.54 | −0.49 / −0.76 / −0.85 | 1.13–1.18 |
| rotating King W0 = 7, rotation axis along the line of sight | −0.29 / −0.42 / −0.45 | +0.24 / +0.45 / +0.49 (about the mean) | 0.75–0.71 (about the mean) |

How to read the table:
* *Every lowered-isothermal model is flat-topped* (κ ≈ −0.3 to −0.5 beyond r_h), because the
  energy truncation removes the fast stars.
* *Radial anisotropy* raises κ(v_T) relative to κ(v_R). *Tangential* anisotropy lowers it.
* *Rotation*, with σ_T measured about the mean, makes v_T peaked (κ_T > 0). This happens
  because stars at different depths along the line of sight carry different rotation.

So κ_T − κ_R is a **second, independent anisotropy/rotation diagnostic** that does not use the
σ_T/σ_R ratio.

### Results (`shape_kurtosis.png`, `shape_kurtosis_all.png`, `summary_table.csv`)

κ is averaged over the rings at R < 3 r_h ("in") and 3 r_h – 0.6 r_t ("out"). ±1σ statistical.

| cluster | R/r_h covered | κ(v_R) in / out | κ(v_T) in / out | κ_T − κ_R (in / out) | h₃(v_T)·sign⟨v_T⟩ in / out | read |
|---|---|---|---|---|---|---|
| 47 Tuc | 1.8–8 | −0.32±0.03 / −0.38±0.03 | **+0.15±0.04 / +0.11±0.04** | +0.47 / +0.49 | **−0.21 / −0.24** (±0.01) | rotation signature |
| ω Cen | 1.7–5.7 | −0.44±0.02 / −0.43±0.03 | **+0.15±0.04 / −0.20±0.04** | +0.59 / +0.23 | **−0.13 / −0.17** | rotation inside, flat-topped v_T outside (tangential) |
| M22 | 1.3–5.6 | −0.35±0.04 / −0.48±0.07 | −0.11±0.05 / +0.10±0.11 | +0.23 / +0.58 | −0.09 / −0.14 | rotation |
| M5 | 2.0–5.5 | −0.26±0.12 / −0.36±0.09 | +0.04±0.15 / +0.14±0.13 | +0.30 / +0.50 | −0.09 / −0.17 | rotation (noisy) |
| NGC 6752 | 1.2–6.8 | −0.32±0.05 / −0.41±0.06 | −0.27±0.05 / −0.13±0.07 | +0.05 / **+0.28±0.09** | −0.03 / −0.04 | mild radial outside |
| NGC 3201 | 0.6–5.2 | −0.20±0.06 / −0.61±0.10 | −0.07±0.07 / +0.06±0.17 | +0.13 / **+0.67±0.20** | −0.06 / −0.08 | radial outside |
| NGC 6397 | 0.7–6.3 | −0.33±0.04 / −0.33±0.07 | −0.27±0.04 / −0.35±0.06 | +0.05 / −0.02 | +0.01 / +0.02 | isotropic King-like |
| M4 | 0.4–3.9 | −0.42±0.03 / −0.29±0.11 | **−0.50±0.03 / −0.46±0.08** | −0.08 / −0.16 | −0.04 / −0.01 | flat-topped v_T: tangential |
| M55 | 0.8–2.8 | −0.29±0.06 / – | −0.28±0.06 / – | +0.01 / – | −0.04 | King-like |
| M12 | 1.3–2.9 | −0.25±0.10 / – | −0.35±0.08 / – | −0.10 / – | −0.02 | King-like |
| M10 | 1.5–3.2 | −0.45±0.10 / −0.47±0.12 | −0.09±0.13 / −0.40±0.12 | +0.35 / +0.07 | −0.07 | noisy |
| NGC 362, M15, M30, NGC 288 | 1 ring each | −0.39±0.14, −0.21±0.17, +0.43±0.39, +0.15±0.30 | −0.44, +0.16, +0.08, +0.10 | – | – | too few stars |

The error-inflation test (×1.3) changes κ by ≤ 0.05 in the rich clusters and by ≤ 0.15 in the
noisy ones. The bright-star-only (G < 18) values agree within errors.

**Findings**

1. **The radial velocities are flat-topped everywhere, the same way an isotropic King model is
   (robust, all 11 measurable clusters).** κ(v_R) goes from ≈ −0.2 near r_h to −0.35…−0.5 at
   3–6 r_h. This is the reference King/Wilson curve within ≈ 0.1. No cluster shows peaked
   (κ > 0) radial velocities inside 0.3 r_t. The energy cut-off of a lowered-isothermal DF
   therefore describes the high-velocity end of the distribution well. Neither an untruncated
   (isothermal / long-tailed) DF nor a population of unbound "extra-tidal" stars is needed
   inside ~0.3 r_t. Exceptions:
   - NGC 3201 near r_h (κ_R ≈ 0.0 ± 0.1, 2σ above King; marginal).
   - **NGC 6752's outermost ring** (6.8 r_h ≈ 0.3 r_t): κ_R = −0.03 ± 0.15 and κ_T = +0.06 ± 0.16,
     where King predicts −0.4. This is marginal and in one cluster only, but it is what
     potential escapers would do (§3). The naive-membership method gives −0.12.
2. **The κ_T − κ_R diagnostic confirms the SURVEY anisotropy results independently (robust
   as a pattern).**
   - Strong rotators (47 Tuc, ω Cen, M22, M5) have κ_T − κ_R ≈ +0.25 to +0.6. This matches the
     rotating reference model, because the rotation mixes different mean speeds along the
     line of sight.
   - The two slow rotators with radial anisotropy in SURVEY, NGC 3201 and NGC 6752, have
     κ_T − κ_R > 0 **outside 3 r_h** (+0.67 ± 0.20, +0.28 ± 0.09). This is the Michie-like
     direction and the same radii where σ_T/σ_R < 1.
   - M4, the clearest non-rotating tangential case in SURVEY (σ_T/σ_R = 1.05–1.10), has the
     **most flat-topped v_T of the sample** (κ_T = −0.50 ± 0.03, below King's −0.35 at the same
     radii). That is the tangential (Cuddeford–Louis α < 0) direction.
   - **ω Cen beyond 3 r_h** (where SURVEY finds t = 1.085, tangential) switches from κ_T = +0.15
     to −0.20, below κ_R ≈ −0.4 + rotation. This is also a tangential sign.

   Because κ is insensitive to a constant mis-scaling of σ, this argues that the M4 and ω Cen
   tangential signals are dynamical rather than a σ systematic. (Spatially correlated PM
   systematics could still broaden v_T slightly, but they would make it *less* flat-topped,
   not more.)
3. **A strong radial Michie model is excluded everywhere.** A Michie model with r_a ≈ r_h
   (β ≈ 0.4–0.6 at 2–4 r_h) predicts κ_T ≈ +0.3…+0.5 together with κ_R ≈ −0.2. No
   non-rotating cluster shows this. A mild Michie (r_a ≈ 8 r₀) is allowed for NGC 3201 and
   NGC 6752 only.
4. **The rotation is skewed (robust in 47 Tuc and ω Cen; seen in all 4 strong rotators).** The
   v_T distribution has a long tail towards slow / counter-rotating motion:
   - h₃ = −0.21 ± 0.01 (47 Tuc), −0.13 to −0.17 (ω Cen), −0.09 to −0.17 (M5, M22), with the
     sign relative to the rotation.
   - The null test is v_R's h₃, which should be 0 by symmetry. Averaged per cluster it is
     |h₃| ≤ 0.02 except in the outer rings of NGC 3201 (+0.08 ± 0.025) and M5 (+0.05 ± 0.02).
     A few single rings reach 3–4σ (M22 at 1.6 r_h: +0.11 ± 0.03; M4 at 1.3 r_h:
     +0.09 ± 0.03). So skewness systematics of up to ~0.05–0.1 per ring exist. The rotation
     skewness in 47 Tuc and ω Cen is much larger than this and has a fixed sign in every ring.
   - The rotating reference model (tanh(L_z/L₀) odd part, seen face-on, the most favourable
     case) gives only h₃ ≈ −0.02 to −0.06.

   So the observed rotation is carried by a **sub-population of stars that rotate fast**, on top
   of a hotter, less-rotating majority. A gentle tanh weighting of all orbits does not do this.
   This is new information that the binned ⟨v_T⟩ and σ_T cannot give: the same ⟨v_T⟩ can come
   from many shapes of the odd part of the DF.

---

## 3. High-velocity stars and escapers (`tail_escapers.png`, `<NGC>_tail.csv`)

### Method

For each star we compute a **lower bound** on its energy per unit mass:
E_min = ½ v_PM² + Φ(R) ≤ E. Two facts make it a lower bound: the true 3D speed is at least the
PM speed, and the true 3D radius r ≥ R, so Φ(r) ≥ Φ(R).
* Φ is a Plummer potential with Baumgardt's mass and half-mass radius. Its central escape
  speed is within ~20% of Baumgardt's v_esc.
* v_PM is taken about the local rotation.
* The **critical (Jacobi) energy** is E_J = −1.5 GM/r_t. Stars with E > E_J inside r_t are
  *potential escapers*: energetically able to leave, but still inside the cluster.
* E_min > 0 means unbound even without the Galactic tide.

We count stars in these energy windows and subtract the expected field stars (from a PM
sideband, scaled with the field model). We compare with what a **Gaussian with the same
deconvolved σ** would put there. That expectation includes each star's errors, with errors
×1 and ×1.3.

### Results

* The escape speed is only **2.5–3.9 σ** at all radii probed (`v_esc,J/σ`, left panel). It falls
  to ≈ 2–2.7 σ at 0.3–0.4 r_t. A Gaussian would therefore put a few % of its stars above
  escape in the outer rings.
* **Fewer fast stars are observed than a Gaussian predicts, in every cluster (robust).** Summed
  over the rings inside 0.6 r_t, field-subtracted counts above E_J compared with the Gaussian
  expectation:

  | cluster | 47 Tuc | NGC 6752 | M4 | NGC 6397 | ω Cen | M22 | M5 | NGC 3201 | M55 | M12 | M10 | NGC 362 | M15 | M30 |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
  | observed | 193 | 66 | 42 | 224 | 25 | 27 | 62 | 149 | 129 | 30 | 35 | 26 | 10 | 4 |
  | Gaussian | 503 | 277 | 406 | 815 | 208 | 341 | 83 | 299 | 206 | 81 | 109 | 69 | 61 | 25 |

  The ratio is 0.1–0.75 (median ≈ 0.3) and is even lower with errors ×1.3. This is the same
  truncation seen in the kurtosis.
* **But potential escapers exist and become numerous in the outskirts (robust as a trend;
  numbers depend on M, r_t and the potential).** In the outermost ring inside 0.6 r_t
  (R ≈ 0.3–0.4 r_t), the field-subtracted fraction of members above the critical energy is:
  - 1.7% in 47 Tuc and M4;
  - 2.8% in NGC 6752;
  - 3.5% in M10;
  - **5.5% in M55, 7.6% in NGC 6397, 7.8% in M5 and 10% in NGC 3201**;
  - but only 0.3% in ω Cen and 1% in M22.

  These are lower limits, because E_min ≤ E. A King model cut at the Jacobi energy would have
  none. The clusters with the most potential escapers are also those with the flattest outer
  σ profiles in SURVEY (NGC 6397 −0.42, NGC 3201 −0.40).
* **No detectable unbound population.** Stars with E_min > 0 are consistent with field plus the
  Gaussian-with-errors tail in every cluster. For example 47 Tuc has 178 observed against
  120 field + 81 Gaussian; NGC 6397 has 41 against 10 + 133. The upper limit is ≲ 0.1–0.3% of
  members.

**Caveat.** The membership caveat matters most here. The robust mixture keeps wing stars as
members, and the field correction uses a local sideband. The field correction is negligible
for most clusters, but for ω Cen, 47 Tuc and NGC 6752 it is comparable to the signal in the
outer rings.

---

## 4. Mass dependence inside Gaia (`mass_dependence.png`, `<NGC>_mass.csv`)

### Method

* Stars are split by magnitude relative to the empirical turn-off G_TO (found from the members'
  colour–magnitude diagram, 2.5–6 mag below the distance modulus): **giants+HB** (G < G_TO − 1.5),
  **SGB/TO**, **MS1** (G_TO + 0.5…1.5) and **MS2** (fainter, to G = 19).
* Masses come from `gcdf.massfunction.mass_from_absmag` measured relative to the turn-off:
  0.85 M☉ for giants, ≈ 0.84 for the SGB, 0.76 for MS1 and 0.5–0.7 for MS2 (the lower values
  in nearby clusters).
* Each PM is divided by the smooth all-star σ(R) at the star's radius, so classes with
  different radial distributions are compared fairly. One error-deconvolved mixture fit per
  class gives σ_class / σ_ref.
* The equipartition exponent η is fitted from σ ∝ m^−η (η = 0.5 is full equipartition).
* Null test: bright vs faint giants have the same mass, so their ratio must be 1. It is
  1.00 ± 0.05 in all but one cluster; 47 Tuc gives 1.04–1.06 ± 0.04.

### Results (inner zone R_gaia,min–3 r_h; ±1σ; in brackets with errors ×1.3)

| cluster | η inner | η outer (3 r_h–0.5 r_t) | mass range | verdict |
|---|---|---|---|---|
| NGC 6397 | **0.27 ± 0.06** (0.20) | 0.21 ± 0.09 (0.07) | 0.50–0.85 | detected inside; marginal outside |
| M4 | **0.20 ± 0.06** (0.14) | 0.21 ± 0.17 | 0.48–0.85 | detected inside (2–3σ after ×1.3) |
| NGC 6752 | **0.37 ± 0.10** (0.21) | 0.14 ± 0.13 (−0.18) | 0.71–0.85 | inside only, error-scale-sensitive |
| 47 Tuc | 0.16 ± 0.09 (0.08) | 0.02 ± 0.07 | 0.72–0.85 | marginal |
| ω Cen | −0.02 ± 0.12 | −0.02 ± 0.13 | 0.57–0.85 | none detected |
| M22 | 0.08 ± 0.13 | 0.12 ± 0.19 | 0.56–0.85 | none detected |
| others | – | – | – | error-dominated: faint stars have errors 0.4–1 σ, and η flips sign under ×1.3 |

* **Some mass dependence is detected inside ~3 r_h in the nearest clusters** (NGC 6397, M4,
  NGC 6752; marginal in 47 Tuc). η ≈ 0.15–0.3 (robust in NGC 6397 and M4; error-scale-sensitive
  in NGC 6752). The MS stars are 2–8% hotter than the giants. This agrees with SURVEY's HST
  faint/bright excess (3–10%) and with the multi-mass conclusion in PLAN.md that δ ≈ 0.1–0.2,
  well below full equipartition.
* **Outside 3 r_h no mass dependence is detectable** (η = 0.0 ± 0.1 typical). The test is weak:
  Gaia's mass lever arm is small (0.5–0.85 M☉), and the faintest stars' errors are 20–50% of σ.
* **Blue stragglers** (≈ 1.2 M☉; 30–120 per cluster) are *not* colder than the giants.
  - 47 Tuc 1.08 ± 0.08 and ω Cen 0.97 ± 0.05 / 1.08 ± 0.06, against an expected ≈ 0.90 for η = 0.3.
  - This is inconclusive: a colour–magnitude BSS selection in Gaia includes blends and field
    stars, and the numbers are small.

---

## 5. Non-spherical and non-equilibrium structure (`tilt_vR_h3.png`, `position_angles.png`, `pa_sectors.png`)

* **Velocity-ellipsoid tilt (correlation of v_R and v_T): zero (robust null).** The
  per-cluster average is |ρ| ≤ 0.02 (±0.005–0.02), with χ²_red ≈ 0.1–1.6 across rings in all
  clusters except M5 (3.1). The exceptions are single
  ≤ 3σ rings: NGC 3201 at 5 r_h has +0.08 ± 0.03, M5 at 6 r_h +0.09 ± 0.04, M55 −0.05 ± 0.03.
  A tidally sheared outer cluster would show ρ ≠ 0 at the 0.05–0.1 level. This is not seen
  inside 0.4 r_t, except possibly in NGC 3201 (§6).
* **Mean radial motion ⟨v_R⟩: zero within ±0.05 σ** in every ring. There is no expansion,
  contraction or perspective residual at the ≲ 0.1 km/s level. This confirms SURVEY.
* **σ versus position angle (8 sectors, after removing σ(R) and ⟨v_T⟩(R)).**
  - m = 1 (one-sided) and m = 2 (elongated) variations of σ are ≤ 3% and not significant in
    13 of 14 analysed zones.
  - The exception is **ω Cen at 1.5–3 r_h**: 2.3% higher σ along PA ≈ 8° (p = 2·10⁻⁵, about
    4σ). That is close to the projected rotation axis (PA₀ = 15°), i.e. along the minor axis.
    Marginal, one cluster.
  - M22 outer (3.8% at PA 141°, p = 0.009) is marginal and in a bulge field.
* **Mean rotation versus PA.** ⟨v_T⟩ shows an m = 2 pattern at p ≈ 10⁻³ in 47 Tuc and ω Cen
  (inner zone). An inclined, differentially rotating, flattened body produces this, but it is
  marginal (SURVEY's per-annulus test did not flag it).
* **Shape of the member distribution (counts) versus kinematic axes (robust for the
  rotators).** The member distributions of 47 Tuc (ε = 0.09–0.12 at PA 38–45°, 3.6–6.4σ),
  ω Cen (ε = 0.07–0.12, PA 108–110°, 4–6σ), M5 (ε = 0.14–0.19, PA 46–54°, 2.5–3.2σ) and M22
  (ε ≈ 0.10, PA 30–45°, ~3σ) are elongated. In each case the long axis lies
  **within 0–20° of the kinematic major axis** (the direction perpendicular to the projected
  rotation axis from the LOS rotation): 47, 105, 49 and 12° respectively.
  - So the flattening is **rotational, not tidal**: the directions to the Galactic centre and
    of the orbit are unrelated (e.g. 47 Tuc: Galactic centre 72°, orbit 169° mod 180).
  - The null test (field stars in the same annulus, for the Gaia scanning pattern) is
    insignificant for ω Cen and M5. It is significant for 47 Tuc (SMC gradient, PA 130°) and
    M22 (bulge gradient, PA 78°), but at PAs different from the members'.
* **Tidal elongation: NGC 3201 (marginal, one cluster).** At 3–10 r_h its members are elongated
  (ε = 0.20 ± 0.06, 3.6σ) along PA 113°. This lies between the directions to the Galactic
  centre (125°) and of the orbit (97°), as expected for tidal tails starting inside r_t. NGC
  3201 is known to have tidal tails. Its field stars show no such elongation (1.7σ).

---

## 6. Outskirts near and beyond r_t (`outskirts_density.png`, `outskirts_excess.csv`)

### Method

The surface density of members (G < 19) is the excess of stars inside a 3σ PM window over the
locally normalised field (sideband), in 15 log-spaced rings out to the edge of the Gaia cone.
It is compared with a King (1962) profile that uses the catalogue r_c and r_t, scaled to the
data at 2 r_h–0.25 r_t (not fitted).

### Results

* **Inside ~0.6 r_t the profiles fall *faster* than King with the catalogue (Jacobi) r_t
  (robust, 12 of 15 clusters).** Between 0.5 and 0.8 r_t we count 113 members in 47 Tuc where
  King predicts 1,334. The corresponding numbers are 96 vs 596 (NGC 6752), 71 vs 518
  (NGC 6397), 28 vs 221 (M4), 8 vs 412 (M22), 42 vs 304 (M12) and 44 vs 302 (M10).

  The stellar distribution therefore "ends" at roughly **0.4–0.6 r_J** in most clusters. The
  clusters under-fill their Roche lobes, which a single King/Wilson model with r_t = r_J cannot
  do. The exceptions are NGC 3201 (follows King to its 0.54 r_t cone edge), M5 and NGC 362
  (close to King).
* **Beyond ~0.7 r_t several clusters show a shallow envelope (marginal; small numbers).** The
  density stops falling steeply and flattens, at ~10⁻⁴–10⁻³ of the inner density. Members at
  0.8–1.3 r_t compared with King(catalogue):
  - 47 Tuc 21 ± 7 vs 43;
  - **NGC 6752 28 ± 9 vs 18** (and 14 ± 6 at 1.15 r_t, where King is 0);
  - **M5 36 ± 6 vs 32**;
  - **NGC 362 23 ± 5 vs 10**;
  - NGC 288 4 ± 2.5 vs 0.4.

  Because the inner profile is steeper than King, these envelopes are a clear *excess* over
  any profile that matches the steep fall at 0.3–0.6 r_t. Their natural interpretation is the
  potential escapers / tidal debris of §3.
* **Kinematics beyond 0.6 r_t:** no cluster has ≥ 200 members there, so the shape and σ beyond
  0.6 r_t could not be measured reliably. The outermost measurable rings (0.3–0.4 r_t) are
  those of §2–3.

---

## 7. Other things found: the blue vs red half of the red-giant branch (`<NGC>_pops.csv`)

The red giants were split at fixed magnitude into the blue and the red half (colour residual
from a ridge line). In clusters with multiple stellar populations, or ω Cen's metallicity
spread, the two halves differ in composition (crudely in Gaia BP−RP). Results:

| cluster | σ_T/σ_R blue | σ_T/σ_R red | ⟨v_T⟩/σ blue / red | median R/r_h blue / red |
|---|---|---|---|---|
| 47 Tuc | **0.90 ± 0.03** | **1.00 ± 0.03** | 0.72 / 0.67 | 2.9 / 3.5 |
| ω Cen | 0.90 ± 0.02 | 0.96 ± 0.02 | 0.43 / 0.41 | 2.5 / 2.9 |
| M5 | 0.89 ± 0.06 | 1.00 ± 0.05 | 0.61 / 0.65 | 2.1 / 3.6 |
| NGC 6752 | 0.98 ± 0.06 | 0.82 ± 0.05 | 0.16 / 0.26 | 2.4 / 2.4 |
| others | differences < 2σ | | | |

* In 47 Tuc (2.5σ), ω Cen (2.1σ) and M5 (1.4σ) the **blue half is more radially anisotropic and
  more centrally concentrated**. This resembles the literature result that the second
  (enriched) population of 47 Tuc is more concentrated and more radially anisotropic.
* NGC 6752 shows the opposite sign (2.1σ).
* **Marginal.** Part of the difference can come from the different radial distributions, since
  anisotropy varies with radius. Blends and differential reddening also change colours.
* The rotation does not differ between the halves.

---

## 8. Summary of findings

| # | finding | clusters | flag |
|---|---|---|---|
| F1 | v_R flat-topped like a truncated (King/Wilson) DF: κ_R ≈ −0.2 → −0.45 from r_h to 5 r_h; never peaked inside 0.3 r_t | all 11 measurable | **robust** |
| F2 | κ_T − κ_R confirms the anisotropy pattern independently: >0 in rotators and in NGC 3201/NGC 6752 outskirts (radial); most flat-topped v_T in M4 and ω Cen outskirts (tangential) | 8 | **robust as a pattern**; per cluster 2–4σ |
| F3 | rotation is skewed: h₃(v_T) ≈ −0.1 to −0.25 relative to the rotation sense; v_R null = 0 | 47 Tuc, ω Cen (≥ 10σ); M5, M22 | **robust** |
| F4 | fewer fast stars than a Gaussian, but 1.7–10% of members at 0.3–0.4 r_t are above the critical (Jacobi) energy (lower limits); none detectably unbound | all | **robust trend**; amounts depend on M, r_t, Φ |
| F5 | mass dependence η ≈ 0.15–0.3 inside 3 r_h; none detectable outside; BSS not colder | NGC 6397, M4 (robust), NGC 6752 (error-scale-sensitive), 47 Tuc (marginal) | **marginal–robust** |
| F6 | no ellipsoid tilt, no ⟨v_R⟩, no significant σ(PA) asymmetry (one 4σ m = 2 in ω Cen); v_R skewness ≈ 0 except NGC 3201 outskirts (+0.08, 3σ) | all | **robust null** |
| F7 | member flattening aligned with the kinematic major axis (rotational, not tidal) | 47 Tuc, ω Cen, M5, M22 | **robust** |
| F8 | outer elongation towards the Galactic centre / orbit (tidal) | NGC 3201 | marginal, one cluster |
| F9 | density falls faster than King(r_t = r_J) at 0.3–0.6 r_J; shallow envelope beyond ~0.7 r_J | steep fall: 12 clusters (robust); envelope: NGC 6752, M5, NGC 362, 47 Tuc (marginal) | see text |
| F10 | blue RGB half more radially anisotropic and more concentrated | 47 Tuc, ω Cen (M5) | marginal, possibly systematic |

---

## 9. Implications for models

### What the star-level data *demand*

1. **An energy truncation that removes the fastest stars (F1, F4).** The flat-topped v_R
   distributions everywhere inside 0.3 r_t are the direct signature of a lowered (truncated)
   DF. An untruncated isothermal, or a model with long-tailed velocity distributions (e.g. a
   plain Michie with small r_a, which is untruncated), is excluded.
2. **Not a sharp truncation at the Jacobi energy.**
   - The outskirts contain 2–10% potential escapers (F4) and, in several clusters, a shallow
     envelope beyond 0.7 r_J (F9).
   - The bound profile ends at ≈ 0.5 r_J (F9).
   - A single King model with r_t = r_J gets both wrong. A King/Wilson model with its own
     smaller truncation radius gets the bound part right but has no escapers.

   This sharpens SURVEY point 4 (σ ∝ R^−½ out to 0.5 r_t): the flat outer σ and the envelope
   are probably the same population.
3. **Rotation with a skewed velocity distribution (F3).** The odd part of the DF must
   concentrate the rotation in a subset of orbits. The h₃ of v_T is an observable that the
   current tanh(L_z/L₀) form underpredicts by a factor 3–10.
4. **Flattening tied to rotation (F7).** This confirms SURVEY's case for a flattened
   (axisymmetric, even-in-L_z) component, and adds that the flattening axis is the rotation
   axis, not the tide.
5. **Mild, radius-dependent anisotropy of both signs (F2).** It is radial in the outskirts of
   NGC 3201 and NGC 6752 and tangential in M4 and ω Cen's outskirts. β(E) (Cuddeford–Louis)
   or h(c) families with a sign-changing amplitude are needed. Strong Michie/OM anisotropy is
   excluded by the shapes as well as by σ_T/σ_R.

### What the data rule out or do not constrain

* **Ruled out:**
  - Strong radial anisotropy anywhere (shape and σ ratio agree).
  - An unbound / extra-tidal population above ~0.3% inside 0.6 r_t.
  - Velocity-ellipsoid tilts ≳ 0.03 (in correlation) inside 0.4 r_t.
  - Expansion or contraction ≳ 0.04 σ.
* **Not constrained by Gaia alone:**
  - the cores (crowding);
  - kinematics beyond 0.6 r_t (too few stars);
  - mass segregation outside 3 r_h and the BSS;
  - the m = 1/2 position-angle structure of σ at the ≲ 2–3% level;
  - multiple-population kinematics (Gaia colours are too crude).

### New model ideas suggested by the star-level data (beyond SURVEY §4)

1. **Potential-escaper component / soft truncation in energy around E_J** (F1, F4, F9).
   - Give the DF a smooth tail across the critical energy, for example f(E) ∝ (E_J − E)^g with
     a separate, small "escaper" term extending to E ≈ E_J + Δ, as in Claydon et al. (2017)
     and Daniel et al. (2017), where the escapers are rotating-frame bound.
   - Alternatively, let the truncation energy sit below E_J with r_t ≈ 0.5 r_J.
   - Test it on κ_R in the outermost rings: it must stay ≈ −0.4 at 0.2–0.3 r_t but approach 0
     near 0.3–0.4 r_t (NGC 6752), together with the envelope density and the counts above E_J.
2. **"Two-temperature" rotation: a rotating subset plus a non-rotating hot majority** (F3).
   - For example f = f_hot(E, L) + ε f_rot(E, L, L_z), where f_rot is a cooler, flattened
     component with near-circular orbits rotating in one sense.
   - Alternatively, steepen the odd function (small δ in the tanh "direction" mode, which
     makes R(L_z/L) step-like).
   - Constrain it with h₃(v_T) ≈ −0.2 and κ_T ≈ +0.1–0.15 about the mean in 47 Tuc. Such a
     cooler rotating component would also produce the flattening (F7) self-consistently. This
     is a single mechanism for SURVEY's points 2 and 3 and F3/F7 here.
3. **Use the full velocity distribution, not only σ, in the likelihood.** κ_T − κ_R separates
   anisotropy from σ systematics (F2). A discrete (per-star) likelihood, or binned
   generalized-Gaussian shapes, would add an anisotropy constraint that does not depend on
   the distance or the Gaia error scale. This matters because the 47 Tuc fits pull the
   distance by 10% (PLAN.md).
4. **Tangential bias tied to the escape process.** The tangential signal (M4, ω Cen
   outskirts; flat-topped v_T) appears where the potential-escaper fraction is moderate. A
   Cuddeford–Louis α(E) that turns negative near E_J, so that radial orbits are preferentially
   lost, is the physically motivated form (preferential loss of radial orbits in a tidal
   field). It should be tested against κ_T in M4/M55 and ω Cen.
5. **Mass dependence only in the inner 3 r_h** (F5). A multi-mass model with δ ≈ 0.1–0.3 is
   consistent with this. If later fits want strong segregation in the outskirts, that is not
   supported by Gaia.
6. **(Low priority, one cluster)** an explicitly tidal, non-axisymmetric outer term for NGC
   3201 (F8; the tilt ρ = +0.08 ± 0.03 and v_R skewness h₃ = +0.08 ± 0.025 at 5 r_h). This is not needed for the other clusters inside
   0.6 r_t.

### Caveats on these implications

* The escaper fractions use a Plummer potential with catalogue M and r_t. Changing M by 20%
  moves E_J and the counts substantially. Only the *trend* (rising to several % at
  0.3–0.4 r_t) and the *comparison with the Gaussian* are robust.
* κ is measured beyond the Gaia crowding limit only (≥ 0.4–2.6 r_h), so the inner,
  isotropic-core region (SURVEY F1) is not tested here.
* The reference models are a handful of fixed examples, not a family scan. "Matches King"
  means within ≈ 0.1 in κ, which is about the spread between W0 = 5 and 9 and Wilson g = 2.
