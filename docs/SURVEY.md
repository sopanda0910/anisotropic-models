# SURVEY: qualitative comparison of GC kinematics (Gaia DR4 + HST HACKS + LOS)

The aim is to decide which model features matter before any fitting. **No model was fitted.**
The only model curves are isotropic King (lowered-isothermal) reference models from `gcdf`.
Each one has W0 chosen so that log(r_t/R_c) matches the catalogue concentration c; they are
reference shapes, not fits.

**Extended sample (13 more clusters, 28 in total): see §8 at the end.** §1–7 describe the
original 15 and are unchanged.

Pipeline and data provenance: [DATA.md](DATA.md) §15. To regenerate everything:
`scripts/run_phase_d.py --survey`, then `scripts/survey_compare.py`.
Numbers: `figures/survey/survey_table.{csv,json}`. Per-cluster pages: `figures/data/<NGCnnnn>/`,
eight figures each, the same set as for 47 Tuc.

| Figure (`figures/survey/`) | Content |
|---|---|
| `a_anisotropy.png` | σ_T/σ_R vs R/r_h: HST bright (◆), HST faint (open ◆), Gaia (●). Also Gaia √(σ_T²+⟨v_T⟩²)/σ_R (■, rotation included). |
| `a_anisotropy_overlay.png` | The same, overlaid by concentration group, with group means of both ratios |
| `b_sigma_norm.png` | σ/σ₀ vs R/r_h for PM (1D) and LOS, with the isotropic King LOS/PM curves |
| `c_rotation.png` | Gaia ⟨v_T⟩/σ₀ (with ⟨v_R⟩ as a null test) and LOS sinusoid amplitude A/σ₀ per radial bin |
| `d_outer.png`, `d_outer_slopes.png` | Outer σ vs R/r_t with King and Keplerian references; fitted outer log-slope vs King |
| `e_central.png` | Inner σ_R, σ_T and LOS in arcsec, with fine HST bins of ~120 stars each, r_c, and r_infl of a 0.5% BH |

Conventions:
* r_h is Baumgardt's projected half-light radius and σ₀ his central σ.
* All PM km/s values scale with the catalogue D.
* "Gaia reliable": R > R_gaia,min, the radius outside which ≥ 25% of G < 19 members pass the
  astrometric cuts, and R < 0.6 r_t; at least 150 members per bin for the averages.
* Ratios are inverse-variance means over the bins in each R/r_h range. Errors are
  statistical; where χ²_red > 2, read them as ×√χ²_red.
* **σ_T is measured about the bin's mean ⟨v_T⟩.** In rotating clusters σ_T/σ_R therefore
  mixes anisotropy with rotation. The rotation-inclusive ratio
  t ≡ √(σ_T² + ⟨v_T⟩²)/σ_R is the projected second moment about zero. That is exactly what
  an f(E,L) + odd-L_z model predicts from its even part, so **t, not σ_T/σ_R, is the quantity
  to compare with the β of a non-rotating family.** t needs a physical ⟨v_T⟩, which only
  Gaia provides. HACKS PMs are relative (plate transformations remove solid-body rotation),
  so inside the HST field only σ_T/σ_R about the mean is available.

## 1. Sample and data

All 15 requested clusters were processed. There are no substitutions. ω Cen has no HACKS
catalogue (HACKS does not include NGC 5139), so it has no HST data. NGC 3201 was downloaded
with a 0.6° cone (= 0.6 r_t): the archive aborted every query on its 1° cone.

| Cluster | c = log(r_t/r_c), r_c/r_h | group | N Gaia (p>0.5, G<19) | N HST bright (F606W lim) | N LOS (members, non-binary) | R_gaia,min ′ (r_h) | HST R_max / r_h | Gaia×HST z-scale (N) |
|---|---|---|---|---|---|---|---|---|
| M15 (7078) | 3.34, 0.03 | core-collapsed | 2,057 | 27,390 (20.8) | 1,778 | 1.7 (2.6) | 3.8 | 1.8 (47) |
| M30 (7099) | 2.90, 0.04 | core-collapsed | 1,681 | 7,058 (20.3) | 746 | 1.1 (1.0) | 1.9 | 1.7 (167) |
| NGC 6397 | 2.55, 0.07 | core-collapsed | 14,461 | 4,436 (19.0) | 2,316 | 1.2 (0.4) | 0.9 | 1.3 (611) |
| NGC 6752 | 2.35, 0.10 | core-collapsed | 14,064 | 12,082 (19.0) | 1,729 | 2.1 (0.9) | 1.7 | 1.5 (474) |
| 47 Tuc (104) | 2.31, 0.15 | concentrated | 37,055 | 35,434 (19.0) | 4,702 | 4.6 (1.5) | 1.2 | 2.5 (35) |
| NGC 362 | 2.31, 0.19 | concentrated | 2,322 | 22,096 (20.4) | 542 | 1.8 (2.1) | 2.8 | 1.9 (188) |
| M4 (6121) | 2.08, 0.18 | concentrated | 13,115 | 3,213 (19.0) | 2,981 | 0.8 (0.2) | 0.9 | 1.1 (486) |
| M22 (6656) | 1.94, 0.28 | concentrated | 12,056 | 11,527 (19.0) | 1,129 | 3.7 (1.1) | 1.1 | – (16) |
| M10 (6254) | 1.86, 0.25 | concentrated | 4,520 | 5,309 (19.2) | 464 | 1.6 (0.8) | 0.9 | 1.5 (76) |
| M5 (5904) | 1.86, 0.32 | concentrated | 6,105 | 21,661 (20.1) | 962 | 2.2 (1.4) | 1.6 | 1.8 (53) |
| ω Cen (5139) | 1.69, 0.57 | extended core | 43,159 | – (no HACKS) | 6,008 | 7.1 (1.5) | – | – |
| M12 (6218) | 1.60, 0.43 | extended core | 4,425 | 4,313 (19.2) | 464 | 1.3 (0.7) | 1.1 | 1.4 (293) |
| NGC 288 | 1.43, 0.60 | extended core | 1,972 | 1,552 (20.5) | 607 | 0.5 (0.2) | 1.0 | 1.3 (382) |
| M55 (6809) | 1.32, 0.54 | extended core | 7,593 | 3,720 (19.3) | 616 | 1.3 (0.4) | 0.6 | 1.7 (189) |
| NGC 3201 | 1.70, 0.32 | extended core | 8,304 | 2,817 (19.0) | 3,289 | 1.0 (0.3) | 0.6 | 1.5 (590) |

"Core-collapsed" follows the Harris (2010) 'c' flag. "Concentrated" means c ≥ 1.85.

## 2. Qualitative table

Notation for anisotropy: σ_T/σ_R (about the mean) → t (rotation included), Gaia
reliable bins. "In" means HST, R < r_h. Symbols: ≈1 is within 2σ of 1; **bold** is ≥ 4σ.

| Cluster | Inner (HST, < 0.5 / 0.5–1 r_h) | 1–3 r_h: σ_T/σ_R → t | 3–8 r_h: σ_T/σ_R → t | Radial anisotropy survives rotation? | Rotation: v_T/σ at ~r_h (R/r_h); LOS A [km/s]; i from LOS | ε (members) | Outer slope d ln σ/d ln R (King) | Centre: innermost fine bin / outer fine bins (r_in″, r_infl″) | Main caveats |
|---|---|---|---|---|---|---|---|---|---|
| M15 | 1.00±0.02 / 0.956±0.011 | HST only: **0.87±0.01** (falls to 0.82 at 2.5 r_h) | **0.77±0.03 → 0.95±0.03**; >8 r_h: 0.73±0.05 → 0.82±0.05 | Mostly **no** at 3–8 r_h (t within 1.6σ of 1); partly at >8 r_h (3.5σ, few members). Inner HST deficit untestable. | **0.63±0.06** (3.7); A = 1.26±0.31 (2.1 peak); i ≈ 25° (18–31°) | 0.09±0.02 | −0.50±0.04 (−0.98) | 1.01±0.05 (4.2″, 1.3″) | Gaia only beyond 2.6 r_h (1.7′); 2,057 Gaia members; LOS σ below PM σ (D?) |
| M30 | 0.99±0.02 / 0.94±0.02 | ≈1: 0.98±0.04 → 1.01±0.04 | 0.86±0.07 → 0.88±0.07 | marginal (1.8σ) | 0.22±0.07 (1.1); A = 0.44±0.19; i poorly constrained | 0.06±0.02 | −0.41±0.07 (−0.80) | 1.01±0.05 (2.6″, 1.8″) | faint/bright 1.20 (faint errors ≈ σ); 1,681 Gaia members |
| NGC 6397 | 1.00±0.02 / 1.00±0.02 | 0.966±0.012 → 0.966 | ≈1: 0.98±0.02 | yes but weak (2.8σ, 1–3 r_h); no rotation | 0.03±0.04; A = 0.44±0.11 (4σ, LOS only) | 0.02 | **−0.42±0.015** (−0.78) | 1.02±0.05 (4.7″, 5.1″) | HST field only 0.9 r_h |
| NGC 6752 | 0.99±0.01 / 0.97±0.02 | 0.959±0.011 → 0.977±0.012 | **0.920±0.014 → 0.950±0.014** | **yes**, weakened (3.6σ at 3–8 r_h) | 0.20±0.04 (1.0); A = 0.27±0.18; i ≈ 25° (15–34°) | 0.01 | −0.53±0.015 (−0.75) | 1.00±0.05 (2.4″, 4.7″) | – |
| 47 Tuc | **0.976±0.006 / 0.946±0.010** | **0.895±0.008 → 1.132±0.009** | **0.933±0.007 → 1.134±0.009**; >8: 0.96 → 1.07±0.02 | **no: reverses to tangential** once rotation is included | **0.70±0.02** (1.5), peak v_T 6.5 km/s at 1.7 r_h; A = 3.4±0.2 (4.5 peak); **i ≈ 35° (32–37°)** | **0.10** | −0.53±0.007 (−0.75) | 1.06±0.05 (3.0″, 5.9″) | Gaia only beyond 1.5 r_h; SMC field; 18 r_h bin (0.69) hollow |
| NGC 362 | 1.00±0.01 / 1.00±0.01 | ≈1 | ≈1: 1.03±0.03 | – (isotropic) | 0.12±0.07; A = 0.3±0.4 | 0.02 | −0.58±0.03 (−0.81) | 0.92±0.04 (2.6″, 1.7″) | SMC background; 2,322 Gaia members; Gaia beyond 2.1 r_h only |
| M4 | 0.98±0.01 / **1.07±0.02** | **1.054±0.014 → 1.056** | 1.10±0.03 → 1.11±0.03 | – (**tangential** without rotation) | 0.00±0.04; A = 0.10±0.11 | 0.01 | −0.45±0.025 (−0.69) | 1.07±0.06 (9.9″, 9.8″) | HST errors relaxed to 0.134 mas/yr; HST field 0.9 r_h |
| M22 | 1.00±0.01 / – | **0.939±0.012 → 1.008±0.012** | 0.938±0.017 → 1.00±0.02 | **no**: disappears with rotation | 0.31±0.04 (1.2); A = 2.5±0.3; i ≈ 49° (44–54°) | **0.10** | −0.49±0.02 (−0.69) | 1.04±0.05 (4.9″, 7.6″) | bulge field (b = −7.6°); only 16 Gaia×HST matches |
| M10 | 1.01±0.02 / 1.04±0.02 | ≈1 | 1.08±0.04 → 1.09±0.04 (2σ tangential) | – | 0.04±0.07; A = 0.25±0.32 | 0.02 | −0.54±0.04 (−0.60) | 1.12±0.06 (6.4″, 4.3″; 2σ) | 4,520 Gaia members |
| M5 | 1.02±0.01 / **0.955±0.010** | 0.931±0.021 → **1.126±0.024** | 0.963±0.023 → **1.16±0.03** | **no: reverses to tangential** | **0.60±0.07** (1.4); A = 2.9±0.2; i ≈ 39° (35–43°) | **0.15** | −0.47±0.02 (−0.69) | 1.05±0.05 (2.8″, 3.7″) | Gaia only beyond 1.4 r_h |
| ω Cen | – (no HST) | **0.874±0.006 → 0.992±0.007** (0.83 at 1.5–2 r_h → 0.97) | 1.03 → **1.085±0.009** | **no**: disappears; tangential beyond 3 r_h | **0.52±0.02** (1.5), v_T = 7.0 km/s at the innermost Gaia bin (1.2 r_h; still rising inward?); A = 5.2±0.2; i ≈ 46° (44–48°) | **0.10** | −0.51±0.01 (−0.70) | – | no HST; Gaia only beyond 1.5 r_h (7.1′); χ²_red = 4 at 1–3 r_h |
| M12 | 1.01±0.02 / 0.97±0.02 | ≈1 | ≈1 | – | 0.09±0.07; A = 0.04±0.24 | 0.07±0.01 | −0.58±0.05 (−0.65) | 0.96±0.05 (7.2″, 4.2″) | 464 LOS stars |
| NGC 288 | ≈1 | 1.08±0.05 → 1.10±0.05 | ≈1 (±0.12) | – | 0.06±0.08; A = 0.09±0.17 | 0.02 | – | 1.13±0.07 (17″, 4.9″) | HST error cut 0.036 mas/yr leaves 1,552 stars; no faint sample |
| NGC 3201 | 0.99±0.02 / 0.94±0.02 | **0.879±0.016 → 0.904±0.016** | 0.90±0.02 → 0.92±0.02 | **yes** (6σ at 1–3 r_h, 3.3σ at 3–8 r_h); rotation is small | 0.18±0.05 (1.0); A = 0.07±0.10 overall, but the LOS PA₀ flips between bins; i ≈ 51° (40–59°) | 0.08±0.01 | **−0.40±0.02** (−0.69) | 1.02±0.05 (11.8″, 8.9″) | 0.6° Gaia cone; b = +8.6° field; HST field 0.6 r_h; known tidal tails |
| M55 | 1.04±0.02 / 1.02±0.03 | **1.094±0.018 → 1.109** | **1.20±0.06 → 1.24±0.06** | – (**tangential**, little rotation) | 0.02±0.06; A = 0.50±0.25 | 0.02 | −0.50±0.055 (−0.73) | 1.00±0.05 (11″, 6.5″) | Sgr dSph/bulge foreground; HST field 0.6 r_h |

Per-annulus PM pattern test (`*_pm_pattern.csv`): each Gaia annulus was fitted with
m(PA) = a₀ + first and second harmonics, separately in μ_R and μ_T. **No annulus in any cluster
shows a significant harmonic** (p < 10⁻³ in none). The largest fitted pattern rms is
0.15–0.44 σ_T, which is consistent with noise in the sparse outer bins. So the mean PM motion
is purely tangential, ⟨v_R⟩ ≈ 0 everywhere (see `c_rotation.png`), and no σ is inflated by
a PA-dependent mean. This is expected: a rotating axisymmetric system projects to a purely
tangential mean PM at any inclination, because the line-of-sight-odd terms cancel.

## 3. Recurring features

**Robust (≥ 4σ in several clusters, or seen in every cluster):**

1. **Isotropic centres.** Inside 0.5 r_h, HST gives σ_T/σ_R = 0.98–1.04 in all 14 clusters
   with HACKS, each consistent with 1 within ~2σ (47 Tuc 0.976±0.006 is the most deviant).
   Bright and faint HST stars agree.
2. **Rotation is common and strong in the massive and flattened clusters.** v_T/σ at ~r_h is
   0.5–0.7 in 47 Tuc, M5, M15 and ω Cen, ~0.3 in M22 and ~0.2 in NGC 6752 and M30.
   - The plane-of-sky rotation curve rises to a peak at ~1.2–2 r_h (47 Tuc 1.7, M5 2.1, M22
     1.3; ω Cen and M15 peak at or inside the Gaia crowding limit). It then falls roughly as
     R⁻¹ (47 Tuc: 6.5 → 2.0 → 1.0 km/s at 1.7, 8 and 14 r_h).
   - PM and LOS rotation are consistent: both detected, LOS PA₀ stable with radius. Their
     ratio gives axis angles from the line of sight of 25–50° (47 Tuc 35°, M5 39°, ω Cen 46°,
     M22 49°, M15 25°).
   - The four strongest rotators (47 Tuc, M5, ω Cen, M22) are also the four flattest
     member distributions (ε ≈ 0.10–0.15, against 0.01–0.02 for non-rotators). M15
     (ε = 0.09) fits the same pattern. The one exception is NGC 3201 (ε = 0.08 with
     v/σ = 0.18), which is probably tidal elongation along its tails.
3. **Apparent radial anisotropy beyond r_h is largely rotation.** σ_T/σ_R about the mean
   drops to 0.87–0.94 at 1–3 r_h in every strong rotator. Including ⟨v_T⟩²:
   - 47 Tuc and M5 become **tangential** (t = 1.13, 1.13–1.16, ≥ 5σ).
   - ω Cen and M22 become isotropic (t = 0.99, 1.01), and ω Cen is tangential (1.085) beyond
     3 r_h.
   - M15 goes from 0.77 to 0.95 ± 0.03.
   - The only clusters with radial anisotropy that survives are slow rotators:
     **NGC 3201** (t = 0.904±0.016 at 1–3 r_h, 6σ; 0.92±0.02 at 3–8 r_h),
     **NGC 6752** (t = 0.950±0.014 at 3–8 r_h) and NGC 6397 (0.966±0.012 at 1–3 r_h,
     2.8σ), plus marginally M30 and the M15 outskirts beyond 8 r_h.
   - In every case the surviving signal is mild: β ≈ 0.1–0.2 (NGC 3201 is the largest, at
     β ≈ 0.18).
4. **σ(R) keeps falling as ≈ R^−1/2 out to the last bin (0.4–0.6 r_t).** The outer log-slopes
   are −0.40 to −0.58 in all 14 measurable clusters. Each one is flatter than an isotropic King
   model with the catalogue concentration over the same R/r_h, which predicts −0.60 to −0.98.
   σ/σ₀ in the last bin is 0.2–0.45, where the c-matched King has already truncated
   (King's own r_t is only 9–13 R_h, against a catalogue r_t/r_h of 16–65). There is no sign
   of a σ floor, and none of a sharp drop. NGC 6397 (−0.42±0.015), NGC 3201 (−0.40±0.02) and M30
   (−0.41±0.07) are slightly flatter than Keplerian.
5. **Mild mass segregation in σ.** Faint (lower-mass) HST stars are 3–10% hotter than bright
   ones in every cluster with a faint sample: 1.03–1.10, typically ±0.01. M30 (1.20) and
   NGC 288 are error-dominated and not trusted.

**Marginal / cluster-specific (2–4σ, or a single cluster):**

6. **Tangential anisotropy without rotation** in some low-concentration or nearby clusters:
   - M55: 1.09±0.02 at 1–3 r_h and 1.20±0.06 at 3–8 r_h.
   - M4: 1.05±0.01 and 1.10±0.03, starting already at 0.5–1 r_h in HST (1.07±0.02).
   - M10 (1.08±0.04) and NGC 288 (1.08±0.05) at the ~2σ level.

   These are not tidal-edge effects. They set in at 1–3 r_h, well inside r_t. M4 and M55
   are near the bulge, the cluster with the lowest σ in mas/yr, and have the largest relative
   effect, so spatially correlated Gaia systematics (≈ 0.01–0.02 mas/yr) and residual field
   contamination must be excluded before believing them.
7. A **dip in σ_T/σ_R inside r_h** (HST, 0.5–1 r_h): 47 Tuc 0.95, M5 0.955±0.010, M15
   0.956±0.011, M30 0.94±0.02. The four are rotators or near-rotators, and HST cannot add
   ⟨v_T⟩ because the plate solution removes the rotation. So this is also probably rotation,
   not anisotropy.
8. **Central σ:** no rise is detected. The innermost fine HST bin (2.4–17″) divided by the
   outer fine bins is 0.92–1.13 in every cluster, each within ~2σ of 1 and of the King
   expectation (1.00–1.13). The innermost bins reach inside r_infl(0.5% BH) only in
   NGC 6752 (2.4″ vs 4.7″), 47 Tuc (3.0″ vs 5.9″), M5 (2.8″ vs 3.7″) and NGC 6397 (4.7″ vs
   5.1″), with ~120 stars and ±5% per bin. These data exclude a ≳ 15% rise at ~r_infl but
   cannot test a 0.5% BH, whose rise is concentrated inside r_infl. No dip is seen either.
9. **LOS vs PM σ:** in M15 the LOS σ is 5–15% below the PM σ at 0.3–3 r_h (distance too large
   by that amount, or LOS binaries/selection). Elsewhere LOS and PM agree within errors with
   the catalogue D.

## 4. What the planned model families cannot produce

| Observed feature | King / Michie / OM | β(E) Cuddeford–Louis | circularity h(c), A(ε) | rotating f_even[1+κ tanh(L_z/L₀)] | central BH |
|---|---|---|---|---|---|
| Isotropic centre | ✓ | ✓ | ✓ (A → 0 at centre) | ✓ | ✓ |
| t > 1 (tangential) at 1–8 r_h *with* strong rotation (47 Tuc, M5, ω Cen outside 3 r_h) | ✗ (β ≥ 0 everywhere; OM β → 1) | ✓ only if β(E) can go negative at intermediate E | ✓ (A < 0 at intermediate ε) | does not change second moments: needs a tangential f_even | – |
| Tangential bias with no rotation at 1–3 r_h (M4, M55) | ✗ | ✓ if β∞(E) < 0 | ✓ | – | – |
| Weak radial bias that persists (NGC 3201 β ≈ 0.18 at 1–3 r_h; NGC 6752 β ≈ 0.1 at 3–8 r_h) | Michie ✓ (r_a ≈ 5–10 r_h); OM overshoots (β → 1) | ✓ | ✓ | – | – |
| Isotropic → radial → isotropic/tangential with R (ω Cen, 47 Tuc in σ_T/σ_R) | ✗ | ✓ (designed for it) | ✓ | – | – |
| **Flattening ε ≈ 0.1–0.15 correlated with rotation** | ✗ | ✗ | ✗ | **✗: the odd-L_z part keeps ρ spherical** | – |
| Rotation curve peaking at ~1.5–2 r_h then ∝ R⁻¹ | – | – | – | ✓ qualitatively (tanh gives a rigid rise then flattening of Ω·R? needs L₀ ~ L at r_h; the R⁻¹ fall needs κ, L₀ such that v_φ ∝ 1/R, which a single tanh(L_z/L₀) gives only if f_even's L distribution cooperates) | – |
| PM and LOS rotation consistent with a single inclined axis (i ≈ 25–50°) | – | – | – | ✓ (needs an inclination parameter) | – |
| σ ∝ R^−1/2 out to 0.5 r_t, no King-like truncation at ~10 r_h | ✗ for the c-matched King (truncates too early); ✓ for low-W0 or larger r_t at fixed core | depends on f₁ | depends on f₁ | – | – |
| Faint stars 3–10% hotter (partial equipartition) | ✗ single mass | ✗ | ✗ | ✗ | – |
| No central σ rise at ≥ 2.5″ | ✓ | ✓ | ✓ | ✓ | ✓ for M_• ≲ 0.5% (unconstrained) |

In short:
1. **Rotation must be in the model from the start for 6 of 15 clusters.** Anisotropy must then
   be judged from t, not from σ_T/σ_R.
2. Once rotation is included, the dominant anisotropy signature beyond r_h is **mildly
   tangential**, not radial. King/Michie/OM cannot produce it. β(E) or h(c) with a negative
   branch can.
3. The odd-L_z rotation family keeps ρ spherical, so it **cannot reproduce the flattening
   that accompanies rotation**. An axisymmetric f(E, L_z, …) with an even L_z dependence
   (or a flattening term) is needed for 47 Tuc, M5, ω Cen, M22 and M15.
4. The f₁ (energy part) must allow σ ∝ R^−1/2 out to ~0.5 r_t, i.e. a less abrupt
   truncation than King at the catalogue concentration. LIMEPY's g or a larger r_t/r_h
   would do this.
5. Single-mass models are adequate only for a narrow tracer. The faint-star σ excess is
   small but universal.

## 5. Data problems and caveats

* **Gaia DR4 crowding:** `unreliable_astrometry` removes almost all members inside 0.2–2.6 r_h
  (table in §1). For the dense and distant clusters (M15, NGC 362, 47 Tuc, ω Cen, M5) the
  Gaia profile, and with it ⟨v_T⟩ and t, starts only at 1.4–2.6 r_h. The rotation peak of
  ω Cen and M15 may lie inside that limit.
* **HST:** relative PMs only, so there is no ⟨v_T⟩ and t is unavailable inside the Gaia
  limit. The HST quality selection is ours, not Libralato+22's; the profiles agree with
  their `vdisp.txt` to a few %, with ours ~5% higher in M15.
  - Gaia×HST error-scale test: combined z = 1.1–1.9, and 2.5 in 47 Tuc (35 stars only). PM
    errors are underestimated by a factor ~1.5 somewhere in crowded regions. Effect on σ:
    ≲ 3% for HST bright stars.
  - Faint-star σ is affected more: M30's 1.20 ratio is probably errors, not equipartition.
* **Bug fixed during this work:** the HACKS (ra, dec) are at the Gaia epoch, not the stated
  PM reference epoch. The previous propagation broke the Gaia×HST match for high-PM
  clusters. NGC 6752's z-scale changed from 1.58 to 1.54; see DATA.md §15.
* **NGC 3201:** the Gaia cone is 0.6° (0.6 r_t), so the field model is constrained by a
  smaller area. The outermost analysed bin is at 9 r_h = 0.56 r_t. Its large differential
  reddening and tidal tails could bias the outer bins.
* **Distant clusters** (M15, M30, NGC 362, NGC 288; D ≈ 9–11 kpc) have only 1,700–2,300
  Gaia members at G < 19, so their outer bins (> 8 r_h) have 40–80 members each.
* **Membership** uses an isotropic, non-rotating Gaussian cluster component. In fast
  rotators, outer-bin p_mem is slightly mis-weighted; the profile fits re-fit mean and σ per
  bin, so they are robust to this.
* **Ellipticity** is from member counts in a circular annulus outside the crowding limit
  (shape tensor of unit vectors, ε ≈ 2e₂/(1+e₂)). It is diluted by residual field stars and
  azimuthal incompleteness. Treat the values as relative, not as structural ε.
* **Field contamination near the bulge** (M22, M4, M10, M12, M55) and the **SMC** behind 47
  Tuc and NGC 362 are modelled by the XD field components. The outermost hollow bins
  (< 150 members) are indicative only.
* **Spatially correlated Gaia systematics** (~0.01–0.02 mas/yr on degree scales) were not
  tested. They matter most for distant, cold clusters: NGC 288, M30, M55 (σ_outer ≈
  0.05–0.1 mas/yr).
* The isotropic King reference uses W0 matched to Baumgardt's c. For core-collapsed
  clusters that gives W0 = 10–15 and a King r_t/R_h of only ~9, so the reference truncates far
  inside the catalogue r_t. This is a statement about King models at fixed c, not a fit.

---

## 8. Extended sample: 13 more clusters (2026-12-04)

**Why.** The 15-cluster sample was biased towards nearby, compact, "Roche-underfilling"
clusters (POPULATION.md §2). Several of its conclusions rested on a few clusters. Thirteen
clusters were added to test those conclusions: eight first-priority ones (M3, M13, NGC 4372,
M107, M71, NGC 6362, NGC 2808, M2) and five second-priority ones (M92, NGC 6352, NGC 6144, M68,
NGC 6723). The analysis is identical, with no new tuning. Data, problems and deviations are in
[DATA.md](DATA.md) §16.

Where things are:
* `figures/survey_ext/` holds the same seven figures and the table for all 28 clusters
  (`survey_table.{csv,json}`). `figures/survey/` still holds the original 15-cluster version,
  unchanged.
* `figures/survey_ext/filling_check.{csv,json}` and `f_aniso_vs_filling_ext.png` contain the
  Roche-filling re-test (§8.3).
* `figures/gaia_qual_ext/` holds the star-level figures and `summary_table.csv` for all 28
  clusters; the per-cluster files are in `figures/gaia_qual/<NGC>_*`.

Reading guide for non-specialists:
* σ_R and σ_T are the spreads of the star motions on the sky towards/away from the centre
  (radial) and around it (tangential).
* σ_T/σ_R < 1 means the orbits are more radial (elongated), > 1 more circular ("tangential").
* t adds the cluster's mean rotation to σ_T, which is the fair measure of anisotropy in a
  rotating cluster (see the conventions at the top).
* v/σ is rotation speed over random speed.
* "Roche filling" r_h/r_J is the cluster's half-mass radius over the radius at which the
  Galaxy's tide strips stars: large values mean the cluster fills its "allowed" volume.

### 8.1 Sample and data (same columns as §1)

| Cluster | c = log(r_t/r_c), r_c/r_h | group | N Gaia (p>0.5, G<19) | N HST bright (F606W lim) | N LOS (members, non-binary) | R_gaia,min ′ (r_h) | HST R_max / r_h | Gaia×HST z-scale (N) |
|---|---|---|---|---|---|---|---|---|
| M92 (6341) | 2.59, 0.14 | concentrated | 2,348 | 17,993 (20.3) | 381 | 1.8 (2.1) | 2.9 | 2.0 (114) |
| NGC 2808 | 2.34, 0.30 | concentrated | 2,114 | 34,758 (20.7) | 1,427 | 2.3 (2.7) | 2.5 | – (15) |
| M2 (7089) | 2.19, 0.23 | concentrated | 1,476 | 21,265 (21.0) | 521 | 1.8 (2.0) | 2.1 | – (3) |
| M3 (5272) | 2.12, 0.29 | concentrated | 3,670 | 17,767 (20.7) | 711 | 1.7 (1.5) | 1.8 | – (16) |
| M13 (6205) | 1.87, 0.50 | concentrated | 5,591 | 24,715 (20.1) | 542 | 2.7 (1.7) | 1.4 | – (18) |
| M107 (6171) | 1.83, 0.20 | extended core | 1,595 | 1,951 (19.5) | 420 | 0.7 (0.5) | 1.2 | 1.3 (264) |
| M68 (4590) | 1.62, 0.42 | extended core | 1,248 | 1,836 (20.8) | 269 | 0.9 (0.6) | 1.4 | 1.6 (133) |
| M71 (6838) | 1.58, 0.32 | extended core | 3,586 | 1,165 (19.0) | 317 | 0.3 (0.1) | 0.8 | 1.4 (297) |
| NGC 6352 | 1.57, 0.26 | extended core | 2,173 | 3,097 (19.4) | 187 | 0.8 (0.4) | 1.1 | 1.3 (539) |
| NGC 6144 | 1.46, 0.27 | extended core | 509 | 352 (20.3) | 63 | 0.3 (0.2) | 1.2 | 1.3 (44) |
| NGC 6723 | 1.42, 0.41 | extended core | 1,883 | 7,348 (20.3) | 476 | 1.4 (0.9) | 1.4 | 1.9 (60) |
| NGC 4372 | 1.32, 0.62 | extended core | 3,667 | – (not in HACKS) | 270 | 0.4 (0.1) | – | – |
| NGC 6362 | 1.24, 0.57 | extended core | 3,086 | 4,329 (20.1) | 484 | 0.8 (0.4) | 0.9 | 1.5 (754) |

None of the new clusters has Harris's definite core-collapse flag (NGC 6723 has the uncertain "c:"
flag; DATA.md §16.3). The Gaia×HST error-scale test (z = 1.3–2.0 where ≥ 20 matches exist) repeats
§5: Gaia/HST PM errors are underestimated by ~1.3–2 in crowded regions.

### 8.2 Qualitative table (same notation as §2)

| Cluster | Inner (HST, < 0.5 / 0.5–1 r_h) | 1–3 r_h: σ_T/σ_R → t | 3–8 r_h: σ_T/σ_R → t | Radial anisotropy survives rotation? | Rotation: v_T/σ at ~r_h (R/r_h); LOS A [km/s]; i from LOS | ε (members) | Outer slope (King) | Centre: innermost fine bin (r_in″, r_infl″) | Main caveats |
|---|---|---|---|---|---|---|---|---|---|
| M92 | 1.00±0.02 / 0.98±0.01 | HST 0.983±0.012; Gaia 0.99±0.07 → 1.03±0.07 | 0.98±0.03 → 1.02±0.03 | – (isotropic) | 0.29±0.07 (2.6); A = 1.37±0.38; i ≈ 61° (49–68°) | 0.12±0.02 | −0.57±0.03 (−0.84) | 0.93±0.05 (2.5″, 1.7″) | Gaia only beyond 2.1 r_h; faint/bright 1.13 |
| NGC 2808 | 0.97±0.02 / **0.963±0.008** | HST only: **0.921±0.007** | 0.96±0.03 → 0.96±0.03 | **probably yes**, but untestable inside 2.7 r_h (HST has no ⟨v_T⟩) | 0.08±0.06 (3.2) on the sky, but **A = 3.3±0.3** (10σ): **nearly edge-on**, i ≈ 80° (72–86°) | 0.10±0.02 | −0.54±0.035 (−0.91) | 1.09±0.05 (3.1″, 1.8″) | Gaia only beyond 2.7 r_h; outer bins field-dominated; 1 PM-pattern annulus |
| M2 | 0.98±0.02 / 0.974±0.012 | HST 0.956±0.011; Gaia 0.92±0.05 → 1.02±0.05 | 0.98±0.05 → 1.05±0.05 | **no** (disappears with rotation) | **0.45±0.06** (2.0), v_T peak 3.7 km/s; A = 2.65±0.43; i ≈ 44° (37–50°) | 0.085±0.02 | −0.56±0.04 (−0.72) | 1.13±0.06 (4.9″, 1.9″) | 1,476 Gaia members; no shape rings; faint/bright 1.29 is errors |
| M3 | 1.00±0.02 / 0.979±0.012 | Gaia **0.84±0.04 → 0.91±0.04** (χ²_red 2.6) | 0.92±0.03 → 0.99±0.03 | partly: weak at 1–3 r_h (2.2σ, ≈1.4σ after χ² scaling); no at 3–8 r_h | **0.47±0.06** (1.9); A = 1.15±0.27; i ≈ 24° (18–31°) | 0.04±0.01 | −0.51±0.025 (−0.72) | 1.00±0.05 (4.0″, 2.7″) | non-standard RV file (DATA §16.2) |
| M13 | 0.98±0.01 / **0.965±0.008** | **0.874±0.021 → 0.876±0.021** | **0.910±0.021 → 0.914±0.021** | **yes** (6σ at 1–3 r_h, 4σ at 3–8 r_h); see edge-on note below | 0.05±0.06 on the sky; A = 1.6±0.4; i ≈ 70° (48–83°) | **0.13±0.01** | −0.52±0.02 (−0.69) | 1.00±0.05 (3.5″, 3.7″) | Gaia only beyond 1.65 r_h |
| M107 | 0.98±0.03 / 1.01±0.03 | 1.09±0.04 → 1.09±0.04 (2σ tangential) | – | – | 0.05±0.07; A = 0.37±0.25 | 0.09±0.02 | −0.57±0.11 (−0.55) | 0.96±0.06 (7.9″, 3.2″) | small cone (0.39°); 1,595 members |
| M68 | 0.98±0.04 / 0.97±0.04 | 0.92±0.07 → 0.93±0.07 | 0.88±0.10 → 0.88±0.10 | weak (1σ each) | 0.06±0.07; A = 0.35±0.26 | 0.16±0.03 | −0.33±0.09 (−0.69) | 1.07±0.06 (10.8″, 3.4″) | 1,248 members; noisy |
| M71 | 1.01±0.03 / 1.01±0.04 | ≈1: 1.02±0.03 | (1.16±0.11, not trusted) | – | 0.07±0.07; A = 0.31±0.19 | 0.085±0.016 | (−0.74±0.11) (−0.67) | 1.02±0.06 (18″, 6.2″) | **b = −4.6°: field dominates beyond 3 r_h** (member fraction < 7%) |
| NGC 6352 | 1.02±0.03 / 1.00±0.03 | ≈1: 1.03±0.05 | ≈1 (±0.16) | – | 0.04±0.07; A = 0.2±0.4 | 0.01±0.01 | −0.23±0.19 (−0.61) | 1.05±0.06 (10″, 4.2″) | member parallax 18% above 1/D; 187 LOS stars |
| NGC 6144 | – / 0.94±0.04 (one HST bin) | – | – | – | 0.01±0.05; A = 1.0±0.7 | 0.02±0.03 | – | – | 509 Gaia members, 63 LOS: too few |
| NGC 6723 | 1.00±0.02 / 0.97±0.02 | 1.08±0.04 → 1.08±0.04 (2σ tangential) | – | – | 0.03±0.07; A = 0.85±0.30 | 0.045±0.015 | −0.47±0.14 (−0.58) | 0.97±0.06 (5.1″, 3.0″) | small cone (0.29°) |
| NGC 4372 | – (no HST); Gaia 0.97±0.05 / 1.00±0.04 | 0.958±0.024 → 0.993±0.025 | 1.03±0.08 → 1.08±0.08 | no (rotation explains the 1.8σ dip) | 0.20±0.06 (1.0); A = 0.88±0.37; i ≈ 64° (55–70°) | 0.05±0.01 | −0.61±0.10 (−0.61) | – | not in HACKS; E(B−V) = 0.39 field |
| NGC 6362 | 1.02±0.02 / 1.02±0.02 | ≈1: 1.00±0.03 → 1.01±0.03 | 1.08±0.13 → 1.18±0.14 | – | 0.21±0.07 (0.9); A = 0.24±0.23 | 0.05±0.01 | −0.78±0.12 (−0.69) | 1.07±0.06 (9.5″, 5.0″) | r_t/r_h ≈ 10, few outer members |

**Edge-on rotators (new case).** In NGC 2808 and M13 the rotation axis lies almost in the plane
of the sky. Their rotation is therefore seen mainly along the line of sight (LOS amplitude 3.3
and 1.6 km/s), and barely as a mean tangential proper motion. t cannot "add back" this rotation.

The radial signal is still unlikely to come from rotation. For a rotation axis in the sky
plane, the rotation velocity projected on the sky is purely tangential on the minor axis but
only partly radial on the major axis. Unresolved rotation therefore inflates σ_T more than
σ_R and pushes σ_T/σ_R *up*, not down. This is a simple geometric argument, not a model
calculation. So the radial anisotropy of M13 (and of NGC 2808 at 1–3 r_h) is, if anything,
underestimated.

### 8.3 Do the new clusters change the conclusions?

Numbers are ±1σ. "Confirms" means that the new clusters show the same thing; "weakens" means
that they show counterexamples.

**§3 recurring features**

1. **Isotropic centres: confirmed (13/13 measurable).** HST σ_T/σ_R inside 0.5 r_h is
   0.97–1.02 in every new cluster. The most deviant is M13 at 0.982±0.010 (1.8σ).
2. **Rotation is common in massive clusters: confirmed. Rotation ↔ flattening: confirmed
   with one clear and one unclear exception.**
   - M2 and M3 rotate as strongly on the sky as M5 (v/σ ≈ 0.45–0.47 at ~2 r_h). NGC 2808 and
     M13 rotate as strongly along the line of sight.
   - The flattened new clusters are the rotators: M92 0.12, M13 0.13, NGC 2808 0.10, M2 0.085.
     The non-rotators are rounder (NGC 6352 0.01, NGC 6144 0.02, NGC 6723 0.045, NGC 6362 0.05).
   - M3 is round (0.04) despite v/σ = 0.47, but its rotation axis is close to the line of sight
     (i ≈ 24°), where a flattened body looks round. That fits.
   - M68 (ε = 0.16±0.03, no rotation) is an unexplained exception (1,248 members; possibly
     residual field structure).
   - Star-level alignment check (GAIA_QUALITATIVE F7): M13's elongation (PA 121°, 2.6σ) lies
     20° from its kinematic major axis (101°). M92's (38°, 1.9σ) lies 21° from it (59°), and NGC
     2808's (23°, 1σ) lies 26° from it (49°). The same direction as in 47 Tuc, ω Cen, M5 and M22,
     but each new case is below 3σ.
3. **"Apparent radial anisotropy beyond r_h is largely rotation": confirmed for M2, M3 and
   NGC 4372, but the fast rotators do not all become tangential.**
   - In M2, M3 (at 3–8 r_h) and NGC 4372, σ_T/σ_R < 1 disappears once ⟨v_T⟩ is added
     (t = 1.02–1.05, 0.99, 0.99).
   - Unlike 47 Tuc and M5 (t = 1.13–1.16), M2 and M3 end up **isotropic, not tangential**. So
     among the seven on-sky fast rotators (v/σ ≥ 0.3), 2 are tangential, ω Cen is tangential
     only beyond 3 r_h, and M22, M15, M2 and M3 are isotropic within ≈ 2σ. "Rotation brings tangential energy"
     (§4 item 2, POPULATION §4) holds for some rotators only.
   - The list of slow rotators with surviving radial anisotropy grows from three to five. M13
     is the clearest new case (t = 0.876±0.021 and 0.914±0.021: 6σ and 4σ, i.e.
     β ≈ 0.16–0.23, like NGC 3201). NGC 2808 is the second (HST 0.921±0.007 at 1–3 r_h; Gaia
     t = 0.96±0.03 at 3–8 r_h). M68 is marginal (0.93/0.88, ~1σ each). The mild size of the
     signal (β ≈ 0.1–0.2) is confirmed.
4. **σ ∝ R^−1/2 outer profile: mostly confirmed, with exceptions at low concentration.**
   - 8 of 12 measurable new clusters have outer log-slopes of −0.47 to −0.61, inside the
     original −0.40 to −0.58 range or just beyond it.
   - In the concentrated ones (M92, NGC 2808, M2, M3, M13) the slope is again much flatter
     than the c-matched King (−0.69 to −0.91).
   - For the low-concentration clusters the King reference itself is shallow (−0.55 to −0.69),
     and M107, NGC 4372 and NGC 6723 agree with it. NGC 6362 (−0.78±0.12) and M71 (−0.74±0.11,
     contaminated) are even slightly steeper than King.
   - NGC 6352 (−0.23±0.19) and M68 (−0.33±0.09) are flatter than Keplerian, but noisy.
   - So "flatter than King" is a property of the *concentrated* clusters. In extended-core
     clusters the King shape at fixed c is already adequate within the errors. This is a
     refinement, not a contradiction: the original sample had only four extended-core clusters.
5. **Mild mass segregation in σ: confirmed.** HST faint/bright σ ratios are 1.048±0.007 (M13),
   1.05±0.03 (M107), 1.063±0.006 (NGC 2808), 1.08±0.02 (NGC 6352), 1.13±0.01 (M92) and 1.16±0.04
   (M71). M2's 1.29 is error-dominated (faint F606W > 21), like M30's 1.20 before.

**Marginal features (§3 items 6–8)**

6. **Tangential anisotropy without rotation** is seen again, at ~2σ:
   - M107: t = 1.09±0.04 at 1–3 r_h;
   - NGC 6723: 1.08±0.04;
   - NGC 6362 (1.18±0.14) and M71 (1.16±0.11) at 3–8 r_h, where the data are poor.
   As before these are low-concentration, Roche-filling clusters, several in the bulge
   direction.
7. **HST dip at 0.5–1 r_h in rotators: confirmed.** It appears in NGC 2808 (0.963±0.008),
   M13 (0.965±0.008), M2 (0.974±0.012) and M3 (0.979±0.012), all rotators. It is absent in
   the non-rotators (1.00–1.02).
8. **Central σ: confirmed: no rise.**
   - Innermost fine HST bin / outer fine bins = 0.93–1.13 in the 11 new clusters with HST.
   - The innermost bins are 2.5–18″. They reach inside r_infl (0.5% BH) only in M13
     (3.5″ vs 3.7″).
   - M2's 1.13±0.06 (2σ, at 4.9″) is the highest value. It needs nothing more than King
     (King ratio 1.0–1.1).

**The Roche-filling hint (POPULATION.md §4): confirmed and strengthened.**

The test: among slow rotators, compare the mean t (1–3 and 3–8 r_h) with the Roche filling at
pericentre, r_h,m/r_J(peri), using `scripts/survey_ext_filling.py`, the same definitions as
`population_context.py`, and r_J from `figures/population/population_table.csv`.

| slow rotators (on-sky v/σ < 0.3) | Spearman ρ(r_h/r_J, mean t) | p | N |
|---|---|---|---|
| original 15 (reproduces POPULATION.md) | +0.79 | 0.006 | 10 |
| **new clusters alone** (independent test) | **+0.65** | **0.04** | 10 |
| all 28 | **+0.68** | **0.001** | 20 |
| all, also requiring LOS A/σ₀ < 0.3 (excludes M92) | +0.68 | 0.002 | 19 |

The new slow rotators sort as predicted:
* The underfilling ones (r_h/r_J ≈ 0.09–0.11) are radial: M68 (t = 0.90) and NGC 2808 (0.94).
* The filling ones (0.15–0.24) are isotropic or tangential: NGC 6723 1.08, NGC 6352 1.03,
  NGC 4372 1.04, NGC 6362 1.09, M107 1.09.
* The exceptions are at intermediate filling (r_h/r_J = 0.14): M13 is radial (0.90) and M71
  tangential (1.09) at the same filling.

With r_t (Baumgardt) instead of r_J(peri) the correlation is also significant
(ρ = +0.61, p = 0.004, N = 20). Dynamical age still does not predict the sign (ρ = +0.17,
p = 0.47). Caveats:
* t for M71, NGC 6362 and NGC 6723 rests on poor or single-range data.
* M13 and NGC 2808 are edge-on rotators (§8.2), so "slow" refers only to on-sky rotation.
* The flat-V_c r_J is crude.

So this is still a hint, but now one that has survived an independent sample.

**GAIA_QUALITATIVE findings on the new clusters** (`figures/gaia_qual_ext/`)

* **F1, flat-topped radial velocities: confirmed** in all 10 new clusters with a shape ring.
  κ(v_R) is −0.06 to −0.59. Examples: M3 −0.06±0.18 / −0.59±0.13, M13 −0.27±0.11 / −0.48±0.07,
  M107 −0.43±0.19, NGC 6352 −0.54±0.17, NGC 2808 −0.22±0.13. The only positive value is
  NGC 6362 (+0.15±0.17, one ring, 1σ). No peaked radial velocities anywhere.
* **F2, κ_T − κ_R as an independent anisotropy test: confirmed by M13.** Its outer rings give
  κ_T − κ_R = +0.71±0.15. That is the radial (Michie-like) direction, at the same radii where
  t = 0.91, as in NGC 3201 and NGC 6752. The rotator M3 has +0.57±0.35 (inner). No new M4-like
  strongly flat-topped v_T: M107 (κ_T = −0.46±0.16, one ring) points in the tangential direction
  but at 1σ.
* **F3, skewed rotation (h₃ of v_T): neither confirmed nor contradicted.**
  - M3, the best new on-sky rotator, gives h₃·sign⟨v_T⟩ = −0.11±0.06 in its outer rings
    (right sign, 2σ) and −0.00±0.04 inside.
  - M2 has too few stars for shape rings.
  - M92's −0.15±0.04 is not usable, because its v_R null test fails (h₃(v_R) = +0.10±0.03).
    The same holds for NGC 2808 (−0.075±0.033 with null −0.058±0.032).
  - The skewness result still rests on 47 Tuc and ω Cen.
* **F4, fewer fast stars than a Gaussian but a few % potential escapers: confirmed.**
  - Field-subtracted stars above the Jacobi energy are below the Gaussian prediction in all 12
    new clusters with a tail measurement. Examples: M13 31 vs 90, NGC 2808 25 vs 156, M71 58
    vs 160, NGC 4372 54 vs 159.
  - In the outermost ring inside 0.6 r_t, 1.1–7.3% of members are above the critical energy.
    By cluster: M2 1.1%, NGC 2808 1.4%, M92 1.5%, NGC 6723 1.9%, M13 2.3%, NGC 4372 2.6%,
    M107 3.0%, M68 3.5%, M3 3.7%, M71 3.7%, NGC 6362 4.1%, NGC 6352 7.3%. This is within the
    original 0.3–10% range. The massive, underfilling clusters are again at the low end.
* **F9, outskirts density: the steep fall is confirmed; the envelope is marginal again.**
  - Between 0.5 and 0.8 r_t, 7 of 9 normalisable new clusters have far fewer members than
    King with the catalogue r_t: M3 49±7 vs 216, M13 13±4 vs 169, NGC 4372 11±5 vs 154, M92
    27±5 vs 121, M71 33±10 vs 113, M2 14±4 vs 59, M107 10±4 vs 50.
  - NGC 2808 (110±28 vs 100) and M68 (31±6 vs 31) follow King, like NGC 3201, M5 and NGC 362
    before.
  - Envelopes beyond 0.8 r_t: M92 7.6±2.9 vs 0.1 King, M2 11.6±3.6 vs 6.4, and M71 17±9 vs 0.5
    (a contaminated field). All are ≤ 2.6σ, and the new cones reach only 1.1 r_t.
* **F6, no velocity-ellipsoid tilt: confirmed** (|ρ| ≤ 0.07 in every new cluster, all < 2σ).

### 8.4 Bottom line for the modelling

The extended sample confirms every robust conclusion of §3–4:
* isotropic centres;
* rotation must be in the model for the massive clusters, and it comes with flattening;
* mild radial anisotropy (β ≲ 0.2) survives in some slow rotators;
* mild mass segregation;
* no central σ rise;
* flat-topped velocity distributions with a few % potential escapers;
* density falling faster than King at 0.5–0.8 r_J.

It changes three emphases:
1. Fast rotation does **not** always come with tangential anisotropy (M2 and M3 are isotropic
   once rotation is included). The rotating family must allow both cases.
2. "Outer σ flatter than King" is a property of the concentrated clusters, not of all of them.
3. The anisotropy–Roche-filling link among slow rotators has now been reproduced on an
   independent set of 10 clusters (ρ = +0.65, p = 0.04; +0.68, p = 0.001 for all 20). This makes
   tidal filling the best current predictor of the sign of β outside r_h.

Two clusters that were edge-on rotators (NGC 2808, M13) show that the inclination must be a
free parameter in rotating models, since on-sky v_T alone can miss strong rotation.
