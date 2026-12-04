# PLAN — Anisotropic DF models of globular clusters vs Gaia DR4 (+ HST + MUSE)

This document is the plan and the progress log. The theory and derivations behind every
choice are in [theory/THEORY.md](theory/THEORY.md). Section numbers like "THEORY §7" point there.

## Goal

Build anisotropic distribution-function (DF) models f(E, L) and later f(E, L, L_z) of
Galactic globular clusters (GCs), with self-consistent potentials. Predict their surface
density, line-of-sight velocity distributions (LOSVDs) and proper-motion distributions,
and fit them star by star to Gaia DR4, HST and MUSE kinematics. Science questions: the
anisotropy profile β(r) of GCs, which DF families describe it, how much dark matter a GC
can hold, and whether anisotropy can mimic a central IMBH.

## Decisions taken (2026-12-04)

| # | Decision | Reason |
|---|---|---|
| D1 | Main model families: (B) "β(E) Cuddeford–Louis" f₁(E)[1+L²/L_a²(E)]^(−β∞(E)) and (C) circularity model [1+h(c)]f₁(E). | The naive L^(−2β(E)) form forces a central cusp (THEORY §7.3). (B) keeps the energy-dependence idea correctly. (C) is Binney's recommended scheme. |
| D2 | Keep the naive L^(−2β(E)) model only as a diagnostic. | It shows the failure numerically. |
| D3 | Baselines: King (isotropic), Michie/LIMEPY, Osipkov–Merritt. | They are standard and give an external cross-check. |
| D4 | Build both model routes: Mode I (inversion from ρ) and Mode II (forward from f₁). | Mode I is for validation and dark-matter positivity tests; Mode II gives natural tidal truncation. |
| D5 | Rotation: build both non-rotating and rotating (odd-in-L_z) versions with equal priority, then compare stability and fit quality. | User decision. The odd-L_z part leaves ρ and Φ unchanged (THEORY §10). |
| D6 | Data: Gaia DR4 + HST proper motions + MUSE LOS velocities from the start. | They cover different regions of the cluster (THEORY §13). |
| D7 | First clusters: 47 Tuc (NGC 104) and NGC 6752. | Nearby, rich, well studied, less complex than ω Cen. |
| D8 | Start with single-mass models; multi-mass later. | Keeps it simple first. |
| D9 | Look at the data early, alongside building the model infrastructure. | Check intuitions (β(r) shape, rotation, outskirts) before fitting. |
| D10 | Dark matter content is an explicit science question (stars as tracer in Φ_* + Φ_DM). | Raised in Binney's discussion (THEORY §11). |

## Phases

### Phase 0 — Environment and literature baselines
- [x] Project virtual environment `.venv` (Python 3.13) with numpy, scipy, matplotlib,
      pandas, emcee, dynesty, limepy, h5py (`requirements.txt`). **astropy is installed but
      blocked by Windows Smart App Control** (its compiled extensions fail to load), so we
      avoid astropy/astroquery/pyvo. Gaia queries use plain HTTP TAP (`scripts/gaia_tap.py`),
      and coordinate transforms are written with numpy.
- [ ] `agama` (C++ build; may be difficult on Windows). It is optional: we write our own engine anyway.
- [x] Collect reference parameters: Baumgardt GC database (`data/raw/baumgardt/`).
- [ ] Vasiliev & Baumgardt 2021 EDR3 member catalogues (Zenodo 4891252), for comparison.

### Phase D — Data exploration (runs in parallel with Phases 1–2)
- [x] D.1 Gaia DR4 cone searches (`scripts/fetch_gaia_dr4.py`): NGC 6752 180,964 sources
      with PMs (r < 1.2°), 47 Tuc 1,189,885 (r < 2.0°, many SMC background stars), and 47 Tuc
      DR4 crowded-field reduction (`crowded_field_source`, 332,016 sources in the core
      region). All row counts were checked against server-side COUNT(*).
- [x] D.2 Quality cuts and membership (PM + parallax mixture model + CMD).
- [x] D.3 HST HACKS PM catalogues (Libralato+2022) for both clusters (`data/raw/hst_hacks/`).
      Baumgardt per-star LOS-velocity compilations (`data/raw/baumgardt/ngc104.txt`,
      `ngc6752.txt`). **Per-star MUSE velocities (Kamann+2018) are not public**; only binned
      profiles are. Our LOS data are therefore Baumgardt's compilation plus Gaia DR4 RVs.
      We could ask the MUSE team for per-star data later.
- [x] D.2, D.4, D.5 done (separate agent). Pipeline: `scripts/run_phase_d.py`. Write-up: `docs/DATA.md`.
      Figures: `figures/data/<cluster>/`. Processed catalogues: `data/interim/`.
- [x] D.4 Exploratory plots: sky map, vector-point diagram, CMD, binned σ_los(R),
      σ_pm,R(R), σ_pm,T(R), empirical β proxy σ_pm,T/σ_pm,R, rotation signal, outskirts.
- [x] D.5 Write down what the data suggest and compare with expectations.

### Phase 1 — Model engine, validated against Binney
- [x] Radial grid, Poisson solver, ρ/Φ/M interpolation, L_c(E), T_r(E, L) (`gcdf/potential.py`).
- [x] Intrinsic moments ρ, σ_r, σ_t, β(r) (`gcdf/moments.py`); projections T.4–T.7 (`gcdf/project.py`).
- [ ] LOSVD and proper-motion distributions (T.8).
- [x] Eddington inversion and general Volterra inversion for any h(E,L) (`gcdf/inversion.py`).
- [x] Tests: Hernquist β=½ (3.41) and β=−½ (3.43, corrected); Fig 3.7; Cuddeford–Louis
      Plummer Fig 3.11; isotropic-limit normalisation of (T.16). 22/22 pass.
- [ ] Still to add: Fig 3.8 (dP/dE), Osipkov–Merritt β(r) = r²/(r²+r_a²) (done in F4), Michie vs LIMEPY (done in F13),
      T_r and L_c checks (isochrone, which has analytic T_r), LOSVD.

### Phase 2 — Model families
- [x] Naive β(E) model (diagnostic): cusp demonstrated (`figures/families/naive_betaE_cusp.png`).
- [x] β(E)-Cuddeford–Louis, Modes I and II (`gcdf/df.py`, `gcdf/selfconsistent.py`).
- [x] Circularity h(c) with A(ε), Mode II with potential iteration (converges in 3–4 steps).
- [x] Baselines: King/Wilson/Woolley (lowered isothermal), Michie, Osipkov–Merritt.
- [x] Rotating versions: odd part κ tanh(L_z/L₀), valid on top of any family (`gcdf/rotation.py`).
- [x] Positivity, central isotropy, radial-orbit-instability ξ, Jeans-equation checks.
- [x] DF sampler for mock catalogues and LOSVDs (`gcdf/sample.py`); dark matter in Mode II.
- [ ] Speed: Mode II models take ~1 s (h(c) a few s after vectorising T_r). Fitting needs
      ~1e4–1e5 models, so we need precomputed grids or emulators (Phase 3).
- [x] Michie critical r_a vs Binney Fig 3.10 (≈25% different): **resolved against LIMEPY**
      (2026-12-04). LIMEPY installed from github.com/mgieles/limepy (the PyPI `limepy` is an
      unrelated project). It needs two SciPy 1.18 fixes, applied at runtime by
      `gcdf/compat.limepy_model` (nsteps cast to int; extra argument to the dopri5 solout
      callback dropped). Ours and LIMEPY agree: critical r_a = 4.780 r₀ (4.045b) at W₀=7 and
      15.87 r₀ at W₀=9; r_t at r_a = 10, 6.5, 5.5 r₀ (W₀=7) and 25 r₀ (W₀=9) identical to 5
      digits. The Fig 3.10 mismatch is therefore in the figure's labelling, not our code.
      Test F13 in `tests/validate_families.py`.

### Phase 3 — Fitting
- [ ] Per-star likelihood (THEORY §12), Gaussian first pass then full DF.
- [ ] Mock-data recovery tests.
- [ ] Fits to 47 Tuc and NGC 6752.

### Phase 4 — Science
- [ ] Compare families (evidence / cross-validation), β(r) profiles.
- [ ] Dark matter upper limits.
- [ ] Anisotropy vs IMBH.

## Progress log

- **2026-12-04** — Read Binney excerpt §3.2–3.3. Wrote initial plan. Found that the naive
  L^(−2β(E)) DF forces a central cusp, and proposed the β(E)-Cuddeford–Louis fix (THEORY §7).
  Confirmed Gaia DR4 was released 2026-12-02 (66 months of data, epoch J2017.5, RVs to
  G_RVS≈16, epoch RVs and epoch astrometry). Created `.venv`. Started THEORY.md and this
  file. Noted a possible factor-2 normalisation difference in the text's eq (3.61b) (THEORY §7.4).
- **2026-12-04 (cont.)** — The folder became a git repo. The user moved THEORY.md and the
  Binney PDF into `theory/`. Added `.gitignore` (`.venv/`, `data/raw/`, `data/interim/`) and
  `requirements.txt`.
- **Gaia TAP truncation.** The first downloads returned exactly 50,000 rows: the DR4 TAP
  service caps results at a default MAXREC without any error. Fixed by sending MAXREC
  explicitly and checking every download against a COUNT(*) query.
- **Model engine (Phase 1).** `gcdf/` package written: potential, df, moments, project,
  inversion. Validation script `tests/validate_binney.py` (results in `figures/validation/`).
  Findings:
  * Moments of analytic DFs (Hernquist, Plummer; isotropic, β = ±½) reproduce ρ to ~1e-12,
    and the isotropic Jeans σ_r² to ~2e-3.
  * Binney Fig 3.7 (σ_los of Hernquist models for β = ½, 0, −½) is reproduced to <0.5%
    at R = 0.01a.
  * **Binney eq (3.43) as printed is wrong.** It misses the Hernquist density by up to 92%.
    Our derivation gives f₁ = (−Φ̃)³(5 + 5Φ̃ + **1.5**Φ̃²)/(π³(1+Φ̃)⁴) (THEORY §6), which
    reproduces ρ to 4e-12. So the coefficient 3Φ̃² in the text should be 1.5Φ̃² (= 3/2).
    Eq (3.41) for β = ½ is correct.
  * **Normalisation of (3.61b).** Our kernel 4π√(2(E−Φ))·(…) reproduces analytic ergodic
    DFs exactly, so the text's 2^{3/2}π prefactor is low by a factor 2 (THEORY §7.4).
  * **Binney's marching scheme (3.62) is unstable** with piecewise-constant g when the
    kernel vanishes on the diagonal (β ≤ 0; errors of 1e3–1e8). It works for β = ½. We
    replaced it with: f₁ = f_Eddington × g(s), g a sum of hat functions in the logit energy
    coordinate s = ln[ε/(ε_max−ε)], solved by over-collocated, relative-weighted least
    squares with a tiny smoothness penalty. Hernquist f₁ is now recovered to 1.4e-4 (β=0),
    0.6% (β=−½), 1.5% (β=½, worst point at the cusp edge). Along the way we fixed two
    numerical traps: (i) collocation points whose density comes mostly from energies off
    the grid, and (ii) a global cubic spline ringing when differentiating near a cusp.
  * **Binney Fig 3.11 plots β′ = β/(2−β), not the standard β.** This follows from its
    caption's definition. Once converted, our Cuddeford–Louis Plummer models match it
    exactly (0.531 vs 0.53, −0.322 vs −0.32 at r = 10b). In standard β the models reach
    +0.69 / −0.95 at 10b and tend to β = α, consistent with (3.55) (THEORY §7.3a).
  * Small negative f₁ for tangential Cuddeford–Louis (α = −1) appears only in the extreme
    outer tail (ε < 2e-5 ε_max), where the density is negligible. Treated as a grid-edge
    artefact for now; the positivity checks in Phase 2 will revisit it.
  * Validation status: **22/22 pass** (`figures/validation/results.txt`).
- **Model families (Phase 2).** All families built and validated (`tests/validate_families.py`,
  figures in `figures/families/`): King concentrations c(W₀) match King (1966) to <0.3%.
  Michie models match Binney Fig 3.9 for W₀ ≤ 7 (r_t to 4%, B_max to 4%). Osipkov–Merritt
  β(r) is exact to 1e-5. Every family is centrally isotropic, positive, and satisfies
  the Jeans equation to median ~3e-4. The gallery (W₀ = 7) shows the families separate
  most clearly in the projected σ_pm,T/σ_pm,R outside r_h (radial 0.7–0.9, tangential
  1.1–1.25), and in the LOSVD kurtosis at 3–6 r_h (−0.1 radial vs −0.7 tangential).
  Findings and decisions:
  * The naive β(E) cusp is real, but its asymptotic slope is reached only logarithmically
    slowly (THEORY §7.3). The test now checks for the qualitative failure.
  * **Rotation:** an odd part depending on L_z/L gives a discontinuous rotation field at
    the centre. We switched the default to κ tanh(L_z/L₀) (THEORY §10.2).
  * Vectorised T_r (validated against the isochrone, 1e-10). The h(c) table now takes 0.04 s.
  * Shared log-panelled η quadrature (`gcdf/quad.py`) for narrow radial cones.
- **Data exploration (Phase D) finished.** Full details are in `docs/DATA.md`. Key points:
  * Members: NGC 6752 has 14,064 Gaia members, 1,729 with LOS velocities and 12,082 in HST;
    47 Tuc has 37,055 Gaia, 4,702 LOS and 35,434 HST. Gaia RVs agree with Baumgardt's compilation to <0.1 km/s.
  * The DR4 `unreliable_astrometry` flag removes almost everything in the cores: there is
    no usable Gaia inside ~1.5′ (NGC 6752) or ~3′ (47 Tuc), so HST covers the centres.
  * The DR4 crowded-field table is **not useful** (PM errors 10× worse than gaia_source
    outside the core, and a magnitude-dependent PM zero point of up to 0.5 mas/yr).
  * Anisotropy proxy σ_pm,T/σ_pm,R: about 1 in both cores (HST). NGC 6752 is ~0.92 at
    3–8 r_h. 47 Tuc dips to ~0.88–0.93 at 1–3 r_h and recovers toward 0.95–1.05 further
    out. That is mild radial bias (β ≈ 0.2–0.3) at intermediate radii, moving back toward
    isotropy in the outskirts, which is the shape the β(E)-CL (α_out < α_mid) and h(c)
    families can produce and Michie/Osipkov–Merritt cannot.
  * 47 Tuc rotates strongly: on-sky v_T up to 6.4 km/s, LOS amplitude 3.4 km/s, axis PA ≈ 137°,
    roughly 35° from the line of sight. NGC 6752 shows ~0.9 km/s on-sky rotation, which is
    at the level of possible systematics.
  * **Flag (my review):** for 47 Tuc at 3.5–8′, DR4 σ_pm,R is ~0.5 km/s above VB21's
    EDR3 values while σ_pm,T agrees, and this drives the deepest part of the anisotropy
    dip. It could be a real DR4 improvement or a radially aligned crowding/scan systematic.
    Test it by comparing EDR3 and DR4 for the same stars, splitting by magnitude and by
    local density, before interpreting β there.
  * Nuisance terms recommended for fitting: a per-dataset error scale (Gaia–HST overlap
    suggests errors are underestimated by ~1.5 inside 3′), a Gaia floor of ~0.01 mas/yr,
    a free systemic v_los, and a distance prior. Don't use member parallaxes (biased by
    +0.01 mas). Take Σ(R) from a photometric profile.

### 2026-12-04 — LIMEPY cross-check; central black holes
* LIMEPY now runs (see Phase 2 entry). Our Michie/King Mode II solver matches it exactly,
  closing the Fig 3.10 open item.
* Question raised: shouldn't a central (IM)BH make σ rise toward the centre? Yes, but only
  inside r_infl = GM_BH/σ². For 47 Tuc (σ₀ ≈ 12.7 km/s, 4.5 kpc) a 2300 M☉ BH gives
  r_infl ≈ 0.06 pc ≈ 3″, and for NGC 6752 (σ₀ ≈ 8 km/s) a ~1000 M☉ BH gives ≈ 3″. The
  innermost HST bins are at 8″ (47 Tuc, 23 stars) and 6″ (NGC 6752), and projection dilutes
  the rise further, so the flat inner profile (isothermal core) is expected either way.
  Plan: treat M_BH as a central point mass in Poisson (alongside the DM term, THEORY §11),
  constrained mainly by the HST central bins; expect an upper limit. The slight central dip
  in NGC 6752 HST σ (0.39 vs 0.43 mas/yr at 6″ vs 18″) may be mass segregation, which would
  argue for multi-mass models later (LIMEPY supports these).
* EDR3 vs DR4 comparison for 47 Tuc started (same stars; tests the 3.5–8′ σ_R excess).


### 2026-12-04 — EDR3 vs DR4 test of the 47 Tuc σ_R excess (resolves the Phase D flag)
* New: `scripts/fetch_gaia_dr3.py` (DR3 cone of 16.5′ plus the `gaiadr4.dr3_neighbourhood`
  association) and `scripts/compare_edr3_dr4.py`. Details are in `docs/DATA.md` §15.
  Figures: `figures/data/NGC104/edr3_vs_dr4_{profiles,diffs}.png`.
* 27,007 DR4 `pass_kin` stars have a unique DR3 match and pass DR3 cuts (`ruwe` < 1.4 etc.).
  99.7% keep the same `source_id`, and a positional match at ≤ 0.1″ agrees.
* **The dip is real, not a DR4 systematic.** For the same stars DR3 gives
  σ_T/σ_R = 0.920 ± 0.010 at 3.5–8′, against 0.901 ± 0.009 for DR4. DR4 σ_R and σ_T are both
  *lower* than DR3's, by 0.36 and 0.47 km/s. Per-star DR4 − DR3 differences have the same
  normalised scatter in R and T at every R, G and density, so there is no radial-only
  noise. σ_T/σ_R shows no trend with G.
* The "σ_R above VB21" offset also appears in DR3. It is a reference mismatch: VB21 is a
  1D R/T average with inflated EDR3 errors.
* DR3 errors are underestimated by ~1.3–1.4 at 3.5–8′. Inflating them reproduces the DR4
  dispersions. DR4 errors look right to ~10% outside ~9′ but are probably underestimated
  inside ~6′, so keep a free Gaia error scale there.
* Remaining caveat: DR3 ⊂ DR4 in data, so a systematic shared by both pipelines is not
  excluded. Within 16′ the ratio stays ≈ 0.91–0.92 in both releases.

### 2026-12-04 — Central black hole variant (Phase 2)
* Implemented (THEORY §11.3, T.23–T.24): ψ = ψ_* + GM_•/r with Poisson for ψ_* only
  (W₀ = depth of the cluster's own potential); f₁ → Bahcall–Wolf f ∝ ε^{1/4} for ε > W₀.
  `solve_mode2(..., M_bh=)` and `solve_mode2_bh(..., mu_bh)` in `gcdf/selfconsistent.py`;
  `f1_bh_cusp` in `gcdf/df.py`. Works with every anisotropy family and with rotation/sampler.
* Numerical fixes this needed: velocity integrals are split at the DF kink v_b (`gcdf/quad.v_rule`;
  without it the Jeans residual was ~10%); the h(c) T_r table is now uniform in ln ε and
  repairs unresolved rows deep in the Kepler well (ratio → 1 there).
* Validation F14 (all pass): King limit as μ → 0; μ fixed point; ρ slope 7/4 (to 1e-3);
  σ_r² r/M_• → 4/11 (to 5e-4); Jeans with BH (median 8e-4); central isotropy, positivity and
  Jeans for Michie, β(E)-CL and h(c) with a BH; σ_los ∝ R^-½ deep inside; sampler N(<r_infl).
  Families suite: 92/94 before the two test fixes below; Binney suite 22/22 after the
  quadrature change.
* Findings: (1) the projected boost is small: σ_los/σ_los(no BH) = 1.13 at 0.1 r_infl and
  1.006 at 0.3 r_infl for μ = 1%, so BH constraints need data well inside r_infl.
  (2) At fixed W₀, μ is bounded (~2.5% for W₀=7, ~1.1% for W₀=9); fitting grids must
  respect this (THEORY §11.3). Figure: `figures/families/black_hole.png`
  (`scripts/plot_black_hole.py`).
* Started the 15-cluster qualitative survey (agent): docs/SURVEY.md, figures/survey/.

### 2026-12-04 — Items 1 & 2: rotation–dispersion consistency, observable layer
* Finding that triggered this: in 47 Tuc sigma_T/sigma_R ~ 0.90 *about the rotating mean*, but
  sqrt(sigma_T^2 + <v_T>^2)/sigma_R ~ 1.10-1.20 (total tangential motion exceeds radial). NGC 6752
  (no rotation) unaffected. The kappa-tanh family cannot raise the total ratio above 1.
* Built `gcdf/observe.py` (THEORY §12.1): predicts exactly what the pipeline measures (annulus
  dispersions about the annulus mean, LOS profile, LOS sinusoid amplitude), physical scaling
  (r0 [arcmin], v0 [km/s], d [kpc]; PM vs LOS gives a kinematic distance), `load_profiles`,
  binned chi^2 with 2% floor, `fit_scales`.
* New families (THEORY §10.3-10.4): rigid rotator f_King(eps + omega Lz) (closed-form even part
  T.26) and differential rotator f_King(eps + omega Lz/(1+(Lz/L1)^2)) (Varri & Bertin 2012;
  tabulated even part). Both are flattened: kinematics now computed from the full
  f(E, L, Lz) in the spherical potential (monopole approximation, `gcdf/axisym.py`, T.29).
  Using spherical even-part moments with the full streaming was wrong (negative dispersions).
* Validation `tests/validate_observe.py`: 20/20 (closed forms, brute-force 3-D integrals,
  Monte Carlo of annulus measurements at 35 deg inclination, scale recovery, axisym = spherical
  where both exact).
* 47 Tuc qualitative scan (`scripts/rotation_anisotropy_check.py`, coarse grid, 7 binned datasets,
  108 points; data/interim/NGC104_rotation_families.csv, figures/observe/NGC104_rotation_families.png):
  - Best chi2 ~ 1000/108 for both King+tanh and differential+CL-radial: no family fits yet.
  - Differential rotation reproduces the shape of the rotation curve (Gaia <v_T> chi2 123 vs
    642 for tanh) and gives ellipticity ~0.13 at r_h (observed ~0.09), but its outskirts become
    too radial about the mean.
  - No model reaches the observed total ratio ~1.13 flat over 3.6-20'; models peak at ~1.07.
    Data sigma_T about the mean stays high out to 40' (ratio -> 1), models fall to ~0.7.
  - Every family pulls the distance to ~4.07 kpc vs the prior 4.52 +- 0.09: a PM-vs-LOS scale
    tension of ~10%. Suspected cause: tracer mass mismatch (LOS = giants, HST/Gaia PMs include
    lower-mass MS stars) -> mass segregation / partial energy equipartition (item 5). Must be
    resolved before quantitative anisotropy claims.

### 2026-12-04 — 15-cluster qualitative survey (docs/SURVEY.md, figures/survey/) and what it implies
Sample: 15 clusters (NGC 104, 6752, 6121, 6397, 5139, 6656, 5904, 3201, 6809, 288, 6218, 6254, 362,
7099, 7078); no fitting. omega Cen has no HST (not in HACKS); NGC 3201 Gaia cone 0.6 deg.
Robust features:
1. Cores isotropic inside 0.5 r_h in all 14 HST clusters (sigma_T/sigma_R 0.98-1.04).
2. Strong rotators (47 Tuc, M15, M5, omega Cen; v/sigma 0.5-0.7) are also the flattest (eps 0.09-0.15);
   rotation peaks at ~1.2-2 r_h and falls ~R^-1; PM and LOS rotation agree.
3. Most apparent radial anisotropy beyond r_h is rotation: with <v_T> included the total ratio is
   1.13 (47 Tuc, M5), ~1.0-1.09 (omega Cen, M22). Genuine radial bias survives in NGC 3201 (6 sigma),
   NGC 6752 (3.6 sigma), M15 outskirts (3.5 sigma), NGC 6397 (2.8 sigma). M4, M55 tangential.
   Grouped: core-collapsed clusters radial outside r_h; concentrated/extended-core groups tangential
   in total.
4. Outer sigma falls ~R^-0.5 to 0.4-0.6 r_t, well above isotropic King (g=1) at catalogue
   concentration (reference W0 not fitted: caveat).
5. Faint stars 3-10% hotter than bright ones (mass segregation / partial equipartition); M15 LOS
   sigma 5-15% below PM sigma; 47 Tuc fits pull d to 4.07 vs 4.52 kpc (same symptom).
6. No central sigma rise (excludes >~15% rise at 2-17"); a 0.5% BH (r_infl 1-10") is untestable
   with these data.
Implications for modelling priorities (proposed to user):
  (a) multi-mass (mass-dependent sigma) is needed before any anisotropy/distance claim;
  (b) outskirts: free truncation g (Wilson-like g ~ 1.5-2), potential escapers, then DM;
  (c) rotators: differential rotator (flattened) + beta(E)-CL allowing tangential outer alpha;
  (d) OM ruled out (beta -> 1 never seen); Michie only as baseline; BH deprioritised (needs MUSE).


### 2026-12-04 — Multi-mass models (Phase 2, priority (a))
Code: gcdf/multimass.py (solve_multimass: composite DF sum_j f_j in the unchanged Mode II solver,
LIMEPY conventions s_j^2 = mu_j^-2delta, r_a,j = r_a mu_j^eta, alpha_j iteration; ComponentView
gives each mass component's kinematics in the total potential), gcdf/massfunction.py
(present-day MF: 5 MS bins, 3 WD bins, NS; crude mass-luminosity relation for tracer masses),
gcdf/observe.py (tracer tags gaia / hst_bright / hst_faint / los; chi2 accepts one curve set per
tracer). THEORY §14.
Validation: tests/validate_multimass.py 19/19 vs LIMEPY (2 components <= 1.3e-4; strongly
segregated 5 components <= 0.9% in density shapes, 0.2% in <v^2>; Michie beta_j(r) 2e-6).
First test, 47 Tuc (scripts/multimass_check.py; data/interim/NGC104_multimass_check.csv,
figures/observe/NGC104_multimass_check.png), King + tanh rotation, free (r0, v0, d):
  - single-mass best W0 8.5: chi2 1153/132, d = 4.03 kpc
  - multi-mass (delta = 1/2) best W0 6: chi2 1956/132, d = 4.06 kpc
  Tracer masses: LOS giants 0.85, HST bright 0.78, Gaia 0.70, HST faint 0.63 M_sun.
Conclusions:
  1. Mass segregation does NOT remove the distance tension (4.03 -> 4.06 vs 4.52). The tracers
     differ too little in mass (0.63-0.85) for a ~10% sigma difference between LOS and PM
     samples without also splitting HST bright and faint by more than observed.
  2. delta = 1/2 over-predicts the mass dependence in the 47 Tuc core: the model makes HST
     bright stars ~10% colder than faint; the data show <~4%. delta (degree of equipartition)
     must be a free parameter, probably ~0.1-0.2.
  3. The tension is a core PM-vs-LOS ratio. Kinematic distances for 47 Tuc below the photometric
     one are known in the literature (e.g. Watkins et al. 2015 ~4.15 kpc; to verify). Remaining
     candidates: PM systematics, LOS sample/binaries, catalogue distance. Not a modelling gap we
     can close with the DF; treat d as free (with a widened prior) in fits and report it.
  4. The Gaia sigma_R shape mismatch at 4-20' persists in both: outskirts/anisotropy (priority b, c).
Next: delta free in fits; outskirts (free g, escapers).

### 2026-12-04 — Step back: star-level Gaia + population context (docs/GAIA_QUALITATIVE.md, docs/POPULATION.md)
Why: avoid designing models around a few binned moments of a small sample.
Star-level Gaia (15 clusters, membership-robust mixture fits, errors deconvolved, x1.3 tested):
  - v_R distributions flat-topped like isotropic King everywhere measured (11 clusters); strong
    radial Michie/OM excluded by shapes as well as ratios. kappa_T - kappa_R confirms SURVEY
    anisotropy signs independently (radial: NGC 3201, 6752 outskirts; tangential: M4, omega Cen).
  - Rotation is SKEWED: h3(v_T) ~ -0.2 (47 Tuc), -0.1..-0.2 (omega Cen, M5, M22); the tanh
    rotating King gives -0.03..-0.06. Not yet checked: the inclined differential rotator.
  - 2-10% of members at 0.3-0.4 r_t above the critical (Jacobi) energy -> potential escapers;
    no unbound population detected.
  - Gaia-only mass dependence eta ~ 0.15-0.35 inside 3 r_h (NGC 6397, M4, NGC 6752).
  - Nulls: no ellipsoid tilt, no <v_R>, no PA dependence (except omega Cen 2%). Flattening aligned
    with rotation (not tidal), except NGC 3201 outer elongation (marginal).
  - G<19 member density falls below King(catalogue r_c, r_t) beyond ~0.3 r_t in most clusters.
    Caveat (mine): G<19 tracers are heavier than average -> mass segregation alone shrinks their
    extent; also catalogue r_t is itself a model output. Test with multi-mass tracer profiles
    before concluding "truncation at 0.5 r_J".
Population (167 clusters, Baumgardt/Harris/de Boer/Vasiliev catalogues):
  - Sample = nearby, massive, compact; representative of the ~35 Gaia-feasible clusters except
    nearer. Missing: low-mass, Roche-filling, dynamically old/depleted clusters.
  - de Boer 2019 truncation g median 1.6 (only 19% < 1); equipartition eta_c ~ 0.35, eta_h ~ 0.1;
    rotation correlates with flattening; MF slope with dynamical age.
  - Hint (exploratory, 10 slow rotators, ~80 correlations tried): anisotropy sign tracks Roche
    filling (compact -> radial, filling -> tangential).
  - Recommended additions: M3, M13, NGC 4372, M107, M71, NGC 6362, NGC 2808, M2 (then M92,
    NGC 6352, NGC 6144, M68, NGC 6723).

### 2026-12-04 — Extended sample (28 clusters), skewed rotation, per-star likelihood
Sample extension (agent; docs/DATA.md §16, docs/SURVEY.md §8, figures/survey_ext/, gaia_qual_ext/):
  M3, M13, NGC 4372, M107, M71, NGC 6362, NGC 2808, M2 + M92, NGC 6352, NGC 6144, M68, NGC 6723.
  Original 15 reproduce byte-identically. Pre-registered test of "anisotropy tracks Roche
  filling among slow rotators": new clusters alone rho = +0.65 (p = 0.04, N = 10); all 20 slow
  rotators rho = +0.68 (p = 0.001). Exceptions M13 (radial at middling filling), M71. Edge-on
  rotators (NGC 2808, M13) can masquerade as slow. M2, M3 isotropic once rotation included.
  Flat-topped v_R, escapers (1-7%), steep outskirts confirmed; h3 not independently confirmed.
Rotation skew (agent; THEORY §15-16, gcdf/rotframe.py, figures/rotation_skew/):
  Only the rotating-frame family with energy-dependent Omega, f(E - Omega(eps) L_z, ...),
  Omega = Omega0 (eps/W0)^p, p ~ 1.5-2, gets h3 ~ -0.2 with a flat rotation curve (bound
  stars rotate, fast wings do not). tanh short by ~2x (earlier face-on comparison unfair);
  step-like odd parts skew the wrong way; two-component rotators go bimodal. Open: kappa_T
  too low, ellipticity too small. tanh retired as the explanation of the skew.
Per-star likelihood (THEORY §12.2; gcdf/vdf.py, gcdf/likelihood.py, scripts/fit_star.py):
  - Projected VDF tables P(v_R, v_T, v_z | R) (T.35), checked vs gcdf.project to <= 7e-4.
  - Per-star mixture (T.36) with full error covariance, fitted error scales, field model
    rebuilt from the XD fit minus cluster-like components (NGC 288 had a sigma ~0.15 mas/yr
    "field" Gaussian on the cluster PM, which would eat the wings).
  - Star counts with astrometric completeness c(R) (T.37), only where c >= 0.5.
  - Mocks: scales and error scales recovered (Gaia s 1.17-1.20 vs 1.2; r0 within 2% with
    counts); true W0 preferred over W0 +- 1 by Delta lnL 3.7-29 (2 mocks).
  - Fit cost ~5 min per model shape (L-BFGS-B over 7 scales); parallel over the shape grid.
  First real fit running: NGC 288 King W0 = 3-8.
