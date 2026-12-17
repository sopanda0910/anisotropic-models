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
  respect this (THEORY §11.3). Figure: `figures/families/black_hole_observable.png`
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

### 2026-12-04 — NGC 288 per-star fits; SPES (potential escapers)
* King family (rfrac = 1.0): ridge at g ~ 2.5-2.75, W0 ~ 1.25-2.25 (de Boer+2019 LIMEPY
  g = 2.69). s_gaia ~ 1.16, d ~ 9.16 kpc, s_los ~ 1.8 (LOS wings: probably unflagged binaries).
  Cutting the data at 0.5 r_t pinned the model edge at the cut, so fits now use all stars.
* Anisotropy: Michie ~0, CL radial up to +10.6 ln L, tangential disfavoured, pureL ~0. The
  diagnostic (scripts/fit_star_diag.py, figures/fitstar/NGC288_diag.png) puts the whole CL gain
  in the outermost ring (10-36'): an edge effect, not anisotropy.
* SPES (Claydon+2019; gcdf/df.f1_spes, gcdf/selfconsistent.solve_spes): B = 1 = Wilson to
  6e-14; f_pe 0.8-2.7%; VDF vs project 4e-4. Best W0 = 2, B = 0.999, eta = 0.3 (grid edge):
  +19.3 ln L over the best isotropic King, more than radial CL. Ring gains: +12.7 in the
  outer ring, |gain| <= 0.3 elsewhere; SPES keeps sigma ~ 0.02-0.03 mas/yr to ~40' where King
  is truncated at ~22' (figures/fitstar/NGC288_diag_spes.png). NGC 288 needs no anisotropy
  once escapers are modelled.
* W0 mock test (2 seeds, truth W0 = 5): W0 = 5 preferred by 3.7-7 over W0 = 6, 14-29 over 4.

### 2026-12-08 — Re-anchoring on the original brief (BH and DM upper limits)
The brief's questions: (1) upper limit on a BH concealed in a given GC; (2) upper limit on the
DM contribution to its gravity. Method asked for: hold rho(r) fixed, vary anisotropy with
Cuddeford-Louis models (Binney p.136), likelihood of DR4 counts + PMs + LOS; DR4-quality
pseudo-data; find the acceptable range of f and what discrepancies appear when f is too
wrong; BH with a Bahcall-Wolf cusp (Binney §8.2, §3.1.7); worry about where the centre is.
Status against it:
  - Have: CL h(E,L) and Volterra inversion for any h in any potential (Mode I, gcdf/inversion);
    BH point mass + BW cusp and DM rho_extra in Mode II; per-star likelihood with counts;
    mocks; SPES escapers (the main DM confusion in the outskirts).
  - Gap A: our fits are Mode II (rho changes with f). Need the brief's Mode I pipeline:
    fixed rho_* (fitted to counts), Phi = Phi_* + Phi_BH + Phi_DM, CL (r_a, alpha) -> f1 by
    inversion -> positivity -> VDF table -> same likelihood.
  - Gap B: systematic "f too wrong" mock study (which observables show the discrepancy).
  - Gap C: cluster centre as free parameters (x0, y0) in the likelihood; compare to literature
    centres; propagate into the BH limit.
  - Gap D: DM halo grids (mass, scale) with escapers modelled; upper limit vs halo scale.
  - Gaia-only reach for a BH: innermost usable Gaia radius is 0.18 r_h (M4, 50") to 2.6 r_h
    (M15) vs r_infl of a 0.5% BH of 1-10" (survey table), so Gaia alone constrains only
    BHs of several per cent of the mass; HST is needed for tighter limits.
  - Book sections §3.1.7, §8.2 and SDfP Chapter 9 are not in the repo (theory/binney-text.pdf
    is the scanned §3.2-3.3 excerpt).
* Book now in the repo: docs/StellarDynII.pdf (Binney, "Stellar Dynamics for Physicists", 455 pp).
  Text extracted to theory/book/ (sdfp.txt; s3_1_7_nesting, s3_2_cuddeford, s8_2_cusp,
  ch9_fitting). Book page = PDF page - 10. "Sec 3.1.7" = Nesting ergodic components (p.125);
  p.136 = Cuddeford-Louis (3.53-3.62); §8.2 = Bahcall-Wolf cusp (p.329-336); Ch.9 = fitting.
  Ch.9 points we follow or should: per-star likelihood with error convolution and survey
  selection (9.11-9.12); a GC's data are biased (bright LOS stars, crowded cores, membership
  cuts against fast stars); do not concentrate on the most likely model: sample the
  acceptable ones (MCMC, §9.3.1).

### 2026-12-08 — Fixed-density (Mode I) models for BH/DM limits; M4 started
* gcdf/mode1.py (THEORY §17, T.38-T.39): hold rho_* fixed, Phi = Phi[rho_* + rho_x + rho_DM]
  - M_bh/r, Cuddeford-Louis anisotropy, g(E) by inversion; g < 0 = unphysical.
  - New Eddington inversion in psi (eddington_psi): the old ln r version gave outer densities
    wrong by factors of several near r_t.
  - BH: Binney's nesting recipe (bh_mode="nested") gives the right cusp but pulls the outer
    cluster inwards (rho at 0.9 r_t -20% / -52% for M_bh = 1% / 3%). A plain r^-7/4 cusp on
    the fixed core gives f < 0 (a flat core where the BH dominates Phi is impossible for an
    isotropic f). Adopted (bh_mode="fixed_rho"): target = rho_* + the nested model's excess,
    tapered beyond 5 r_infl; rho = rho_* to < 1e-6 beyond 10 r_infl.
  - tests/validate_mode1.py: 46/46 (Mode II King and CL reproduced to <= 0.3%; BH slope 7/4,
    <v^2> r/M = 1.091 vs Binney 1.09; DM keeps rho_* and f >= 0; VDF table vs projection 4e-5).
* gcdf/likelihood.py: cluster centre as free parameters (recentre(data, dx, dy) [arcsec];
  "dx", "dy" in fit_scales' free list), per-star log-likelihood output (per_star=dict),
  profiled Gaia counts returned with return_q.
* M4 (NGC 6121) chosen as first BH/DM target (nearest; Gaia to 0.18 r_h; 3213 HST bright,
  2981 LOS; slow rotator). 39,687 Gaia stars inside the catalogue r_t (field included):
  ~1.7 s per likelihood call, ~30-45 min per fitted shape. de Boer+2019: King W 7.29
  (rt 37.5 pc), LIMEPY W 7.64 g 0.18 (rt 22.8 pc), SPES W 9.1 eta 0.34 logfPE -1.58.
  Running: King-family grid W0 = 6-9 x g = 0.25-1.5 (logs/M4_king_grid.log).
* scripts/mock_wrong_f.py: the brief's mock study (pseudo-data with the real stars'
  positions, errors and field; fixed-rho truth; grid of wrong CL / BH / DM models; Delta lnL
  per data set and radial ring).

### 2026-12-08 (evening) — First M4 mock study; BH cusp rebuilt
* Mock study (logs/M4_mockf_null.log; truth = isotropic King W0 = 7.3 on M4's real stars,
  errors and field; 11,500 cluster + 28,097 field Gaia stars). Delta lnL vs truth, scales refitted:

  | alpha | ra = 1 r_h | ra = 3 r_h | ra = 10 r_h |
  |---|---|---|---|
  | -1 | -208 | -42 | +0.9 |
  | -0.5 | -59 | -7.6 | +1.4 |
  | -0.25 | -14 | -0.2 | +0.9 |
  | +0.25 | -26 | -7.3 | -1.2 |
  | +0.5 | -100 | -21 | -2.8 |
  | +1 | -382 | -68 | -6.5 |

  Anisotropy setting in inside ~3 r_h is detected even when mild; beyond ~10 r_h it is not.
  The signal is almost all Gaia proper motions; LOS velocities add little.
* BH results from that run are void: bh_mode="fixed_rho" double-counted stars (extra stellar
  mass 2.8-155% of M_* for mu = 0.2-5%). Replaced by bh_mode="bw" (THEORY §17, T.40): ρ_* with
  a Bahcall-Wolf cusp inside r_infl, Binney 8.40 normalisation, excess mass a few M_bh.
  validate_mode1.py 47/47.
* All 4 DM fits and 6 of the 16 King-grid shapes died with MemoryError at ~17:20 (other jobs
  on the machine filled RAM). Rerunning BH (cusp x0.5, 1, 2) + DM on 3 workers:
  logs/M4_mockf_bw.log. King grid so far: W0 = 6, 7 (g = 0.5) done; the failed shapes need a rerun.
* Mock rerun with bh_mode="bw" done (logs/M4_mockf_bw.log, data/interim/NGC6121_mockf_bw*.csv).
  Delta lnL vs truth (no BH, no DM):

  | model | Delta lnL | BH + cusp excess (% M_*) |
  |---|---|---|
  | BH 0.2% | -6.2 | 0.9 |
  | BH 0.5% cusp x0.5 | -7.0 | 1.1 |
  | BH 0.5% | -19.2 | 2.2 |
  | BH 1% cusp x0.5 | -26.8 | 2.2 |
  | BH 1% | -66.2 | 4.6 |
  | BH 0.5% cusp x2 | -73.0 | 5.7 |
  | BH 2% | -194 | 9.9 |
  | BH 1% cusp x2 | -191 | 11.5 |
  | BH 5% | -589 | 29 |

  Delta lnL depends on the total central mass excess (BH + cusp stars), not on M_bh alone:
  the kinematics outside ~r_infl cannot tell a BH from extra stars in a cusp. The
  BH limit therefore depends on the cusp normalisation (factor ~3 between c = 0.5 and 2).
  Breaking it needs the cusp's stars to be counted: HST star counts inside r_infl (1-10").
  Mock sensitivity: central excess ~1% M_* (~1000 Msun) at ~3.5 sigma; HST carries ~70%.
  DM (Plummer, a = 3 r_h): M_DM(<r_t) = 0.09 M_* -> -2.7 (undetected), 0.26 -> -23,
  0.86 -> -177, 2.6 -> -818. Mock DM sensitivity ~0.1-0.25 M_* inside r_t; mostly Gaia.
* 21:20 King grid stopped by request (RAM nearly full). Finished: W0 = 6 and 7 at g = 0.5 (lnL -190788, -190714),
  saved to data/interim/NGC6121_fitstar_king_partial.csv. Still to run: W0 = 8, 9 all g; W0 = 6, 7 at g = 0.25, 1, 1.5.
* 2026-12-09: overnight King runs killed by a Windows Update restart (02:57). Finished: W0 = 6, g = 1.5,
  lnL -190217 (+571 vs g = 0.5; grid edge -> g = 2 added). Relaunch at 08:00 stopped at 08:45 by request
  (memory needed for other work). To resume, run with --rfrac 1.0: "W0=8,9;g=0.25,0.5,1.0,1.5",
  "W0=6,7;g=0.25,1.0,2.0", "W0=7;g=1.5".

### 2026-12-10 — M4 King-family grid complete (data/interim/NGC6121_fitstar_king_all.csv)
* 16 of 18 shapes fitted (W0 = 6-9 x g = 0.25-1.5, plus g = 2 at W0 = 6, 7); W0 = 8 g = 0.5 and
  W0 = 9 g = 0.25 diverged (r0 -> 1e84-1e148). Interrupted twice (Windows Update restart, battery sleep).
* Best: W0 = 6, g = 1.5, lnL -190217 (r0 2.47', v0 4.56, d 1.72 kpc, r_t 69'). Next: W0 = 7 g = 1.5
  (-101), W0 = 6 g = 2 (-160), W0 = 7 g = 1 (-166). Low g strongly disfavoured (g = 0.25: -700 to -850).
  W0 = 6 is the grid edge: try W0 = 4, 5 and g = 1.25, 1.75.
* Warning signs before any BH/DM fit on real data:
  - s_los = 6.3-6.5 in every fit: LOS errors inflated x6. The model misses the LOS velocity
    distribution (binaries / non-member wings?) whatever the shape.
  - s_gaia = 1.5-2.2 everywhere.
  - Two families of optima: (v0 ~4.1-4.6, s_hst ~1.6-2.8) and (v0 ~4.9-6, s_hst ~0.4-0.5).
    Non-smooth lnL across neighbours (W0 = 7 g = 2 at -698 vs -101 / -160) suggests some fits
    stuck in the wrong mode: need multi-start fits.
  - Fitted d = 1.68-1.75 kpc vs catalogue 1.85 kpc.

### 2026-12-10 — Residual diagnosis of the best King fit (W0 = 6, g = 1.5)
Scripts: scratchpad resid_diag.py (per-subset z = u/sqrt(sigma_model^2 + err^2), per-subset preferred
error scale), rot_check.py, xm_scale.py (HST-Gaia PM differences of crossmatched stars).
* s_los = 6.4 is caused by ~7 Gaia DR4 RVS ("G4") stars flagged members with |v_rel| = 190-930 km/s.
  The LOS field term (a 40 km/s Gaussian) cannot absorb them, so the fit inflates every error to
  reach them. G4 stars alone prefer s = 11; Baumgardt (BM) stars prefer s ~ 2 and have
  sd(z) = 1.07-1.12 at s = 1. Only 1 BM member is beyond 4 sigma.
  Fix: a broad outlier term in the LOS likelihood, plus separate error scales for BM and G4.
* s_hst = 2.2 does not reflect HST errors. In the HST-Gaia matches, s_HST = 1.0 +- 0.1 at every
  radius and error ratio. Gaia errors in the crowded core are too small by about 2x
  (s_G = 1.6 at 1.5-3', 2.6 inside 0.5'). With s_hst free, the fit uses it to absorb a real excess
  in the central dispersion: HST sd = 0.55-0.61 mas/yr against 0.49-0.52 from the model plus errors
  0.12, so the centre runs ~10% hotter than a King model tied to Gaia's outskirts.
  The same tension explains the two families of optima: the high-v0 / s_hst ~ 0.4 family fits the
  hot centre and gives up the outskirts. A free s_hst would hide a BH signal, so fix
  s_hst ~ 1 (prior from the crossmatch).
* Gaia (R >= 2'): members have sd(z_R) ~ 1.0 but sd(z_T) ~ 1.05-1.15 at every R and magnitude.
  Raw sd_T/sd_R = 1.03-1.12 for 2-25'. This is not rotation (<mu_T> <= 0.03 mas/yr ~ 0.2 km/s),
  so it looks like real tangential anisotropy in the outskirts; HST in the core is isotropic.
  s_gaia = 1.5 is partly crowding (R ~ 2-7') and partly field-model mismatch beyond 30'
  (few members there; those bins prefer s = 3-4).
* Proposed likelihood changes before refits: LOS outlier component + s_los per source; s_hst
  fixed or given a prior of 1.0 +- 0.1; s_gaia allowed to vary with local crowding (R).
  Then recheck d (the LOS outliers bias v0, and through it d).

### 2026-12-12 — Binney's next steps (via the NGC 3201 colleague); plan, nothing run
Source: a colleague's NGC 3201 repo (github.com/Birdy-74/ngc3201-dynamics; latest work on branch
multimass-selection). Binney's suggestions: (1) find classes of most-likely models via
confidence intervals on their parameters; (2) use models more sophisticated than CL that
include mass segregation (their single-mass CL results looked unphysical).
* What the colleague did:
  - four-component LIMEPY models with segregation δ, fitted star by star;
  - a local 8-parameter information-matrix ellipsoid, plus a "confidence family" of complete
    models judged on held-out stars and calibrated with simulated catalogues.
  Findings:
  - δ ≈ 0.4–0.65 preferred (as Dickson et al.);
  - mass strongly correlated with distance (0.98);
  - Gaia's central PM errors for faint stars underestimated, while HST shows no faint–bright gap;
  - no secure BH detection and no general upper limit; the BH answer depends on how the
    ordinary stars are modelled.
  Two of these points match our M4 diagnosis independently: Gaia's core errors are too small
  while HST's are right, and the central-mass conclusion depends on the stellar model.
* Where we stand:
  (1) Not done: we have only ΔlnL tables. Method written up in THEORY §18: a sandwich covariance
      (T.41) for the continuous parameters; a per-star paired (Vuong) SE on ΔlnL (T.42) to
      define the class of shapes within 2 SE of the best; mock calibration later.
  (2) The solver exists and is validated (gcdf/multimass.py, 19/19 against LIMEPY), but it is
      not yet in the per-star likelihood. Plan in THEORY §14.4.
* Next steps, in order (each long run needs approval and free memory):
  1. Likelihood fixes from the 2026-12-10 diagnosis, as opt-in options: an LOS outlier term with
     separate error scales for G4 and BM; an s_hst prior of 1.0 ± 0.1; s_gaia rising toward
     the core.
  2. Confidence-interval tools (code): the sandwich covariance at a fit, and the paired
     comparison table over fitted shapes.
  3. Multi-mass per-star likelihood (code): a mass per star, a split into mass groups, a
     per-component table cache, and a `multimass` family in scripts/fit_star.py.
  4. Timing test, then one multi-mass fit warm-started from King W0 = 6, g = 1.5 (~1–4 h, 1 core).
     A timing script was started and stopped on request before it produced output.
  5. Grids: King refit with the fixed likelihood (~6 h on 12 workers; not started, by request);
     a multi-mass W0 × δ × g grid; then CL / mass-scaled Michie anisotropy on the best
     multi-mass base; then BH and DM limits as model classes, with the centre free.
  6. Later: mock calibration of coverage; HST star counts inside r_infl (BH–cusp degeneracy);
     isochrone masses with a binary prior.
* Code for steps 1–3 written (2026-12-12). Only syntax-checked; nothing has been run.
  - gcdf/likelihood.py (step 1). New error-model options, all off by default, so old fits
    reproduce: s_los_g4, f_out_los (broad LOS outlier, v_out_los = 300 km/s), c_gaia
    (s_gaia(R) = s_gaia (1 + c_gaia e^{-R/4'})). fit_scales(priors={"s_hst": (1.0, 0.1)}).
    ParamSpace (shared parameter coordinates). split_by_component and per-set tables
    (T may be a dict) for multi-mass data.
  - gcdf/confidence.py (step 2): per_star_vector, sandwich (T.41), profile_check,
    paired_compare (T.42), class_ranges. scripts/model_classes.py builds the class table
    from saved per-star vectors.
  - gcdf/massfunction.py + scripts/fit_star.py (step 3): star_masses (magnitude ->
    mass with Harris E(B-V)), ms_component, `multimass` family (W0, g, delta, a_low,
    a_high, f_NS, ra, eta). New flags: --los-outlier, --los-g4, --hst-prior, --gaia-crowd,
    --centre, --fix, --x0, --tag, --save-perstar, --sandwich, --split-mass. Single-mass fits
    must use --split-mass to be lnL-comparable with multimass fits, because the
    star-count/membership terms are then evaluated per mass group in both.
  - Before any grid: (a) regression check that default options reproduce
    lnL = -190217.195 for King W0 = 6 g = 1.5 (one evaluation); (b) timing of a multi-mass
    solve and its tables; (c) one warm-started test fit.
* Checks run (no fits):
  - Regression passes: default options give lnL = -190217.197 (CSV -190217.195) for King 6/1.5.
  - Splitting stars into mass groups adds a data-only constant (-41288) to the Gaia count term.
    per_star_vector now removes it; the remaining gain for the same King model is +1364 (real
    freedom: separate member/field counts per group). The CSV lnL of split or multi-mass fits still
    contains the constant: never compare it with unsplit lnL; use scripts/model_classes.py.
  - LOS outlier term + s_los = 1, unfitted: LOS lnL -9148 -> -8749 (+399).
  - Timing, 1 core: multi-mass solve 294 s (26 iterations, converged), tables 13 s, likelihood
    3.5 s (King 2.9 s). The solve runs once per shape; likelihood calls dominate a fit.
  - Multi-mass W0 = 6, g = 1.5, delta = 0.5 has r_t = 155 r0 (King: 27.8). W0 refers to the mean
    mass (0.44 Msun); tracers (0.57-0.80) feel W0 mu ~ 8-11. So the grid should go lower, W0 ~ 3-6,
    and King r0, v0 are not suitable starting values.

### 2026-12-12 — Audit of statistics, physics and code before any new fit
The 201 validation checks pass (binney 22, multimass 19, mode1 47, observe 20, families 93), and
the multi-mass models satisfy the virial theorem and match their projections to 0.02%. The
problems were in how the data enter the likelihood, and in the error and class rules:
* Stars in both catalogues were removed from Gaia, which left a hole in the star counts: M4 23% of
  the stars at 2–2.5′, 13% at 2.5–3′; NGC 288 75% at 1–1.5′. Restoring them moves r0 by ~+3% (M4).
* One completeness curve was used for all magnitudes. At 2–3′ in M4 it is 0.51 / 0.52 / 0.68 for
  the three mass groups, which would imitate mass segregation.
* Velocity tables were too coarse: 36 -> 120 radii changes lnL by -4 to +21 depending on the shape,
  34 -> 50 velocity cells by +4 to +9. King W0 = 6, g = 1.5 stays best by ~100.
* One LOS star at 57.8′ acted as a hard lower limit on r_t (a step of ~10 in lnL).
* The class rule "deficit < 2 SE" is a 4 sigma class. 2 sigma is 1 SE (THEORY T.43).
* The sandwich left the priors out of J, so prior-dominated errors were far too small. In mocks
  the r0 error from H^-1 was 2–4 times smaller than the real scatter.
* The optimiser could stop at different points from different starts (up to 2.2 in lnL).
* White dwarfs of 0.45–0.5 Msun were lost (WD mass fraction 32% -> ~36%).
* Physics: BH and DM limits at fixed density assume the visible stars trace the mass. Segregation
  breaks this by 0.3–0.9% of M_* inside 0.25 r_h, as large as the BH masses of interest (THEORY §17).
  Limits need a multi-mass base.
* The M4 mock sensitivities (2026-12-08) held d and the error scales fixed and used one noise
  realisation, so they are too optimistic.
* Corrections to earlier entries: the HST–Gaia match gives s_HST = 1.08 overall and 0.95–1.28 by
  radius, not "1.0 +- 0.1 at every radius", so the prior is now 1.1 +- 0.15. A multi-mass fit will
  take longer than the 1–4 h quoted on 2026-12-12 (the King fits took 2.6–15 h).

### 2026-12-13 — Audit fixes written (first run in the next entry)
* gcdf/likelihood.py: Gaia entry kept for common stars; c(R | magnitude) per mass group; LOS
  radial cells; three starts, bounds, wider derivative steps. load_stars(legacy=True) gives the old
  selection, for reproducing old numbers only.
* gcdf/vdf.py: TABLE_NR, TABLE_NV = 120, 50, used by all fit scripts.
  gcdf/massfunction.py: lowest WD edge 0.45.
* gcdf/confidence.py: priors in J; quoted error `se` = largest of the three estimates; class rule T.43.
* scripts/fit_star.py: --nr, --nv, --single-start; the full set-up is saved with every fit.
  scripts/model_classes.py refuses to compare fits with different set-ups; --sigma, --n-shape.
* scripts/mock_wrong_f.py: refits d, error scales and LOS zero point (--fix-nuisance for the old
  mode); output names carry the mode and the seed, so old files are kept.
* New: scripts/check_fit_errors.py (regression and mock check of the errors).
* Consequence: the M4 King grid and the NGC 288 fits are provisional. Their lnL cannot be compared
  with new fits. Likelihood calls are slower (120 radii, 50 x 50 cells; not timed) and a fit
  uses more of them (three starts).
* Before any fit to real data, each needing approval:
  1. Test suites, and check_fit_errors.py regression (old selection must give -190217.197).
  2. check_fit_errors.py mocks: is `se` at least as large as the scatter?
  3. Timing of one likelihood call with the new tables, then a new estimate for the fits.
  4. One multi-mass test fit (W0 = 4, g = 1.5, delta = 0.5) and the matching King fit (--split-mass).

### 2026-12-13 (later) — Likelihood ~1000x faster; audit fixes tested
* gcdf/fastlike.py (numba, new in requirements.txt) + likelihood.loglike_grad: local cell sums,
  recurrence for the exponentials, analytic gradients, multi-core. M4, 39,950 Gaia stars: the cell sum went
  from 8.9 s to 0.035 s on 1 core and 0.01 s on 16. Value + full gradient: 0.02-0.08 s (before: ~15 calls of
  6.7 s). lnL agrees with the NumPy reference to 1e-9. THEORY §12.2 "Speed", T.44.
* vdf_table computes one velocity octant and mirrors it: 42 s -> 5 s (120 x 50), same to 1e-15.
* Not done separately: "recompute only the data set that changed". Analytic gradients make it unnecessary.
* GPU: not used; nothing left for it to speed up.
* Gaussian compression of the tables: rejected. The lnL difference W0 = 6 - W0 = 7 moved by 23-630.
* Tests: tests/validate_fastlike.py 53/53 (new). Binney 22, mode1 47, multimass 19, observe 20,
  families 93: all pass. Regression: old selection gives -190217.197, as before. New selection and
  tables at the same parameters: -189303.943 (different stars and LOS cells; not comparable).
* Mocks (M4-like, no real-data fit): full fits (Gaia + HST + LOS, 7 parameters, 3 starts) take 4-6 s and
  140-250 gradient calls; the two best runs agree to 1e-4. 12 HST + LOS mocks with sandwich errors: 76 s
  in total; pull sd 1.07 (r0), 1.22 (v0), 1.04 (d), 1.25 (s_los), each +-21%. In 1 of the 12 the two best
  runs differed by 0.5 in lnL.
* A shape now costs seconds for King (table 5 s + fit). For multi-mass the model solve dominates
  (~5 min at full accuracy, ~35 s on the coarse grid used in the audit, not yet compared in lnL).
* Not run: scripts/fit_star.py, model_classes.py and mock_wrong_f.py end to end; any fit to real data.

### 2026-12-13 — M4 King grid refitted with the new code
* base1213 (old error options, 20 shapes, < 4 min): W0 = 6, g = 1.5 still best, by 55 over W0 = 7, g = 1.5.
  s_hst still wanders, 0.3-2.7.
* v2 (--los-outlier --los-g4 --gaia-crowd --hst-prior 1.1,0.15 --split-mass; 42 shapes, 24 min on 3
  workers; NGC6121_fitstar_king_v2.csv, NGC6121_classes_king_v2.csv): best W0 = 5, g = 2, then
  6/1.75 (-33), 6/1.5 (-46), 5/1.75 (-62). Best fit: r0 = 3.20 +- 0.04', v0 = 5.31 +- 0.07 km/s,
  d = 1.824 +- 0.024 kpc, r_t = 86', s_hst = 1.74 +- 0.10, s_los = 1.97 +- 0.20, s_los_g4 = 1.34 +- 0.20,
  f_out_los = 0.33%.
* Not a measurement of (W0, g) yet: the best shape is at the g = 2 edge, and the 2 sigma class holds
  only that one grid point (next: 6.7 sigma), so the grid is coarser than the class.
* s_hst sits 4 sigma above its prior, so the HST core is still hotter than the King model.
* Against 6/1.75 the best shape gains 316 in Gaia at 3-10' but loses 195 at 1-3' and 76 beyond 10':
  shapes trade one radial range for another, which suggests that no King model fits all radii. [Correction, later on
  2026-12-13: not a valid inference, see the high-g entry.]
* start_spread > 1 in seven shapes (up to 180 for 4/0.5), all >= 370 below the best.
* Bug fixed: the LOS source labels were a pandas array and were not split by mass group; --los-g4 with
  --split-mass failed for every shape.

### 2026-12-13 — First multi-mass fit to M4 (W0 = 4, g = 1.5, delta = 0.5; v2 options; 9 min)
* 170.6 below the best King shape (5/2), SE 22.9 (Vuong z = 7.4): this shape is rejected, rank 10 of 43.
  20 of the 170.6 is the s_hst prior. NGC6121_fitstar_multimass_v2.csv, NGC6121_classes_king_mm_v2.csv.
* s_hst = 2.25 +- 0.10 (King 1.74): the hot core is not removed. s_gaia = 0.80 with c_gaia = 3.4 +- 1.3 is
  also implausible. r_t = 62' (King 86').
* Against King 5/2, Gaia: -59 at 1-3', -85 at 3-10', +160 at 10-30', -138 beyond 30'.
* One untuned shape: says nothing about segregation in general. The King grid is the delta = 0 limit,
  so a small grid in W0, g, delta is the test.

### 2026-12-13 — M4 multi-mass grid (W0 = 3, 4, 5; g = 1.5, 2; delta = 0.2, 0.35, 0.5; v2 options)
* 17 new fits, 24 min on 3 workers, all converged; 18 multi-mass and 42 King shapes compared
  (NGC6121_fitstar_multimass_v2.csv, NGC6121_classes_king_mmgrid_v2.csv).
* No segregated shape beats King 5/2. Best is 4/2/0.35: -38.3, SE 7.6, Vuong z = 5.1, third of 60; then
  5/2/0.2: -51.7 (z = 4.9). The 2 sigma class is still only King 5/2.
* Of the -38.3, 9.5 is the s_hst prior, Gaia -16.7, HST -7.7, LOS -4.7. Gaia by radius: -45 at 1-3',
  +71 at 3-10', -19 at 10-30', -24 beyond 30'.
* Parabola in W0 (three points per line, so rough), g = 2: best dlnL = 0 (delta = 0, W0 = 5.0), -33 (0.2, 4.6),
  -38 (0.35, 4.1), -61 (0.5, 3.7). The best W0 falls as delta rises, as expected since W0 refers to the
  mean mass. At g = 1.5: -38, -64, -109, -122. So the coarse W0 steps do not hide a better segregated model.
* s_hst of the best segregated shape = 2.01 +- 0.10 (King 1.74): segregation does not remove the hot core.
  Only 5/2/0.5 gets near the prior (0.84), and it is 351 behind.
* Caveats: best shapes of both families are at the g = 2 edge, and the two change differently with g; the
  present-day mass function and dark remnants are assumed, not fitted; isotropic models only.
  Not evidence that M4 is unsegregated.
* One shape (3/1.5/0.35) has start_spread 1.8; it is 646 behind.

### 2026-12-13 — M4 grid extended to g = 2.5 (W0 = 3.5-5; g = 2, 2.25, 2.5; delta = 0, 0.2, 0.35; v2 options)
* 30 new fits (10 King, 20 multi-mass), 33 min on 3 workers, all returned ok. 90 shapes compared
  (52 King, 38 multi-mass): NGC6121_classes_king_mm_highg_v2.csv.
* Best King 4.5/2.25, then King 5/2 (-2.8), King 3.5/2.5 (-6.6), multi-mass 3.5/2.5/0.2 (-10.8),
  King 4/2.5 (-11.6), multi-mass 4/2.25/0.2 (-12.1). The first three are the 2 sigma class.
* Ridge: W0 falls as g rises (6/1.75, 5/2, 4.5/2.25, 3.5-4/2.5), almost flat in lnL from g = 2 to 2.5.
  W0 and g are not separately measured, and the ridge still leaves the grid at the 3.5/2.5 corner.
* Segregation: best dlnL by delta = 0 (0), -10.8 (0.2), -25.5 (0.35), was 0, -51.7, -38.3 up to g = 2
  at W0 = 3, 4, 5. delta = 0.2 is 4.2 sigma by (T.43), 2.1 by Vuong z (3.8 of the 10.8 is
  the s_hst and distance priors); the best delta = 0.2 and 0.35 shapes sit at the W0 = 3.5 edge.
  So delta = 0 is preferred, but weak segregation is no longer clearly excluded.
* Stable along the ridge (the three class shapes): s_hst = 1.74-1.81, d = 1.82 kpc, s_los = 1.97.
  Not stable: r_t = 86-111', r0 = 3.2-4.6', s_gaia = 0.94-1.17. No competitive shape removes the hot core.
* Bad fit: multi-mass 5/2.5/0.35 went to r0 = 0.0005', v0 = 47 km/s, r_t/r0 = 1.6e5 (409 behind); ignore it.
* Correction: lnL differences split by Gaia radius (entries above, and the first two multi-mass entries)
  do not show where a model fits badly. Each Gaia star's term contains ln of the model surface density,
  and the density is normalised, so bins gain and lose ~100 and cancel (King 3.5/2.5: -112, +157, -21,
  -26, sum -3). Totals, and the HST and LOS parts (velocities only), are unaffected. Use residuals
  (star counts and dispersion against radius) instead.

### 2026-12-13 — Residual diagnostic with HST and LOS; BUG in the star-count area, all M4 grids invalid
* New: fit_star_diag.py --fitted (code in fit_star_residuals.py): per ring, the factor lam by which the
  model dispersion must be stretched to fit the stars, and Gaia counts observed / predicted. Nothing is
  refitted. Self-test (2 mocks from King 4.5/2.25): chi2 of lam = 1 is 5.2 and 3.1 / 6 rings (HST), 13.4 and
  11.4 / 10 (Gaia), 7.9 and 5.8 / 8 (LOS). Outputs NGC6121_residuals_v2{,_conefix}.{csv,png}.
* BUG (found by the count residuals): the Gaia download for M4 stops at 60.0', but with --rfrac 1.0 the count
  integrals ran to r_t = 100.2', as if 60-100' had been searched and found empty. The field density came out
  2.7x too low inside 60', and extended models were penalised there. Every M4 fit with star counts
  (king, king_all, king_base1213, king_v2, multimass_v2) is affected: rankings, W0, g, delta, r_t and
  scales must not be used. NGC 288 is not affected (cone larger than r_t). Other clusters with cone < r_t:
  NGC 3201, 5139, 6205, 6397, 6656 (no fits yet).
* FIXED in load_stars: Rmax of the count term = min(rfrac r_t, outermost downloaded source); legacy=True keeps the
  old behaviour; selection tag "2026-12-13b", so model_classes.py refuses to mix old and new fits. Old
  regression still -190217.197; new selection at the same parameters now -160637.761. validate_fastlike 53/53.
* Count residuals at the old parameters (14 rings): chi2 40068 -> 127 (King 4.5/2.25), 40286 -> 155 (multi-mass
  3.5/2.5/0.2). What is left is +-10%: too few stars at 3.5-6', too many at 10-16'. Needs the refit.
* Velocities (old parameters, so provisional), King, reference error scales (s_hst = 1.1): lam falls outwards
  through the HST field: 1.13, 1.11, 1.09, 1.05, 1.03, 1.05 (+-0.02); inner three 1.109 +- 0.013, outer three
  1.041 +- 0.012. The innermost LOS ring (1.2') gives 1.14 +- 0.03 (1.05 +- 0.03 with the fitted LOS scales).
  To explain the innermost HST ring by errors alone needs s_hst = 2.6 there (cross-match: 0.95-1.28).
* sigma_T / sigma_R at 3-19' is 5-11% above the (isotropic) models; Gaia dispersion there 3-4% low. Beyond 35'
  lam > 1.2, but members are < 2% of the stars there, so the field model matters.

### 2026-12-13 (night) — v3 grid (corrected star-count area), residuals, velocity map, AGAMA trial
* v3: all 90 shapes refitted (46 min, all converged; NGC6121_fitstar_{king,multimass}_v3.csv,
  NGC6121_classes_king_mm_v3.csv). Best King 4.5/2.25; King 5/2 -3.6; 4/2.5 -6.1; 3.5/2.5 -7.3 (these four
  are the 2 sigma class); multi-mass 3.5/2.5/0.2 -8.7 (3.5 sigma by T.43, Vuong z 1.7); 4/2.25/0.2 -12.8 (z 3.2);
  best delta = 0.35: -26.4; delta = 0.5: -78. The area bug changed lnL by ~28,600 but hardly changed the
  ranking or the scales (d = 1.82 +- 0.03 kpc, s_hst = 1.73-1.81, r_t = 86-136' in the class). What moved:
  s_gaia and c_gaia. The ridge still ends at the g = 2.5 edge for W0 = 3.5 and 4.
* Residuals unchanged: HST core 13, 11, 9, 5, 3, 5% hotter than King with s_hst = 1.1. Counts chi2 125 / 14
  rings (King), 153 (multi-mass).
* Velocity map (scripts/velocity_map.py; v / v_esc(R) against 200 mocks at the same stars, errors and field):
  sigma_T/sigma_R = 1.039 (2-6'), 1.066 (6-12'), 1.137 (12-20') against 1.00 +- 0.014-0.024: 2.5, 4.6, 5.8 sigma;
  HST 0.992 (-0.2 sigma). The radial dispersion is too low by 5-8% (5 sigma) beyond 6'; the tangential one is 1-5% high.
  Same sign in all four sky sectors at 6-12' and 12-20'. Stars faster than 0.8 v_esc: 33 observed, 74
  expected at 6-20' (3.3 sigma in each panel). None of the Gaia cuts acts on velocity.
* Mean v_T = -0.022 +- 0.006 mas/yr at 6-12' (0.2 km/s): far too small to make the tangential excess.
* AGAMA trial (scripts/agama_trial/, AGAMA 1.0.161 in WSL, King 5/2): density and sigma agree to ~1e-4 in the
  inner part; p(PM | R) with errors to 0.1-0.3% (median) inside 10 r0. Near the edge its QuasiSpherical f(J) does
  not return its own input density (zero beyond 0.9 r_t; sigma_los 16% low at 20 r0; r_t = 26.9 r0). Scoring 400 stars: 2-3 s
  (ours 0.5 ms + 3.6 s of tables per shape). With a 1% central mass, self-consistent at fixed f(J) (0.2 s;
  last change 4e-4): rho x 2.0 and 3D sigma_r x 1.14 at 0.1 r0, 1.27 and 1.07 at 0.3 r0. Not a Bahcall-Wolf cusp.
* Velocity-space marginal: F(K) = int f(K + Phi) (dV/dPhi) dPhi, the mirror of rho(Phi); checked to 5 digits.
  Its second moment is the virial value; its shape barely depends on the model, so it is a diagnostic, not a fit.
* Next (proposed): anisotropy that is isotropic inside and tangential outside (CL, alpha_out < 0) on the ridge.

### 2026-12-14 — anisotropic Cuddeford–Louis grid on M4 (24 fits, isotropic inside, tangential outside)
Shapes (W0, g) = (4.5, 2.25), (5, 2), (6, 1.5), (6, 1.75); ra = 1, 3 r0; alpha_out = −0.25, −0.5, −1; v3 settings;
all converged, 6 min. `logs/M4_aniso_v3.log`, `NGC6121_fitstar_cl_v3.csv`, `NGC6121_classes_king_mm_cl_v3.csv`.
- Best: 4.5/2.25, ra = 3, alpha = −0.25, +4.5 in ln L over the best King (1.7σ neighbour measure, z = 0.8): not
  significant. It has the weakest anisotropy of the grid (smallest |alpha|, largest ra), so the optimum is not bracketed.
- d = 1.83 and s_hst = 1.77 unchanged: the hot core is not caused by outer anisotropy.
- Same-shape gains: +4.5 (4.5/2.25), +4.3 (6/1.75), −7.6 (5/2), −55 (6/1.5), all at ra = 3, alpha = −0.25.
- The grid does NOT test the tangential bias of the velocity map: at fixed (W0, g) alpha_out < 0 pulls r_t in
  (105′ → 87′, 74′, 55′ for alpha = −0.25, −0.5, −1 at ra = 3), and the fits want r_t ≳ 85′. The best fit predicts
  sigma_T/sigma_R = 1.003, 1.014, 1.035 at 2–6, 6–12, 12–20′ (seen 1.04, 1.07, 1.14); alpha = −1, ra = 3 gives
  1.015, 1.071, 1.171, close to the data, but has r_t = 55′ and is 133 behind.
- `scripts/aniso_split.py` (stored fits, no refit; `logs/M4_aniso_split_v3.log`): the velocity part, not the counts,
  carries most of the loss of the small-edge models; the count chi-square (14 rings) falls with a smaller edge
  (125 King best, 117 CL best, 64 for alpha = −1). At similar edge the CL fits have a better velocity part than the
  King fits (r_t 72–76′: −12, −21 against −43; 64–67′: −16 against −46, −65), so anisotropy may help once the edge is free.
- Next (proposed): start from larger shapes so the edge ends near 70–125′ after the anisotropy is added.
- Class list: the threshold rises with the number of shape parameters in the comparison, which is why multi-mass
  3.5/2.5/0.2 (dist 2.99) is now inside it; King 5/2 drops out (its paired SE against the new best is small).

### 2026-12-14 — change of method, and criteria for two tests (WRITTEN BEFORE LOOKING AT THE RESULTS)
User's criticism, accepted: the model grids had become trial and error. New order of work: predict, test, then build.
Also: no model so far fits in absolute terms (count chi2 ~120 / 14 rings), so the "2 sigma class" is a list of least bad
models, not a confidence region; and the CL grid changed density and anisotropy together, against the brief.

`scripts/hypothesis_tests.py predict` (mocks only, `logs/M4_hypothesis_predict.log`), then `data`. King 4.5/2.25 v3 parameters.
Already known, so not blind: sigma_T/sigma_R > 1 and 33 fast stars against 74 at 6–20′; HST ring excesses 13, 11, 9, 5, 3, 5%.

**Outskirts** (counts in speed/v_esc × direction at 6–12′, 12–20′). Same loss law in three versions: energy only (r_E), the orbit's own
reach (r_apo, the tide idea), or no loss but stretched dispersions (2 parameters). T_out = lnL(reach) − lnL(energy);
U = lnL(stretch) − lnL(reach).
| truth | T_out 5/50/95% | U (median) |
|---|---|---|
| energy | −17.6 / −10.0 / −3.0 | +3 |
| reach | +2.0 / +8.5 / +15.6 | −7 |
| stretch | +2.3 / +6.1 / +11.2 | +18 |
- Tide idea SUPPORTED: T_out > 2 and U < 3 and chi2(reach) < 33.4 (95% of mocks, 24 bins).
- REJECTED as the main cause: T_out < −3, or U > 8. Anything else: undecided. T_out > 0 alone is not support (stretch gives it too,
  and it follows largely from what is already known).

**Core** (HST, s_hst = 1.1 reference, one factor per ring). D_core = lnL(extra motion) − lnL(underestimated errors):
errors true: 2.5–97.5% = −13.6..+1.5; motion true: −0.6..+10.1.
- D_core > 1.5: not (only) errors. D_core < −0.6: not (only) extra motion. Between: undecided.
- Only if D_core > 1.5: S_ext = lnL(extended dark mass, a = 1′ or 2′) − lnL(black hole + cusp): BH true, 95% < 0.6; extended true,
  5% > −0.5 (1′), +0.5 (2′). S_ext > 0.6 disfavours the BH, S_ext < −0.5 disfavours the extended mass. Neither is a detection.
- Both verdicts must hold for King 5/2 and 6/1.5 as well.

**Found while preparing (affects BH limits):** `gcdf/mode1.py` joins the Bahcall–Wolf cusp at M_*(<r) = 2 M_bh. In a cored cluster
this is far outside GM/sigma0^2 (M4, 0.2–1%: 0.75–1.3′ against 0.07–0.34′), so the cusp is too big (0.5%: central
surface density x 4 at 0.1′) and it LOWERS the central dispersion. The tests use cusp_norm = (GM/sigma0^2 / r_infl)^(7/4), which then
gives slightly negative f (0.7% of the maximum at 1%). Not yet changed in mode1; earlier BH results with bh_mode="bw" need rechecking.

### 2026-12-14 — results of the two tests (criteria above, unchanged; sha1 in `logs/M4_hypothesis_prereg.sha1`)
`logs/M4_hypothesis_data.log`, `data/interim/NGC6121_hypothesis_*_data.json`. King 4.5/2.25 | 5/2 | 6/1.5:
- **Outskirts: UNDECIDED.** T_out = 16.5 | 16.2 | 17.8 (energy-only loss excluded: it gives < −3 in 95% of mocks), U = 0.4 | 1.8 | 0.1,
  but chi2(reach) = 45 | 42 | 50 against the limit 33.4; stretch 41 | 37 | 48, King 84 | 80 | 88 (24 bins). The direction matters,
  but none of the simple laws describes the counts. Post hoc: the misfit is an EXCESS of tangential stars at 0.45–0.75 v_esc
  (4.5/2.25, reach: 509 seen / 448, 241 / 211, 123 / 94) besides the missing fast radial ones (18 / 31).
- **Core: not (only) underestimated errors.** D_core = 5.8 | 6.5 | 6.4 (limit 1.5; extra motion true: 4.3 ± 3.0). High- minus
  low-error half: −0.02 (errors true: +0.031 ± 0.027). Tested: errors scaled in proportion to the quoted ones. A constant additive
  error would look like motion; only the HST–Gaia match (0.95–1.28) argues against it.
- **Core, shape:** S_ext = −1.04 | −0.97 | −1.01: below −0.5, so by the rule the extended mass (a ≥ 1′) is disfavoured.
  Weak: exp(1) in likelihood, 5% tail of the a = 1′ mocks, and it uses the ring profile already known. Scales < 1′ not tested.
  Best black hole 1.2–1.5% of M_stars (template linear in mass, f slightly negative): not a measurement.

### 2026-12-14 — cusp fixed; free-form f(E, L) built; gates for fake clusters (WRITTEN BEFORE THE RUN)
- `gcdf/mode1.py`: bh_mode="bw" now joins the cusp at k GM/sigma0^2 (q = 2, smallest k >= 1 with f >= 0); cusp mass 0.03–1 M_bh. Old
  version kept as "bw_2m". validate_mode1 53/53 (6 new checks in a cored cluster). The BH rows of the M4 mock study of 2026-12-08
  (Delta lnL −6 ... −589) measured mostly the oversized cusp: void, not yet rerun.
- `gcdf/freeform.py`: f = f0(E) × non-negative tiles (12 in ln r_c(E) × 5 in L/L_c), fixed potential; smoothness toward isotropy with
  strengths set by 5-fold cross-validation; counts fix the density beyond ~2′, a 5% prior inside. Equal weights reproduce the King
  lnL to 1.0 of 160,109; gradients exact.
- `scripts/freeform_run.py mocks`: 5 fake M4s for each truth (iso; tan = CL ra 3, alpha −1 at the same density; bh = 1%), v0 free
  (±5% parabola), other scales fixed at the truth.
Gates (all must pass before M4 is fitted):
  G1 iso: mean |T/R − 1| over mocks < 0.02 in every ring, and held-out gain over isotropic not above 2 SE in at least 4 of 5.
  G2 tan: mean T/R within 0.02 of the truth in every ring; held-out gain > 3 SE in all 5.
  G3 no invented BH: gain of the best BH over none < 2 in at least 9 of the 10 iso + tan mocks.
  G4 bh: gain > 2 and best mass within a factor 2 of 1% in at least 4 of 5.
Not tested by these gates: a wrong potential shape, segregation, underestimated HST errors.

### 2026-12-14 — free-form gates: ALL PASSED (`logs/M4_freeform_mocks_{iso,tan,bh}.log`, 15 mocks, ~4 min each, 3 at a time)
G1 mean |T/R − 1| <= 0.002, held-out gain never above 2 SE (−3.3 ... +2.8). G2 mean T/R error 0.001, 0.011, 0.004, 0.004 (rings 0–1, 2–6, 6–12,
12–20′), gains 5–13 SE. G3 largest BH gain 0.9 (0 of 10 invented). G4 best mass 1% in 5 of 5, gain 8–12. The three truths share random
seeds, so they are 5 independent noise realisations, not 15. One BH fit stopped without the convergence flag.

M4 reading rules (WRITTEN BEFORE THE RUN; potential King 4.5/2.25, then 5/2, 6/1.5, and 4.5/2.25 with s_hst = 1.3):
- "Free f is needed": held-out gain over isotropic > 3 SE.
- "f(E, L) is enough": count chi2 < 23.7 (14 rings) AND speed × direction chi2 < 33.4 (24 bins) AND HST ring factors within 2 sigma of 1
  with s_hst = 1.1. If one fails, say which: the assumptions behind f(E, L) in this potential are then at fault, or the data errors.
- Black hole: "preferred" only if the gain is > 5 in ALL four variants (mocks without one: < 1). Even then not a detection: compact
  dark remnants were not tested with the free f.

### 2026-12-14 — free-form f on M4 (`logs/M4_freeform_real.log`, `NGC6121_freeform_real.json`), read by the rules above
- **Free f needed: yes.** Held-out gain 75.9 ± 12.9 (5.9 SE) over isotropic. Fitted sigma_T/sigma_R 0.99, 1.00, 1.04, 1.09 (rings 0–1, 2–6, 6–12, 12–20′).
- **f(E, L) enough in this potential: no, all three checks fail.** (4.5/2.25 | 5/2 | 6/1.5 | s_hst 1.3) count chi2 100 | 89 | 66 | 98 (limit 23.7);
  speed × direction 50 | 45 | 43 | 50 (limit 33.4; isotropic 91 | 87 | 98 | 91); innermost HST ring still needs +10–11% (± 2%).
- **Outermost Gaia rings:** at 37′ and 52′ the stars called members need 1.17 ± 0.04 and 1.78 ± 0.10 times the model's dispersion, and the
  tiles at the edge go up to 22 times the reference. Either unbound / tidally heated stars or an imperfect field model. The King fits have
  the same misfit (1.21, 1.95). So these stars probably drove the r_t ≳ 85′ preference and the whole W0–g ridge.
- **Central mass:** gain 62 | 59 | 42 | 52 at mu = 2.5%, > 5 in all variants, so "preferred" by the rule, but NOT a black-hole result: it is still
  rising at the edge of the grid, v0 drops 5–6% to compensate, and the gain is ~6 times that of the 1% mocks. It says the mass must be more
  centrally concentrated than King (cooler at 6–13′, hotter inside 1′); dark remnants do that too. The gates used the right potential
  everywhere, so a false BH from a wrong potential was never excluded.
- Next (proposed): (a) repeat without stars beyond 25′; (b) scan a dark mass of free size a (0 = BH, 0.25–4′), first on mocks with a remnant core.

### 2026-12-14 — escaper tail: design and criteria (WRITTEN BEFORE ANY FIT WITH IT)
User's idea: instead of cutting the outer stars, a DF that goes smoothly from bound to unbound. Form (SPES, Claydon+2019, is g = 2):
  f = lowered isothermal(W0, g) + q × [1 + eps/eta²  for eps > 0;  exp(eps/eta²) for eps < 0],   stopped at 3 r_crit;  q = 1 − B.
In the free-form model the bracket is one extra tile; the bound tiles stay free. `gcdf/escapers.py`, `scripts/escaper_run.py`.
Already seen before writing this (a check of the input, no fit): stars 1–3 mas/yr from M4's motion, too fast to be members, are ~2 times
more numerous beyond 12′ than the field model says; in the 44–60′ ring this leaks ~10 stars into ~38 "members". The 1.8× misfit at 52′
is therefore partly the field. Correction, for all models: one more field Gaussian centred on the cluster's motion, uniform on the sky,
amount and width fitted ONLY to stars at 1.25–6 mas/yr and R > 20′ (> escape speed).
Pipeline: (1) parametric isotropic fit of W0, g, r0, v0, d, without (A) and with (B) the tail q, eta, so the edge can move; (2) free-form
tiles in each best potential, same penalties; error scales fixed.
Fake clusters, 5 noise realisations each: none = best King, right field; badfield = the same, but the true extra field is twice the one
assumed; esc = tail with ~2.5% unbound and r_crit ~ 42′ (de Boer+2019 for M4).
Gates (all must pass before M4 is fitted):
  E1 not invented: stage-1 gain of B over A < 5 and fitted unbound fraction < 0.5% in at least 9 of 10 none + badfield mocks.
  E2 found: gain > 10 in all 5 esc mocks; unbound fraction within a factor 1.5 and r_crit within 20% of the truth in at least 4 of 5.
  E3 no false anisotropy: free-form mean |T/R − 1| of branch B < 0.02 in every ring, every truth.
M4 reading rules:
  - "Escapers supported": gain of B over A > 10 and > 2 SE (paired per-star), in stage 1 AND stage 2.
  - "Outskirts repaired": needed/model dispersion at 37′ and 52′ within 2 sigma of 1, AND count chi2 < 23.7 (14 rings).
  - Report how much the field correction alone repairs. If B fails at 52′: tides / non-steady stars or the field.
  - The innermost HST excess is expected to remain; it is not a test of this model.

### 2026-12-14 — escaper gates: ALL PASSED (`logs/M4_escaper_mocks_{none,badfield,esc}.log`; 15 independent mocks, ~3.5 min each)
E1 9 of 10 (none 3 gained 7.5 with 0.08% unbound: numerical noise of ~±4 in lnL between tables, so gains < ~8 mean nothing). E2 stage-1 gains
38–81; unbound 3.0, 3.3, 3.4, 3.2, 3.9% for a true 2.5% (4 of 5 within 1.5×, but all high); r_crit 35–40′ for 42′ (all low, −11%).
E3 largest mean |T/R − 1| 0.010. Also: two esc fits ended 8 and 10 below the lnL of the truth (the search is imperfect; gains there are too
low). With the free tiles the gain is only 10–28: they absorb most of the tail. IMPORTANT: fitted WITHOUT the tail, the esc mocks run to
W0 2.7–3.2, g 2.5–2.7 and edges of 101–126′ (truth 42′): unmodelled escapers produce a false far-out edge and low W0.
Scope: spherical steady escapers only, right family; no tides, no segregation.
Fix before this run: a start with no tail was added (the first trial stopped in a local optimum below the nested model).

### 2026-12-14 — escaper tail on M4 (`logs/M4_escaper_real.log`, `NGC6121_escaper_real.json`), read by the rules above
- **Escapers supported: yes.** Gain 80.8 (SE 12.8) parametric, 58.6 (SE 9.4) with free tiles. W0 6.3, g 1.24, r0 2.09′, eta 0.36, r_crit 40.5′
  (21.8 pc), unbound 2.2–2.4%; de Boer+2019 SPES (counts only): 22.7 pc, 2.6%. The mocks say r_crit is ~11% too low, the fraction ~1.3× too high.
  The best model without the tail is W0 4.5, g 2.2, edge 98′: the pattern that unmodelled escapers produce in the mocks. So the earlier ridge
  (low W0, high g, r_t > 85′) was steered by them; the 2-sigma class of the CL grid should not be used.
- **Outskirts repaired: no, improved.** Needed/model dispersion at 37′ 1.15 ± 0.05, at 52′ 1.43 ± 0.10 (without tail 1.18, 1.59; King 1.22, 1.80;
  before the field correction 1.95). Speed × direction chi2 37.4 (limit 33.4; without tail 62). Count chi2 70 (limit 23.7; without tail 97).
- **Why the counts fail (looked at afterwards, not pre-registered):** 8 of the 70 come from inside 14′, 62 from beyond, where the field dominates. The
  models assume a uniform field. Stars at > 3 mas/yr from M4 (certain non-members) are not uniform: chi2 67 for 14 rings, +9% at 23–29′,
  −4.6% at 47–60′, quadrants differ by up to 1.7× (dust of the Ophiuchus region). So the count test was unfair to EVERY M4 model so far.
  Not covered by the gates: they had a uniform field.
- **Tangential bias stays:** T/R 1.057 (6–12′) and 1.088 (12–20′); single-mock scatter 0.01, bias < 0.01. Unlike NGC 288, escapers do not explain it.
- **Centre:** innermost HST ring still +8.3 ± 2.2% (was 9.9 without tail).
- Next (proposed): field density from the certain non-members (radius and angle), refit A and B, re-read the same rules; then the dark-mass scan.

### 2026-12-14 — uneven background: design and criteria (WRITTEN BEFORE THE FIT)
Background shape h(x, y) on the sky = exp(polynomial), order by cross-validation, fitted to the stars > 3 mas/yr from M4 (certain non-members) with the
completeness c(R); mean 1 over the area, then held fixed. Assumption: background stars with motions like M4's are spread the same way.
Seen before writing: members show no significant unevenness with angle (12–20′: 184–238 per octant), so no dust correction for members.
Pipeline, shapes, starts and penalties as in the escaper run. Fake clusters have the measured uneven background; h is re-measured in each.
  U1 none (5): with h measured, tail gain < 8 (the numerical noise found before) and unbound < 0.5% in at least 4 of 5. Also analysed with a
     flat background, for information: can unevenness fake escapers?
  U2 esc (3): gain > 10 in all, unbound fraction within 1.5× in at least 2 of 3.
  U3 count chi2 (free tiles) < 23.7 in at least 7 of 8.
M4 reading: the same rules as for the escaper tail ("supported", "outskirts repaired": 37′ and 52′ within 2 sigma AND count chi2 < 23.7). The first
run stays on record; this one replaces it because the flat background is shown to be wrong, not because of its result.

### 2026-12-14 — uneven-background gates: ALL PASSED (`logs/M4_escaper_mocks_uneven_*.log`)
U1 gains −3.6, 2.4, 3.1, −2.2, 3.7; unbound < 0.5% in 4 of 5 (one mock: 2.25% at NO gain, so a fraction means nothing without the gain).
U2 gains 55, 80, 60; unbound 3.4, 2.3, 3.1% for 2.5%; r_crit 39–40′ for 42′. U3 8 of 8 (count chi2 5–13). Flat background assumed on the same
five none mocks: no false escapers either (gains −3.5 … 3.7), but count chi2 39–60: the count misfit was an artefact, the escapers were not.

### 2026-12-14 — M4 with the uneven background (`logs/M4_escaper_real_uneven.log`), same rules. Replaces the flat-background run
- **Escapers supported: yes**, unchanged: gain 80.6 (SE 12.7) parametric, 57.9 (SE 9.3) free tiles. W0 6.28, g 1.24, r0 2.09′, r_crit 40.5′, unbound 2.2–2.4%.
- **Counts now fit:** chi2 13 for 14 rings with escapers (limit 23.7); 40 without (79 King); isotropic with escapers 30. First M4 model to pass.
- **Outskirts repaired: not fully** (rule needs all): dispersion at 37′ 1.15 ± 0.05, at 52′ 1.43 ± 0.10. Speed × direction 37.5 (limit 33.4).
  Looked at afterwards: in 44–60′ 12 stars lie at 0.4–0.8 mas/yr (3.5–7 km/s), the model expects ~1 member plus ~1–2 background. ~10 stars: stripped stars,
  binaries or local background structure; a spherical steady tail cannot give them.
- **Anisotropy unchanged:** T/R 1.056 (6–12′), 1.087 (12–20′). Robust to escapers and to the background.
- **What is left inside 14′ is one pattern:** stars too fast inside 1′ (+8.3 ± 2.2% at 0.35′), too slow at 5–9′ (−2 to −4 ± 1%): mass more concentrated
  than light. Error scales were fixed in this fit (s_hst 1.1).
- Next (proposed): dark central mass of free size on this base, first on fake clusters with a remnant core and no BH.

### 2026-12-14 — dark central mass of free size: design and criteria (WRITTEN BEFORE ANY RUN)
Model (`gcdf/darkcore.py`, `scripts/darkcore_run.py`): stellar density of the escaper fit held fixed; potential + Plummer sphere of mass mu M_* and
scale a (a = 0: black hole with a Bahcall-Wolf cusp); reference f by Eddington inversion, never decreasing with binding energy; free tiles +
escaper tail on top, penalties (3, 3). Free in every fit: tiles, tail amount, v0, d (prior), s_hst (prior 1.1 ± 0.15), field, cell fractions.
Grid: a = 0, 0.25, 0.5, 1, 2, 4′; mu = 0.5, 1, 2, 4, 7%. Then black hole + extended mass together, for the limit on the black hole:
mu_bh = 0.25, 0.5, 1, 2, 4% × (nothing, or a = 0.5, 1, 2′ with mu = 1, 2, 4%).
Fake clusters (M4's escaper model; stellar density refitted WITHOUT dark mass as for M4; uneven field):
  none (4); hsterr (3): no dark mass, true s_hst 1.25 (upper end of the cross-match); core (4): 3% in a = 0.8′, no BH; bh (4): 1% BH.
Gates:
  D1 no false dark mass: best gain < 4 in at least 6 of 7 (none + hsterr).
  D2 found: gain > 5 in at least 3 of 4 core AND 3 of 4 bh; mu within a factor 2 at the best point in at least 3 of 4 each.
  D3 the limit is honest: 95% upper limit on the BH (ln L within 1.35 of the best, extended mass free) >= the true mass in at least 14 of 15.
  D4 type (decides only what may be said): separable if core mocks prefer extended over BH by > 2 in at least 3 of 4 AND bh mocks keep the BH
     within 2 of the best in at least 3 of 4.
M4 is fitted only if D1–D3 pass. Reading: "extra central mass" if gain > 10 and > 2 SE; a TYPE is named only if D4 passes and the same > 2
difference holds in M4; the BH limit is always quoted with the extended mass free. Also report whether the HST excess and the 5–9′ deficit go.

### 2026-12-14 — STATISTICAL STANDARD, and audit of the escaper results (user: be more robust and precise about methods and stated results)
From here on:
  S1 Every headline test has a null distribution from fake clusters drawn from the fitted model and sent through the FULL pipeline (refit included):
     p = (1 + k)/(1 + n). Where none of n exceeds the data, say "p < 1/(n+1)", not a sigma.
  S2 Estimates are corrected for the bias seen in mocks; the error is the mock scatter (with Student t for few mocks), not a curvature.
  S3 No textbook chi2 limits: the limit is the 95th percentile of correctly specified, refitted mocks.
  S4 Several tests of one question: Holm correction. State how many were made.
  S5 Pass rates with their 95% Clopper-Pearson limit. Limits on masses: measured coverage, in truths with AND without the mass.
  S6 Every statement is marked "pre-set" or "looked at afterwards". Repeated analysis of M4: the same data suggested the models, so significance is
     not independent evidence; an untouched cluster (NGC 288, NGC 3201) is the independent test.
  S7 Numerical noise of ln L is measured (scatter of nested fits that should be equal) and smaller gains are not interpreted.
Audit (25 mocks): escapers gain 80.6 against ≤ 7.5 in 16 mocks without (p < 0.06 by counting; 22 times the null scatter of 3.6). Unbound 2.41% raw,
mocks read 1.29× high → 1.9 ± 0.4%. r_crit 40.5′ raw, read 0.91× → 44.4 ± 2.0′. T/R − 1: −0.007 ± 0.002, 0.009 ± 0.005, 0.059 ± 0.009,
0.091 ± 0.012 (rings 0–1, 2–6, 6–12, 12–20′; none of 25 isotropic mocks above 0.021 and 0.033 in the last two): solid, given the error model.
Count chi2 13.4: correct models give 4.8–23.1, p = 0.19: fine. Speed × direction 37.5: the limit 33.4 belonged to the King test; for 24
bins p ~ 0.04 by the textbook, not calibrated: borderline, "fails" was too strong.

### 2026-12-14 — dark central mass: criteria REVISED by the standard above, before any mock had run (replaces D1–D4)
Same model and grid. Fake clusters: none 40 (bootstrap null: M4's escaper model), hsterr 12, core 12 (3%, 0.8′), bh 12 (1%).
  C1 size: the 95th percentile of the gain in `none` sets the threshold G95. False rate in hsterr above G95: at most 3 of 12.
  C2 power: gain > G95 in at least 9 of 12 core and 9 of 12 bh.
  C3 coverage: 95% upper limit on the BH (extended mass free) >= the truth in at least 11 of 12 bh mocks; and >= 0 trivially elsewhere; median limit
     in none/core/hsterr quoted as the sensitivity.
  C4 type: D = ln L(best extended) − ln L(best BH). Separable if the D distributions of core and bh overlap by < 10%.
M4 only if C1–C3 pass. Reading: gain against `none` (p) and against hsterr; a type only if C4 passes AND M4's D is outside the 95% range of the other
type, tested with mocks drawn from M4's own best BH and best extended models (second stage, 2 × 20). BH limit with extended mass free, with its
measured coverage. Ring residuals (0.35′ HST; 6.7′, 9.4′ Gaia) compared with the same rings of refitted mocks, Holm over the three.

### 2026-12-14 — dark central mass, 76 fake clusters: C3 FAILS, so M4 is NOT fitted (logs/M4_dark_{none,hsterr,core,bh}_s*.log)
  C1 pass: G95 = 0.85 (40 none; gains 0–1.4). hsterr above it: 1 of 12 (95% CP 0–38%).
  C2 pass: core 12 of 12 (gains 7.6–15.7), bh 12 of 12 (2.3–11.4) above G95 (CP 74–100%).
  C3 FAIL: BH 95% limit >= 1% in 10 of 12 bh mocks (CP 52–98%), 11 needed. Misses: seeds 4006 (0.76%), 4100 (0.84%); 4002 passes by a hair (1.005%).
     Sensitivity, median limit: none 0.43%, hsterr 0.45%, core 0.99%.
  C4 FAIL: D core 0.3 to 3.5, bh −3.8 to 0.9. "Overlap" was not defined in advance; 2 of 12 core lie in the bh range, 3 of 12 bh in the core range.
Looked at afterwards:
  - 10 of 12 does not show the limit is wrong: a true 95% limit gives <= 10 of 12 in 12% of cases. It does not show it is right either. 12 mocks were too few.
  - The BH grid is coarse (1% then 2%, ln L falls by 10–20 between) and the limit is interpolated linearly: biased low. Spline or pchip gives a median
    1.19–1.24% instead of 1.07% in bh, but the same 2 misses: not the cause.
  - ln L at the true 1% is 2.5 and 1.7 below the maximum in the two misses (limit: 1.353). Raising the limit to cover these same mocks would be circular.
  - core: the best mass is 2% in 12 of 12 (truth 3%), size 0.25–0.5′ (truth 0.8′); s_hst 1.27–1.45 without the mass, 1.02–1.17 with it.

### 2026-12-15 — C3 retest, set BEFORE running (user approved: 40 new bh mocks, M4 only if >= 36 pass)
Same 1% BH truth, model, error model, s_hst 1.1, drop 1.353, linear interpolation — only the BH grid is finer:
0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2, 4% (`--fine`). Seeds 5000–5039, fresh. Earlier 12 bh mocks are NOT pooled in.
  C3': limit >= 1% in at least 36 of 40. (A correct 95% limit passes 95% of the time; 85% coverage passes 26%; 80% passes 8%.)
If C3' passes, M4 is fitted with the same `--fine` grid (C1, C2 stand from the 76). If it fails, M4 is not fitted.

### 2026-12-15 — C3 retest STOPPED at 13 of 40 (user approved): a fault in the dark-mass model, found while looking at the results
Results at the stop (looked at, not a test): 10 of 13 limits >= 1%. 5022 gave 0.15% with a 2% extended mass at 0.5′ the best fit.
Cause (gcdf/darkcore.py): an extended mass alone makes the Eddington f negative (−0.55 of its peak at 2%, 0.5′) and it was clipped; ANY point
mass switched instead to a Bahcall–Wolf cusp whose strength k was raised in steps of 2^(1/4) until f >= 0. A 0.25% BH on that extended mass got
k = 2.8 and a cusp of 0.08% of the cluster, 3× the BH. So M_bh → 0 did not return the model without a BH, and ln L was jagged in M_bh
(drops of 1–2 next to the maximum; 1.353 sets the limit). It also affects the earlier 12 bh mocks (4001: 5.69, 4.70, 5.14, 6.62).
Fix: cusp_k = 1 always (influence radius G M_bh/σ²), remaining f < 0 clipped as for an extended mass. f now goes smoothly to the no-BH f.
For a 1% BH alone k was already 1, so the fake clusters themselves are unchanged; the fits of them change. cusp_k=None keeps the old code.
Consequence: every result using a point mass (C1–C3, the BH part of C4) came from the faulty model and must be redone; the 13 stopped mocks are discarded.
Check after the fix (scripts/darkcore_check.py, logs/M4_dark_check_{4001,4001e,5022}.log): ln L in M_bh (0–2%, steps 0.1–0.25%) is smooth in
all three scans, alone and on an extended mass; starting the fit from the no-mass solution or from the neighbouring mass agrees to 0.01; all
fits converge. 4001 (1% BH): maximum 6.62 at 1%, where the old code had a dip. s_hst falls steadily with M_bh (1.31 → 0.93): BH and HST error scale trade off.
Second bias found (looked at afterwards): the BH profile at M_bh = 0 maximises over the full extended grid (sizes 0.25–4′, 0.5–7%), at M_bh > 0
only over 9 extended masses (1, 2, 4% × 0.5, 1, 2′). The profile is therefore taken over a smaller set away from 0, which pushes limits low.
Fair profile (darkcore_run.profile_bh): at every M_bh (0 included) the extended mass is chosen from the same set — none, or MU_GRID × sizes 0.25–4′ —
by a hill climb over grid neighbours from the previous best and from none. Fine BH grid 0.25–2% in 0.25% steps and 4%.
Pre-flight (scripts/darkcore_preflight.py, logs/M4_dark_preflight_{bh,none,core}.log; seeds 9001/9101/9201, never used in a test):
  time: 518 s (none), 952 s (core, bh); 3.6–3.8 s per fit, 3 in parallel.  Profiles: no dips in any.  Hill climb against all 26 extended
  masses at M_bh = 0, 0.5, 1, 1.5%: largest miss 0.02.  Fits converged.  Recovery: bh best 1% (truth 1%), limit 1.28%; none: no mass, limit 0.32%;
  core: best 2% at 0.5′ (truth 3%, 0.8′), BH limit 1.02% though no BH. At large M_bh the profile takes a 7% mass at 4′ (grid edge): harmless, it lowers the profile there.

### 2026-12-15 — dark central mass, FULL RERUN with the fixed model: criteria set BEFORE running (user approved: run, fit M4 only if C1–C3 pass)
Code: gcdf/darkcore.py cusp_k = 1; scripts/darkcore_run.py profile_bh (fair), `--fine` BH grid. All earlier dark-mass mocks are discarded.
Fresh seeds: none 11000–11039 (40), hsterr 12000–12011 (12, s_hst 1.25), core 13000–13011 (12, 3% at 0.8′), bh 15000–15039 (40, 1%).
  C1 size: G95 = 95th percentile of gain in none. hsterr above G95: at most 3 of 12.
  C2 power: gain > G95 in at least 9 of 12 core and at least 30 of 40 bh.
  C3 coverage: 95% BH limit (drop 1.353, linear between grid points) >= 1% in at least 36 of 40 bh.
  C4 type: D = gain_ext − gain_bh. Separable if at least 11 of 12 core have D above the 95th percentile of D in bh.
M4 (same code, `--fine`) only if C1–C3 pass. Type named only if C4 passes and the second-stage mocks agree (needs separate approval).
Interrupted: last output 15:07, computer restarted 16:57. 12 of 104 done (bh 15000–2, 15010–2, 15020–2, 15030–2) and kept. The other 92 resumed with the
same code, seeds and criteria (bh logs now start at 15003, 15013, 15023, 15033). The mocks are independent by seed, so the interruption does not affect the test.
Second start at 16:59 stopped by the user after a minute, to make the code faster. Changes (model, 95% rule, seeds and criteria C1–C4 unchanged):
gradient in (v0, d, s_hst) from the 61 tiles collapsed to one component (same to rounding); fits start from the neighbouring solution, bounds kept fixed;
scans in mass stop 3 (was 12) below their maximum; star tables not kept. Test set beforehand: ln L within 0.05 and limits within 0.0002 of the old
code on bh 15012, 15030, 15031: ln L agrees to 0.001, the three limits are the same; 1069 → 245 s per cluster. So the 12 finished clusters are kept.
Batch: scripts/darkcore_batch.py (data/interim/NGC6121_dark3/, one file per cluster, resumable). It stops at the 5th bh limit below 1%: C3 has then failed.
RESULT of the full rerun (104 of 104, no errors; logs/M4_dark3_batch.log; `darkcore_batch.py --tally`), written before M4 was fitted:
  C1 pass: G95 = 0.698 (none, gains 0–1.4); hsterr above it 1 of 12.   C2 pass: core 12 of 12 (gains 5.8–16.3), bh 40 of 40 (2.2–16.9).
  C3 pass: limit >= 1% in 37 of 40 (misses 15006 0.92%, 15012 0.90%, 15030 0.98%), 36 needed.
  C4 FAIL: 95th percentile of D in bh 1.01; 10 of 12 core above it, 11 needed. So no type (BH or extended) may be named for M4.
  Median limit: none 0.35%, hsterr 0.40%, core 1.04%, bh 1.27%.

### 2026-12-15 — M4 with a central dark mass (pre-set test, C1–C3 passed; logs/M4_dark3_real.log, data/interim/NGC6121_dark_real_fine.json)
Pre-set: gain 21.2 (star-to-star SE 4.9); 0 of 40 none reach it (max 1.4): p < 1/41. 0 of 12 hsterr (max 2.8). Best on the grid 2% (about 1500 Msun of
  7.7e4) at 0.25′ (0.13 pc); core mocks read the mass low (3% → 1–2%), so this is not a corrected mass. 95% BH limit 1.58% (about 1200 Msun), extended mass free.
  Type: not named (C4 failed).
  Rings, M4 refit against the 52 core+bh refits: 0.35′ HST 1.019 (mocks 1.004 ± 0.017): the excess is gone. 6.7′ 0.977 (1.000 ± 0.010) and
  9.4′ 0.979 (1.004 ± 0.008): 0 of 52 as far off, p = 1/53 each, 0.057 after Holm over three: not settled.
Looked at afterwards, limits of the statement:
  - Without the mass M4 wants s_hst 1.53; hsterr used 1.25 and fitted 1.08–1.25, so errors as bad as 1.5, or rising to the centre (crowding), are NOT tested.
    4.0 of the 21.2 is the prior on s_hst (1.1 ± 0.15). With the mass s_hst is 1.18.
  - M4's gain is above every mock (max 16.9); the coverage of the limit was measured only at a true 1%.
  - BH alone: 18.1 at 1%, 18.8 at 2%, not fitted alone between (the profile allows up to 21.8 at 1.5%), so D = 2.3 partly reflects the coarse grid.
  - The profile is flat from 0 to 1.5%: no BH (21.2) is 1.6 below the best (22.75, 1% BH + 1% at 0.25′): no evidence for a point mass in addition.

### 2026-12-15 — BAD HST ERRORS: can they fake M4's gain of 21.2? Set BEFORE running (user approved 40 clusters)
No dark mass in the truth; analysis identical to M4's (prior on s_hst 1.1 ± 0.15, `--fine` grid). Two kinds, 20 each:
  hst155 (seeds 16000–16019): all true HST errors 1.55 × the catalogue.   hstrise (17000–17019): S(R) = 1.1 + 1.9 exp(−(R/0.8′)²): 2.7 at 0.35′, 1.1 outside
  (2.6 in the innermost ring is what errors alone need there, see above).
  H1 per kind: p = (1+k)/(21), k = number with gain >= 21.2. k = 0 in both: errors of these two kinds are disfavoured as the cause (p < 1/21 each).
  k >= 1 in either: the M4 signal may not be claimed as mass. Also reported: s_hst and the innermost ring without a mass, against M4 (1.53, 1.077),
  to see whether the clusters are as bad as M4; if they are not, k = 0 proves less.
Pre-flight on seeds 9301 (hst155) and 9401 (hstrise), never used in the test.  Run: scripts/darkcore_batch.py --hst
Generator check: per-star path = old path at constant scale; added noise as asked; Gaia and LOS unchanged. Pre-flight clean (no dips, largest miss 0.02,
converged; 91 and 217 s). hst155 9301: gain 0.0, s_hst 1.30. hstrise 9401: gain 9.0 at 1% BH though no mass, s_hst 1.52 (M4 1.53).
Direct evidence (looked at before the run, not part of H1): 460 stars in both catalogues, HST − Gaia differences: s_hst 1.24 ± 0.09 (R < 0.6′, n 52),
1.28 (0.6–1′), 1.06 (1–1.5′), 1.34 (> 1.5′); Gaia errors × 1.3 lower these by 0.05–0.07. No rise to 2.6, but these stars pass Gaia's quality cuts (less crowded).
RESULT (40 of 40, all converged, 44 min; logs/M4_hst_batch.log; `darkcore_batch.py --hst --tally`):
  H1: hst155 0 of 20 reach 21.2 (max 1.9, median 0.3), p = 1/21. hstrise 0 of 20 (max 13.8, median 5.4), p = 1/21. Both kinds disfavoured as the sole cause.
  As bad as M4? hstrise yes: innermost ring 1.088 ± 0.017 without a mass (M4 1.077), s_hst 1.41, up to 1.54 (M4 1.53). hst155 no: s_hst 1.33 (1.18–1.52; the
  prior pulls it down), ring 1.015, so it shows mainly that a uniform factor makes no central signal.
Looked at afterwards:
  - Rising errors DO give false detections: 20 of 20 above G95 = 0.698, 18 of 20 best fitted by a BH of 0.5–1% where there is none. The p < 1/41 against `none` assumes
    the errors do not rise inward; a small signal (gain up to ~14) could not be claimed without knowing the errors.
  - M4's excess is wider: rings at 0.63′ and 0.87′ 1.054 and 1.037 (hstrise 1.036 and 1.003 ± 0.022). A wider rise was not tested; it would need s_hst well above the
    cross-match at 0.6–1′ (1.28 ± 0.08), unless crowded stars, which Gaia's cuts remove, are worse.
  - A real mass plus some inward rise is not tested: the mass of M4 (2%) could be overestimated.

### 2026-12-16 — Coarse-grained comparison (user: blur the model's predictions to the data's resolution, instead of inventing error models for M4)
scripts/coarse_compare.py, logs/M4_coarse.log, data/interim/NGC6121_coarse.json, figures/fitstar/NGC6121_coarse.png. Not pre-set: exploratory, no mocks refitted.
Method: each model → velocities at every real star's place with its errors (and field stars) → counts in cells ring × speed × direction, against the data. Stellar
  density, tiles and penalties as before. s_hst FIXED from 460 stars in both catalogues (Gaia scale and outliers marginalised): 1.057 ± 0.058, 95% upper 1.148;
  Gaia scale there 2.0, as c_gaia gives. These stars pass Gaia's cuts (less crowded). Self-test on data from the model: chi2 = number of free cells.
Star by star, s_hst fixed 1.06 (1.15): gain 29.6 (27.2) at 2%, 0.25′; BH alone 27.9 (24.4) at 2%; 0.5′ 27.2 (24.5); 1′ 26.4 (23.9) at 4%. Size/type not determined.
Coarse, main layout 6 speeds × 3 directions, s_hst 1.06: HST chi2 125 → 101 / 102 (p 0.063 → 0.52), Gaia 194 → 178 / 136, LOS 39 → 39 / 30; gain 19.2
  (HST 11.4, Gaia 7.8, LOS 0.0). 8 speeds only: HST 80 → 52 / 42 (p 4e-4 → 0.14), gain 20.3. Total gain over the four layouts and both scales 11.8–21.2.
  p not corrected for fitted parameters (a good fit looks slightly too good) nor for the choice of layout.
  The HST gain sits inside 0.75′: 3.5 sigma too many of the fastest eighth of stars in each of the two inner rings without a mass; 1.0 and 2.1 with it.
  Found: the Gaia misfit is largest at 54–60′ (chi2 65 / 17, same with or without the mass; one cell +6.4 sigma). It is NGC 6144, 57.5′ from M4: 147 Gaia stars
  within 4–6′ of its centre share its proper motion (90 of 114 inside 2′). It is in the field sample of every M4 Gaia fit so far. Not yet masked; M4's
  own stars move ~19 mas/yr differently, so the effect on the central mass should be small, but the outer field, counts and r_crit need a refit to check.
  Without that ring the with-mass Gaia chi2 is 113 / 119.

### 2026-12-16 — Back to the brief: docs/BRIEF.md holds both texts word for word, the logic, and the status of every part
Drift found: (1) the dark-matter limit at large r has not been set for M4; (2) anisotropy has not been varied on M4 at fixed ρ(r); (3) the centre has not been varied.
NGC 6144 cut out (user approved): circle of 8′ at (49.0′, 30.1′), 523 of 39,950 Gaia stars, 137 arcmin² (Monte Carlo 138); `--mask` in escaper_run, darkcore_run, coarse_compare.
RESULT of the cut (logs/M4_mask_{escaper,dark,coarse}.log; *_mask.json; figures/fitstar/NGC6121_coarse_mask.png), before → after:
  escaper gain 80.6 → 81.1; unbound (raw) 2.41 → 2.43%; r_crit (raw) 40.5 → 40.5′; T/R 6–12′ 1.056 → 1.056, 12–20′ 1.087 → 1.088.
  central mass: gain 21.2 → 21.3 (SE 4.9), still 2% at 0.25′; 95% BH limit 1.58 → 1.58%.  s_hst fixed 1.06: gain 29.6 → 29.8.
  blurred cells (6 × 3, s_hst 1.06), no mass → mass: HST 123 → 99 / 102, Gaia 159 → 149 / 136 (was 194 → 178), LOS 41 → 41 / 30; outermost Gaia ring 65 → 22 / 17.
  Gain in cells 11.5–19.3 over four layouts and both error scales. NGC 6144 was the Gaia misfit; it did not touch the M4 results.
CHECK of "hold ρ(r)" (s_hst 1.06): surface density of the fitted f over that of the stars that make the gravity, equal totals:
  no mass 0.92, 0.91, 0.91, 0.95 at 0.1, 0.6, 1, 2′ and 1.07 at 8–12′;  with 2% at 0.25′: 0.99, 0.96, 0.95, 0.95 and 1.06.
  So the free tiles do not hold ρ(r): without a mass, the stars inside 1′ are about 9% too few for the gravity they are given. The "no mass" model already has some unexplained
  central gravity. The clean test is the brief's: ρ(r) fixed, anisotropy varied by Cuddeford–Louis, the same stars giving density and gravity.

### 2026-12-16 — rho(r) FIXED from star counts, Cuddeford–Louis anisotropy on M4 (user approved: build, check on a few models). THE CENTRAL DARK MASS LARGELY GOES AWAY
Code: gcdf/clcore.py, scripts/fixed_rho.py (`density`, `few`), scripts/fixed_rho_scan.py. Logs M4_fixed_rho_{density,ext,few}.log. Exploratory, nothing calibrated on mocks.
* FAULT in all earlier M4 models: their core density was wrong. The Gaia counts used start at 2.07′; inside, rho was an extrapolation with half-density radius
  1.97′ (projected). HST counts (F606W 14–19, 3463 stars, R < 1.6′, uniform in angle in all 7 rings) over that model: 1.56, 1.45, 1.31, 1.16, 1.06, 0.87, 0.86, 0.75
  (chi2 174 / 7). Gaia's raw G < 19 counts show the same steep core. The catalogue core radius is 0.84′.
* New rho(r), counts only (velocities used for membership only): W0 8.08, g 1.54, r0 0.99′, half-density radius 1.00′, r_crit 30.1′, unbound 5.3%; independent starts agree.
  chi2 HST 2.4 / 7, Gaia 8.9 / 14 (old density 174 and 30).
* Anisotropy at that rho(r), s_hst 1.057, stars = gravity. Gain over isotropic: ra 3 r_h, alpha −2: 63; ra 2, −1: 60; ra 5, −3: 56; ra 1, −0.5: 55. Radial (alpha +0.25): −7 to −116.
  Best T/R 1.00, 1.03, 1.09, 1.14 in the four rings: isotropic inside, tangential outside. ra and alpha trade off along a ridge; ra 5, alpha < −3 not tried.
* Central mass, gain in ln L:              BH 0.25%  0.5%  0.75%   1%   1.5%  | 0.25′: 0.5%  1%   2% | 1′: 1%  2%
    old rho, isotropic                        9.9   17.4  23.5   27.7   28.4 |        15.0 23.4 25.8 |   14.5 22.8
    new rho, isotropic                        2.5    3.3   1.5   −4.4  −34.0 |         2.8  0.9 −13.3 |  −0.8 −3.9
    new rho, best anisotropy                  3.8    6.0   6.2    2.4  −22.1 |         4.9  5.2  −5.1 |   1.7  1.0
  Star-to-star SE at 0.5–0.75%: 3.4–5.0. So most of the old signal was the wrong rho. What is left (6, at 0.5–0.75%) is not a detection. ln L falls 1.353 below its
  maximum near 0.85% (finer tables raise the gains by 0.6–1.8 and move this by < 0.02%; uncalibrated; replaces 1.58%, which rests on the wrong rho).
* Blurred cells, best anisotropy, no mass: HST 108 / 102, Gaia 156 / 136, LOS 40 / 30. Isotropic Gaia 223. With 1% BH: HST 95, Gaia 154.
* Faults found and fixed on the way: the first v0–d optimiser stopped early (gave −18 for a 1% BH where the scan gives −8; now three starts agree to 0.01); a dark mass changed the
  fixed density by 2–4% through the escaper tail; CL is singular at the escape energy (energy now counted from the top of the unbound stars). Models that miss rho by > 2% at 1–25′ are rejected.
* Superseded, must be redone with the new rho: the dark-mass mocks and M4 fit, the bad-HST-error mocks, the 1.58% limit, unbound fraction and r_crit. The T/R result survives.
* Open: errors of rho itself; the bright stars are assumed to trace all the mass (segregation: heavy remnants would be more central); HST centroid of the counts is ~3″ from the catalogue centre
  (rough, no error from simulations); Gaia 156 / 136 not explained.

### 2026-12-16 — Check clusters for the fixed-rho BH limit (user approved: one of each type). NOT PASSED: the limit is too low when rho has errors
Code: gcdf/fastfix.py (same results as the slow steps: solver to 6e-5, field fit to 1e-4; velocity fit 13 → 3 s), scripts/fixed_rho_{mocks,errors,joint,truthtest}.py.
Logs M4_fixed_rho_{check,errors,joint}.log (truthtest: printed only, numbers below). One cluster per type, so nothing here is a calibration.
* M4 with the fast code: same as before (BH gain 5.6 at 0.5%, limit 0.83%). Best ra is 5 r_h, alpha −4.6, only 1.2 above ra 3, alpha −2; ra 5 is the edge of the grid.
* 95% limits:                      true BH 0 (20001)   0.5% (20002)   1% (20003)   M4
    rho fixed at counts-only fit        0.45              0.66          0.83        0.84     <- misses the 1%
    same, s_hst free (prior 0.058)      0.44              0.67          0.84        0.85     <- s_hst is not the cause
    true rho                            0.39              0.80          1.02         –       <- rho is the cause
    rho free within counts (1 step)     0.45              0.72          0.88        0.91     <- still misses
* Anisotropy recovered in all three (outer T/R 1.135, 1.145, 1.159; truth 1.139).
* Why the joint fit is not good enough: it takes ONE step from the counts-only density, using a parabola for the velocity part. In 20003 the joint ln L from the fitted to the true density
  at 1% goes 0, −2.7, −5.2, −2.0, −1.0: a valley, so a second solution near the truth was not searched. In M4 the predicted gains are wrong (10.2 against 3.4 at 0.75%).
* 20003 is also an unlucky draw: counts alone put the true rho 5.8 in ln L below the best (p about 4% for 5 parameters).
* So M4's 0.85% (or 0.91%) is NOT a 95% limit yet. Needed: full joint maximum over rho, alpha, v0, d from several starts, then the same three clusters, then the full set.

### 2026-12-16 — 47 Tuc profile checks rerun with the current code

Rerun of `scripts/multimass_check.py` and `scripts/rotation_anisotropy_check.py` (NGC104) to redraw their figures;
the stored tables were older than the code. They replace the numbers of the two entries above on these checks.
* Multi-mass: chi2 changes by up to 4%, because white dwarfs below 0.5 Msun are now included (~3% of the mass).
  Best multi-mass 1969 (W0=6, i=50) against single-mass 1153 (W0=8.5, i=50); distances move by <= 0.005 kpc.
* Rotating families: 27 of 276 fits improve, all in "CL tangential + tanh" and "King + tanh"; in the old table their
  scale radius was stuck at the same value whatever the inclination. Best CL tangential 4561 -> 3247. The best fits
  of the other families, and the order of the families, are unchanged (King + tanh 1024, differential + CL radial 1114).

### 2026-12-17 — Free cusp, central anisotropy and flexible core density built and tested (no fits)
User asked for these after the BH limit failed (2026-12-16). Theory and results: THEORY.md §23. Code:
* gcdf/df.py h_two_radius, gcdf/clcore.py CLForm(r_in, beta_in, cusp_k, cusp_gamma, plus f() and moments());
* gcdf/darkcore.py and gcdf/mode1.py (cusp slope gamma);
* gcdf/flexcore.py (core correction, projection);
* scripts/fixed_rho.py Counts.shape and Counts.lnl (base, model).

With the new options off, the tables equal the old code to 3e-13.
Tests: tests/validate_flexcore.py 41/41 (31 s); tests/validate_mode1.py still 53/53.

Findings:
* Anisotropy inside the cusp is allowed only if beta_in < gamma - 1/2; the boundary sits exactly where theory puts it.
* Radial anisotropy near a flat core is forbidden by f >= 0 (r_in 0.3 r0, beta_in 0.3), but allowed from r_in = 1 r0.
* Keep beta_in <= 0.5: beyond that the inversion is unreliable.

Next, needing approval and a pre-flight: the joint fit over density, cusp and anisotropy at each BH mass, on the three check clusters, then M4.

### 2026-12-17 — Fast Jeans fit replaces the distribution-function joint fit for the mass question
After the user asked why progress was slow (the joint DF fit needed hours per profile and its optimiser kept failing
the pre-flight; the P5 rerun was stopped), and pointed to Vitral et al. 2022, the mass question moved to Jeans models
(THEORY §24). Code: scripts/jeans_prep.py (per-star arrays cached in data/interim/jeans_<tag>.npz, 18 s for M4 and the
three fakes), gcdf/jeans.py, gcdf/jeanslike.py, scripts/jeans_fit.py (profile, timing, mcmc). Tests:
tests/validate_jeans.py 19/19. Speed: one maximisation 3.4 s (was 52 s with numerical gradients, ~35 min with the
DF joint fit). Starts agree to <= 0.02 in ln L at almost every mass.

Black-hole profiles (extended dark mass held at 0), logs/jeans_profile_mu_*.log:

| data | truth | best | 95% limit | lnL(best) - lnL(0) |
|---|---|---|---|---|
| fake 20001 | 0 | 0.5% | 0.87% | 1.4 |
| fake 20002 | 0.5% | 1.0% | 1.38% | 5.0 |
| fake 20003 | 1% | 1.0-1.25% | 1.56% | 12.9 |
| M4 | ? | 1.25% | 1.70% | 7.5 |

M4 extended dark mass (black hole held at 0): best 2% of M* (scale free), limit 2.7%, lnL 8.4 above none,
0.9 above the best black hole. M4 fit: beta_0 ~ 0, beta_inf ~ -0.5 (tangential outside ~11'), D = 1.80-1.81 kpc,
M* = 7.6e4 Msun.

All three limits lie above the truth, but in 2 of 3 fakes the best value is ~0.5% too high; with three fakes the
coverage and this bias are not measured. M4's 1.25% must not be read as a detection before a calibration batch.
Next (needs approval): ~30 fakes (0, 0.5, 1%) for coverage and bias; MCMC on M4; then the DF check of f >= 0 for
the allowed models.

### 2026-12-17 — Calibration batch of the Jeans black-hole limit: 33 fakes, all limits above the truth
30 new fakes (seeds 20101-20130, 10 each at 0, 0.5, 1% of the stars; scripts/jeans_calib.sh, ~35 min) plus the
three earlier ones. Summary: scripts/jeans_calib_summary.py -> data/interim/jeans_calibration.json,
r_updates/figures/jeans_calibration.png.

| truth | n | limit >= truth | mean best - truth (sd) | mean 95% limit | median lnL gain over mu=0 |
|---|---|---|---|---|---|
| 0 | 11 | 11 | +0.14% (0.17%) | 0.56% | 0.0 |
| 0.5% | 11 | 11 | +0.18% (0.36%) | 1.12% | 3.9 |
| 1% | 11 | 11 | +0.16% (0.20%) | 1.70% | 10.7 |

* Coverage 33/33 (expected 95% +- 4%): the limit is valid here and somewhat conservative.
* Best values ~0.15% high on average (the Gaussian velocity distributions and the grid step of 0.25% both contribute).
* Gain lnL(best) - lnL(0) in the 11 no-black-hole fakes: 0 to 1.3. M4: 7.5. So M4 needs extra central mass beyond
  what this model gives without it; whether it is a black hole or remnants is not decided (the extended dark
  mass fits M4 as well, THEORY §24). Not calibrated yet: fakes with an extended dark mass, and fakes with mass
  segregation (the most likely non-black-hole source of such a signal).

### 2026-12-17 — MCMC of M4 (Jeans, black hole only)
scripts/jeans_fit.py mcmc real --steps 5000 (48 walkers, flat priors, burn-in 1667; now checkpointed to
data/interim/jeans_real_mu_mcmc.h5 and resumable; the first attempt was lost at step 4000 when the laptop restarted).
Results: data/interim/jeans_real_mu_mcmc.json, logs/jeans_mcmc_real_mu.log. Acceptance 0.24; autocorrelation times
200-250 steps, so the kept 3333 steps are ~13 tau (~600 independent samples): fine for medians and 95% quantiles,
marginal for the tau estimate itself (emcee suggests 50 tau).

| quantity | median and 68% interval |
|---|---|
| black hole mu | 1.26% (+0.34 / -0.31); 95% upper 1.82%; 2.5% quantile 0.66% |
| M* | 7.6e4 Msun (+-3.6%) -> M_bh ~ 960 +- 250 Msun, 95% upper ~1390 Msun |
| D | 1.804 +- 0.012 kpc |
| beta_0 (centre) | -0.03 (+0.03 / -0.04) |
| beta_inf (outside) | -0.71 (+0.22 / -0.68) |
| x_a | 16' (11'-40') |

Agrees with the profile (best 1.25%, 95% limit 1.70%; the MCMC limit is higher as expected with a flat prior).
The interval excludes zero, but this says extra central mass, not a black hole: an extended dark component fits
as well, and the calibration has no fakes with mass segregation yet.

### 2026-12-17 — Whole plan run (user: "Run all of this, go through the entire research plan"): cusp fixed, f >= 0, dark matter, segregation
**Cusp and f >= 0.** The exact DF check (scripts/jeans_df_check.py) showed f < 0 for the fitted cusp slope gc = 0.55;
a scan gave f >= 0 only for gc >= 0.75 (THEORY §24.1), so gc is now bounded below by 0.75. The black-hole profiles
were rerun (real + 33 fakes; gc >= 0.55 outputs archived in data/interim/jeans_v2/, first round in jeans_v1/).
* Calibration: coverage 33/33; mean best - truth +0.09%, +0.09%, -0.02% at truth 0, 0.5, 1%; no-BH fakes gain 0-1.3.
* M4: best 1.25%, 95% limit 1.63%, gain 7.1 (gc and k at their lower bounds beyond mu ~ 1%: weakest physical cusp).
* DF check on the new fits: min/max f = +4e-5 at mu = 1.25% and 1.5% (f >= 0).
* MCMC (5000 steps, 48 walkers, acceptance 0.19, tau 230-310; logs/jeans_mcmc_real_v3.log): mu = 1.03% (+0.28/-0.29),
  95% upper 1.51%, 2.5% quantile 0.40%; M* = 7.6e4 Msun -> M_bh ~ 790 +- 220 Msun, 95% upper ~1150 Msun;
  D = 1.805 kpc; gc = 1.07 (0.83-1.40). The median is below the profile best because cusp freedom adds volume at
  smaller mu.

**Black hole or remnants?** Fakes with no black hole but 1.2% of M* in a concentrated remnant cluster (scale 0.1' or
0.5', 5 each) are fitted as a black hole of up to 1.5%; the extended fit is better by 0-3.2. M4: extended 2% at
0.24' (0.13 pc) beats the black hole by 1.3 (AIC difference 0.6 for one extra parameter): not distinguishable.

**Dark matter at large radius (THEORY §24.2).** With all stars M4 "prefers" ~80% of M* at scale 30' (gain 18.9, from
Gaia PMs). Diagnosed (scripts/jeans_outer_diag.py, r_updates/figures/jeans_outer_dispersion.png): the binned Gaia
dispersions flatten beyond ~15'; the small- and large-error halves agree (not the errors); M4's Jacobi radius at
pericentre (0.62 kpc) is ~22', so stars at 20-40' are tidally heated/unbound. Keeping stars inside 15'
(scripts/jeans_cut.py) removes the signal (gains 0.5, 2.9) and leaves the black hole unchanged (1.25%, limit 1.61%).
Limit: dark mass inside 15' < 0.12 M* (~9e3 Msun) at 95%, same for scales 10' and 30'; calibrated on 16 fakes cut at
15' (11 without, 5 with 20% at 10'): 16/16 covered. A halo mostly beyond 15' is not constrained (uncut fakes with 30%
at 30': 3/5 covered). Summary: scripts/jeans_dark_summary.py -> r_updates/figures/jeans_dark_tests.png.

**Mass segregation (THEORY §24.3; scripts/segregation_excess.py, r_updates/figures/segregation_excess.png).**
Multimass King models (gcdf.multimass, delta = 1/2, W0 = 5-8; LIMEPY itself fails with the installed numpy):
without stellar BHs the excess central mass over mass-follows-light is <= +0.07% at 0.05 r_h and negative further
out (the turn-off tracers are more concentrated than the total mass): ordinary segregation cannot fake the signal.
With 1-2% of the mass in stellar BHs: +0.2-0.3% at 0.05 r_h, +0.4-0.6% at 0.1 r_h, spread over ~0.3 r_h: too
extended for M4's point-like 1.25%. A compact, decoupled BH/NS subsystem (not in these models) remains possible and
is the extended-mass alternative the data cannot exclude.

Next (not run): vary the centre; model the tidally heated stars beyond 15' to test a halo at larger radii; repeat
on a second cluster (NGC 6397, for comparison with Vitral et al.).
