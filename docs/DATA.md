# DATA — Phase D: data exploration for 47 Tuc (NGC 104) and NGC 6752

This file covers PLAN Phase D (D.1–D.5). It says where every catalogue comes from, how it
was cleaned, which cuts were applied and how many stars each one removed, how membership
and the coordinate frame were built, what each figure shows, and what the data suggest
before any modelling. Theory references (T.x, §x) point to [theory/THEORY.md](../theory/THEORY.md).

All numbers below come from the scripts as they stand on 2026-12-04. Re-run with

```
.venv/Scripts/python scripts/run_phase_d.py            # both clusters (about 12 min)
.venv/Scripts/python scripts/run_phase_d.py NGC6752    # one cluster
```

| Script | Purpose |
|---|---|
| `scripts/gcdata.py` | shared library: Baumgardt parameters, orthographic projection, PM Jacobian, exact perspective correction, XD membership mixture, ML moment fits |
| `scripts/prepare_gaia.py` | Gaia DR4 `gaia_source`: quality cuts, cluster frame, membership |
| `scripts/prepare_los.py` | Gaia DR4 RVs + Baumgardt RV compilation: membership, binary flags, cross-match, union catalogue |
| `scripts/prepare_hst.py` | HST HACKS relative PMs: quality selection, frame, Gaia–HST error test |
| `scripts/prepare_crowded.py` | 47 Tuc DR4 crowded-field catalogue: comparison with `gaia_source`, membership |
| `scripts/explore_kinematics.py` | binned ML profiles, rotation fits, all figures |

Processed catalogues are in `data/interim/` (gitignored, re-creatable). The main ones are
`<NAME>_gaia.csv.gz`, `<NAME>_los.csv.gz`, `<NAME>_hst.csv.gz`, `NGC104_crowded.csv.gz` and
`<NAME>_prof_{gaia,hst,hst_faint,los,los_g4only,crowded}.csv`. Each `*_summary.json` holds the
counts and fitted numbers quoted here. Figures are in `figures/data/<NAME>/`.

---

## 1. Provenance

| Data | Source | Notes |
|---|---|---|
| Gaia DR4 `gaiadr4.gaia_source` | ESA Gaia archive TAP, `https://gea.esac.esa.int/tap-server/tap`, queried by `scripts/fetch_gaia_dr4.py` on 2026-12-04 (DR4 was released 2026-12-02) | Cones: 47 Tuc 2.0° (1,189,885 rows with a PM), NGC 6752 1.2° (180,964 rows). Astrometric reference epoch J2017.5. |
| Gaia DR4 `gaiadr4.crowded_field_source`, region `NGC104` | same | 332,016 rows. Has PM and parallax with errors, `is_spurious`, `matched`, `astro_pipeline`, `phot_g_mean_mag`. No colours. |
| Baumgardt GC database: `combined_table.txt`, `orbits_table.txt`, `rv.dat`, per-star RV compilations `ngc104.txt` and `ngc6752.txt` | H. Baumgardt's Galactic GC database (`https://people.smp.uq.edu.au/HolgerBaumgardt/globular/`) | Downloaded by the set-up agent; the exact download date was not recorded. Gives centres, distances, systemic PM/RV, r_c, r_h, r_t, binned dispersion profiles, and per-star LOS velocities with membership (`PMEM_RV`, `PMEM_PM`) and binarity (`P_Single`). |
| HST HACKS (Libralato et al. 2022, ApJ 934, 150) | MAST HLSP `https://archive.stsci.edu/hlsp/hacks`, DOI 10.17909/jpfd-2m08 | `*_pm-catalog.txt` (relative PMs, mas/yr) plus per-filter photometric catalogues, `*_vdisp.txt` and `readme.pdf`. |

Adopted cluster parameters (Baumgardt), from `gcdata.cluster_params()`:

| | 47 Tuc | NGC 6752 |
|---|---|---|
| centre (RA, Dec) [deg] | 6.02379, −72.08131 | 287.71710, −59.98455 |
| D [kpc] | 4.52 ± 0.03 | 4.12 ± 0.04 |
| systemic PM (μα*, μδ) [mas/yr] | (5.253, −2.557) | (−3.160, −4.024) |
| systemic RV [km/s] | −17.45 | −26.01 |
| r_c / r_h (light) / r_t [pc] | 0.61 / 4.03 / 124.6 | 0.30 / 2.86 / 66.4 |
| r_c / r_h / r_t [arcmin] | 0.46 / 3.07 / 94.8 | 0.25 / 2.39 / 55.4 |
| 1 mas/yr = | 21.43 km/s | 19.53 km/s |

Note: the HACKS `readme.pdf` is the HLSP readme plus the paper's Table 1 (the observation
log). It does **not** contain recommended quality selections. The HST selection in §5 is
therefore our own, modelled on the kind of criteria Libralato+22 describe (PM-fit quality,
QFIT, RADXS, neighbour flux, PM error). Compare it with the paper before using it in fits.

---

## 2. Coordinates and perspective correction (`gcdata.add_cluster_frame`)

**Positions.** Orthographic projection about the cluster centre (α₀, δ₀) (Gaia
Collaboration, Helmi et al. 2018, eq. 2):

```
x = cos δ sin(α−α₀)                                   (east)
y = sin δ cos δ₀ − cos δ sin δ₀ cos(α−α₀)            (north)
```

Here x and y are in radians and are stored in degrees. The projected radius is
R = √(x²+y²), with R_pc = D·R (radians). The position angle is PA = atan2(x, y), measured
from north through east.

**Proper motions.** μ_x = J·μ, with μ = (μα*, μδ) and the Helmi+2018 Jacobian

```
J = [[ cos Δα,            −sin δ sin Δα                    ],
     [ sin δ₀ sin Δα,      cos δ cos δ₀ + sin δ sin δ₀ cos Δα ]]
```

The error covariance is propagated as J C Jᵀ. We checked J numerically by moving a star
along its PM and differencing (x, y); the two agree to 1e-7.

**Perspective (exact, 3D).** The cluster's systemic velocity vector is built in equatorial
Cartesian coordinates:

V₀ = v_r,0 n̂₀ + k D (μα*,0 ê_α,0 + μδ,0 ê_δ,0), with k = 4.740470.

For each star (unit vectors n̂, ê_α, ê_δ at its own position, assumed to lie at distance
D), the motion it would show if it moved with the cluster is
μα*,p = V₀·ê_α/(kD), μδ,p = V₀·ê_δ/(kD) and v_los,p = V₀·n̂. We subtract these from the
observed values *in the star's local frame*, then apply J. The result is the internal PM
(μ_x, μ_y), relative to the systemic motion, with perspective expansion and contraction
and the bulk-motion "rotation" removed.

**Polar components.** μ_R = (x μ_x + y μ_y)/R and μ_T = (x μ_y − y μ_x)/R, with the
covariance rotated the same way. **Sign convention:** μ_T > 0 means motion from +x (E)
towards +y (N), i.e. counter-clockwise in the (x=E, y=N) plane, towards decreasing PA. On a
north-up, east-left image this looks clockwise. LOS velocities are used as
v_rel = v_los − v_los,p.

Size of the effects (47 Tuc, 1° from the centre): in the orthographic frame the bulk
motion leaves only an apparent radial term of about −v_r,0·R/(kD), i.e. 0.014 mas/yr
(0.3 km/s). It is small because the Helmi transform already absorbs the rotation of the
local (α, δ) basis. The LOS gradient is large, ±1.97 km/s at 1° east/west. For the
LOS-rotation fit of 47 Tuc (all members) the correction changes (A, PA₀) from
(3.33 km/s, 132°) to (3.43 km/s, 137°). For NGC 6752 it changes A from 0.41 to
0.27 km/s, so roughly a third of the apparent LOS "rotation" of NGC 6752 is perspective.

---

## 3. Gaia DR4 `gaia_source`: quality cuts (`prepare_gaia.py`)

The cuts are applied in sequence. `pass_astrom` = cuts 1–7, `pass_kin` = all cuts.

| Cut | NGC 6752 remaining (removed) | 47 Tuc remaining (removed) |
|---|---|---|
| all sources with a PM in the cone | 180,964 | 1,189,885 |
| 1. `astrometry_origin == all_source_astrometry` | 174,888 (6,076) | 983,302 (206,583) |
| 2. `unreliable_astrometry == False` | 141,912 (32,976) | 790,371 (192,931) |
| 3. `ruwe < 1.3` | 138,332 (3,580) | 767,442 (22,929) |
| 4. `ipd_frac_multi_peak ≤ 2` | 131,909 (6,423) | 709,316 (58,126) |
| 5. `visibility_periods_used ≥ 10` | 131,909 (0) | 709,316 (0) |
| 6. `astrometric_excess_noise < 0.5 mas` | 123,448 (8,461) | 585,495 (123,821) |
| 7. `blended == 0` | 123,448 (0) | 585,493 (2) |
| 8. `G < 19` | 56,974 (66,474) | 178,062 (407,431) |
| 9. \|ϖ_corr − 1/D\| < 3 √(σ_ϖ² + 0.02²) | **36,680** (20,294) | **104,844** (73,218) |

Notes:
* Cut 1 removes `gaia_source_environment` and NSS solutions. For 47 Tuc it also removes
  155,860 `crowded_field_source` rows (`gaia_source` takes its astrometry in the core from
  the crowded-field pipeline; see §6). Those rows have no RUWE.
* `unreliable_astrometry` (a new DR4 flag) is the cut that matters in the cores. For
  NGC 6752 it flags 94% of sources at R < 0.5′, 83% at 0.5–1′, 68% at 1–2′ and 41% at 2–4′.
  Gaia DR4 `gaia_source` is therefore almost blind inside ~1.5′ (NGC 6752) and ~3′
  (47 Tuc). In 47 Tuc the first Gaia bin with enough members already has median R = 3.6′.
* The Vasiliev & Baumgardt (2021) cut `ipd_gof_harmonic_amplitude < exp(0.18(G−33))` would
  remove 25% of the good NGC 6752 sources. It was tuned for EDR3 and was **not** applied.
* G < 19: PM errors are 0.035 / 0.06 / 0.12 mas/yr at G = 17 / 18 / 19 (NGC 6752 field),
  against cluster dispersions of 0.1–0.5 mas/yr.
* Parallax: ϖ_corr = parallax − `tentative_parallax_bias`. The bias is about −0.04 to
  −0.06 mas and depends on magnitude. A weighted mean over secure bright members gives:

  | | raw ϖ | corrected ϖ | 1/D (Baumgardt) |
  |---|---|---|---|
  | NGC 6752 (2,094 stars, G<17) | 0.196 | 0.2547 | 0.2427 |
  | 47 Tuc (4,093 stars) | 0.168 | 0.2302 | 0.2212 |

  The correction is in the right direction but leaves a residual of about +0.01 mas. Taken
  at face value that would mean D ≈ 3.93 and 4.34 kpc, i.e. 4–5% closer. Treat this as a
  parallax zero-point systematic, not a distance measurement. Do not put a parallax-distance
  prior into the fits without a larger systematic error.
* The parallax cut rejects 1.6% of PM-selected NGC 6752 members (221 of 14,218), where
  0.3% would be expected. They sit at R ≈ 1–5′ (median 3.4′). Parallax errors, and likely PM
  errors too, are underestimated in crowded regions (§8).
* **Error floor:** 0.01 mas/yr is added in quadrature (`--floor`), roughly half of the EDR3
  value of ~0.026 mas/yr (VB21). With DR4 errors of 0.004 mas/yr at G ≈ 12 the floor matters
  only for the brightest stars, and it changes the dispersions by much less than their
  errors. No error inflation is applied by default (`--err-scale 1`). The evidence is in §8.

---

## 4. Membership (Gaia PM space; `gcdata.xd_membership`)

The model is an extreme-deconvolution (XD) Gaussian mixture in perspective-corrected
(μ_x, μ_y) space, fitted to the `pass_kin` sample. Each star enters with its own error
covariance plus the floor.

* **Cluster:** N(m₀, s_b² I + C_i). The dispersion s_b is isotropic and fitted separately
  in each of 15 radial bins (edges 0, 0.5, 1, 1.5, 2.2, 3.3, 5, 7.5, 11, 17, 25, 37, 55, 80,
  120, 200′). The mean m₀ is global.
* **Field:** full-covariance Gaussians with global means and covariances. NGC 6752 uses 3.
  47 Tuc uses 3 Milky Way components plus 2 initialised on the SMC PM; the fit split the
  SMC into three narrow components with σ ≈ 0.05–0.17 mas/yr centred near (−4.7, +1.3) mas/yr
  relative to 47 Tuc.
* **Mixture weights** are free in each spatial cell (radial bin × 8 PA sectors). The
  membership fraction can therefore vary with radius, and the SMC's lopsided distribution
  (south-east, see the sky map) is captured azimuthally.
* EM with the Bovy et al. (2011) XD updates. For the isotropic cluster component the
  M-step uses s_b² = Σ q (|b−m|² + tr B)/(2Σq). After one pass the systemic PM is updated
  from m₀ and the frame and perspective are recomputed. A second pass converged to an
  offset below 1e-7 mas/yr.
* Fitted systemic PMs: NGC 6752 (−3.1577, −4.0277); 47 Tuc (5.2544, −2.5526) mas/yr. Both
  agree with Baumgardt within 0.005 mas/yr.
* `p_mem` (posterior of the cluster component) is evaluated for every source with a
  main-pipeline astrometric solution, including those that fail the cuts, using the
  fitted model. `logLf` (the field likelihood, error-convolved) is stored for every star
  so the profile fits can use a proper mixture rather than a hard p > 0.5 cut.
* The membership distribution is strongly bimodal. For NGC 6752 13,615 stars have
  p > 0.99 and only 103 have 0.1 < p < 0.9.

| | NGC 6752 | 47 Tuc |
|---|---|---|
| kinematic sample | 36,680 | 104,844 |
| members p > 0.5 (Σp) | **14,064** (14,040) | **37,055** (37,026) |
| p > 0.5 members beyond r_t | 16 (Σp 14.6) | 9 (Σp 9.2) |

CMD membership was **not** used as a cut. The CMD figure shows that PM members trace clean
sequences (RGB, HB, SGB/MS), which confirms the selection independently.

---

## 5. Line-of-sight velocities (`prepare_los.py`)

**Gaia DR4 RVs.** Members are stars with p_mem > 0.5 that pass the parallax cut. A star is
flagged as a likely binary if (`rv_renormalised_gof > 4` and `rv_nb_transits ≥ 10`) or
`rv_single_outlier_probability > 0.5` or `rv_assumed_sb2`.
`rv_single_outlier_probability > 0.5` turns out to be a strong flag: in NGC 6752 those
member stars have a robust RV scatter of 11 km/s, against about 5 km/s overall. Stars with
`has_systemic_rv` (NSS orbit solutions) are kept, because their RV is the centre-of-mass
velocity. Gaia RV errors are large for faint stars (median 3.5 km/s, about 7 km/s at
G_RVS = 14–15). The ML fits deconvolve them.

**Baumgardt compilation.** The files are parsed token by token: 12, 15 or 18 columns,
`PMEM_PM = 9.999` means no Gaia PM, `MJD = 99999.9` means unknown. A star is a member if
`PMEM_RV > 0.5` and (`PMEM_PM > 0.5` or no PM). It is a likely binary if `NRV > 1` and
`P_Single < 0.01`.

**Cross-match.** Nearest neighbour within 0.5″. Both catalogues are at epochs within ~1.5
yr of each other, so the PM shift is about 10 mas and negligible. The zero-point
comparison uses members in both catalogues, non-binaries, with both errors below 2 km/s:

| | NGC 6752 | 47 Tuc |
|---|---|---|
| Gaia RV stars / members / members non-binary | 8,232 / 682 / 611 | 16,074 / 2,465 / 2,257 |
| Baumgardt stars / members / members non-binary | 3,211 / 1,754 / 1,637 | 6,893 / 4,745 / 4,517 |
| positional matches (good subset) | 1,671 (165) | 3,452 (767) |
| **v(DR4) − v(Baumgardt)**, median | **+0.07 ± 0.07 km/s** | **−0.00 ± 0.04 km/s** |
| robust std of normalised difference | 0.81 | 0.96 |
| union catalogue: members, non-binary | **1,729** (140 Gaia-only) | **4,702** (323 Gaia-only) |

The zero points agree, and no offset was needed. A normalised scatter below 1 is expected
because the compilation contains Gaia DR3 RVs, which share transits with DR4: the two
measurements are not independent. For the same reason the union catalogue does **not**
average matched stars. It keeps the more precise of the two velocities.

---

## 6. 47 Tuc crowded-field catalogue (`prepare_crowded.py`), task D

| R [′] | source density G<19, crowded [/′²] | `gaia_source` G<19, all | `gaia_source` G<19, passing cuts | median PM error G=17–18, crowded / `gaia_source` [mas/yr] |
|---|---|---|---|---|
| 0–0.25 | 12,391 | 12,249 | 5.1 | 7.8 / 7.8 (identical rows) |
| 0.25–0.5 | 11,116 | 11,016 | 1.7 | 5.1 / 5.1 |
| 0.5–1 | 6,169 | 6,071 | 0.4 | 1.9 / 2.0 |
| 1–2 | 2,249 | 2,227 | 3.8 | 0.64 / 0.60 |
| 2–4 | 673 | 698 | 37 | 0.36 / 0.10 |
| 4–8 | 171 | 173 | 76 | 0.31 / 0.035 |
| 8–16 | 34 | 34 | 28 | 0.31 / 0.030 |
| 16–48 | 2–5 | 2–5 | 2–5 | 0.33–0.38 / 0.03 |

Findings:
1. **Coverage.** The catalogue covers 0–47′ and reaches the very centre (2,556 sources
   within 0.25′).
2. **Overlap with `gaia_source`.** Positional matching within 0.2″ finds a `gaia_source`
   counterpart for 98–99% of crowded-field sources with G < 19. Only 2,551 sources with
   G < 19 are missing from `gaia_source`; there are 194,352 in total if fainter ones are
   included. Only 30,838 share a `source_id`, so match by position. The `matched` flag is
   *not* "present in `gaia_source`": it is False for 84% of core sources that do have
   positional counterparts. Its meaning should be checked in the DR4 documentation.
3. **Inside ~2′ the crowded-field astrometry already is the `gaia_source` astrometry.**
   Matched pairs there have identical PMs and errors (`astrometry_origin =
   crowded_field_source`, 155,860 rows). Cut 1 in §3 removes these rows from our Gaia
   sample.
4. **Precision is poor.** Outside 2′ the crowded-field PM errors are about 10× larger
   than the `gaia_source` ones: 0.31 vs 0.03 mas/yr at G = 17–18. In the core, errors are
   0.6–8 mas/yr, larger than the cluster dispersion of about 0.6 mas/yr. Within 0.5′ only
   about 250 stars/′² have 1D PM errors below 0.3 mas/yr.
5. **Magnitude-dependent PM zero point.** Members at 4–16′ show median μα* rising from
   5.05 at G = 18–19 to 5.58 mas/yr at G < 13, and μδ shifted by about +0.15 mas/yr. That
   is up to 0.5 mas/yr, or 11 km/s. We measure this offset in 0.5-mag bins (G = 11.75–17.75)
   and subtract it. The correction is held constant (clamped) outside that range.
6. After that correction, the dispersions at 1–3′ (16,064 stars pass G < 19, the parallax
   cut and error < 0.3 mas/yr; 14,301 are members) agree with HST: σ_R = 12.4 ± 0.3 km/s
   at 1.0′ against 12.4 from HST. The crowded field also shows the rise of the
   plane-of-sky rotation, v_T = 3.5, 4.8 and 6.1 km/s at 1.0, 1.8 and 2.4′. The outermost
   bin (3.4–4′) is off: σ_T/σ_R = 1.19 ± 0.05.

**Recommendation.** Do not use the crowded-field PMs for dispersions inside ~1′. HST is
5–50× more precise there. Outside 2′ the normal `gaia_source` astrometry is 10× better.
The useful niche is 1–3′ in 47 Tuc, where HST's coverage ends (R_max = 3.6′) and normal
Gaia is incomplete. Even there it needs the empirical magnitude-dependent zero-point
correction and a free error-scale nuisance parameter. Use it as a consistency check on
rotation (v_T at 1–3′), not as a primary fitting dataset, until the DR4 documentation on
this pipeline (`astro_pipeline = 3`) has been read.

---

## 7. HST HACKS (`prepare_hst.py`)

The PM catalogue gives relative PMs: the cluster mean is 0 by construction. Linear plate
transformations also remove any solid-body rotation and any uniform expansion, so **HST
mean μ_T is not a rotation measurement**. Dispersions are fine. Photometry comes from the
ACS/WFC F606W and F814W epochs with the largest coverage: NGC 6752 ep4, 47 Tuc ep1. The PM
catalogue reference epochs are 2007.7 and 2010.0.

| Cut (in sequence) | NGC 6752 remaining (removed) | 47 Tuc remaining (removed) |
|---|---|---|
| all PM-catalogue stars | 66,300 | 197,021 |
| F606W and F814W measured, not saturated (flag < 9) | 49,990 (16,310) | 160,360 (36,661) |
| QFIT > 0.95 in both | 41,995 (7,995) | 132,735 (27,625) |
| \|RADXS\| < 0.05 in both | 41,308 (687) | 123,518 (9,217) |
| neighbour flux fraction o < 0.5 in both | 38,458 (2,850) | 105,515 (18,003) |
| N_used/N_init ≥ 0.85 and N_used ≥ 10 | 37,734 (724) | 99,639 (5,876) |
| reduced χ² < 2.5 in both PM axes | 35,066 (2,668) | 92,865 (6,774) |
| baseline ≥ 4 yr | 35,060 (6) | 87,856 (5,009) |
| 1D PM error < 0.1 mas/yr | 31,491 (3,569) | 75,009 (12,847) |
| \|PM\| < 5 mas/yr | **31,423** (68) | **74,897** (112) |
| "bright" tracer sample F606W < 19 (≈ Gaia G < 19) | **12,082** | **35,434** |
| "faint" 19 ≤ F606W < 21 (equipartition check) | 10,485 | 28,249 |

The a-posteriori correction flag (column 18) is 0 for all but one NGC 6752 star, so it
was not used. Remaining field stars are handled in the fits by a broad Gaussian field
component, estimated from stars with |μ| > 2.5 mas/yr.

**Comparison with Libralato+22 `vdisp.txt`.** Our profiles (bright sample, ML, mixture)
agree with theirs bin by bin within the errors in both clusters. NGC 6752: 7.9 / 8.5 km/s
(σ_R / σ_T) at 0.14′ against their about 7.5 / 7.8 at 0.10′. 47 Tuc: 12.7 / 12.7 at 0.24′
against 12.3 / 12.9 at 0.27′. See the dispersion figures. The HACKS header gives an
absolute zero point for 47 Tuc of (5.385, −2.34) mas/yr. That is about (0.13, 0.21) mas/yr
off the Gaia systemic PM, and it matches the median Gaia−HST offset we measure, but our
measurement rests on only 35 good stars. It does not affect relative PMs.

---

## 8. Error-scale and systematics evidence

* **Gaia dispersion vs magnitude** (panel 3 of `diagnostics.png`). Outside ~r_h, ML
  dispersions from G < 17, 17–18 and 18–19 agree within errors. 47 Tuc at 3.1–6.1′:
  8.76 / 8.65 / 8.63 km/s. NGC 6752 at 12–20′: 0.148 / 0.147 / 0.147 mas/yr. If the faint
  errors were rescaled by 1.3, the faint-star dispersions would fall *below* the bright
  ones (0.1385 vs 0.148 mas/yr). So **DR4 PM errors for stars passing the cuts look correct
  to ≲20% outside ~3′**, with no inflation needed. Closer in (NGC 6752, 2–5′) the
  faintest bin gives σ_T about 2–3σ higher than the bright bin (0.274 vs 0.249 mas/yr at
  3–5′). That points to mild error underestimation where crowding is moderate.
* **Gaia vs HST, the same stars** (panel 2; positions propagated to the HST epoch; match
  radius 0.1″). The robust standard deviation of (Δμ − median)/√(σ_G² + σ_H²) is about 1.5
  (1.4–1.8) for NGC 6752 stars passing the Gaia cuts (407 stars, 1–3′). For Gaia stars
  failing the cuts it is 2–5. In 47 Tuc only 35 good matches exist. A combined scale of 1.5
  could come from Gaia error underestimation in crowded fields, from HST, or from both: the
  test cannot separate them. HST errors (about 0.05 mas/yr) are ≲15% of the dispersion, so
  even a factor of 2 changes the HST σ by only about 3%.
* **VB21 / EDR3 systematic floor.** The fitted systemic PMs agree with Baumgardt's EDR3
  values to 0.005 mas/yr. Mean μ_R residuals are consistent with 0 at the 0.1–0.3 km/s
  level in every bin. We see no sign of spatially correlated systematics at the
  0.01 mas/yr level, but we have not run a dedicated test, such as the angular covariance
  of quasar or field-star PMs.
* **LOS:** the union catalogue was not error-rescaled. The Gaia-only and union profiles
  agree (see the figure).

**Recommendation:** in the likelihood (T.21) give each dataset a free error scale k_d
(priors about 1–1.5 for Gaia inside ~5′, about 1 outside, 1–2 for HST) and a floor.
Restrict Gaia to R ≳ 1.5′ (NGC 6752) and R ≳ 3′ (47 Tuc), where the cuts leave an unbiased
sample.

---

## 9. Binned moments (method)

All profiles come from `gcdata.fit_pm_bin` and `gcdata.fit_los_bin`. In each radial bin
we maximise

ln 𝓛 = Σ_i ln[η N((μ_R, μ_T)_i | (m_R, m_T), diag(σ_R², σ_T²) + C_i) + (1−η) L_field,i]

over (η, m_R, m_T, σ_R, σ_T). Here C_i is the star's rotated error covariance (including
the R–T cross term) and L_field,i is the error-convolved field likelihood from the XD fit
(Gaia), or a broad Gaussian (HST). LOS fits use the same structure with a fixed outlier
Gaussian N(0, 40 km/s). Errors come from the numerical Hessian. The error on the ratio
σ_T/σ_R uses the full covariance of (ln σ_T, ln σ_R). Gaia bins hold equal numbers of
members (657 for NGC 6752, 1,777 for 47 Tuc) out to 0.3 r_t. Beyond that there are 5
log-spaced bins, kept if they contain at least 25 members, and drawn hollow in the figures
if they contain fewer than 150. PM → km/s uses Baumgardt's D, and every km/s value scales
linearly with D.

---

## 10. Figures

Every cluster has the same eight figures in `figures/data/NGC6752/` and
`figures/data/NGC104/`.

1. **`sky_map.png`**: Gaia members (p > 0.5, blue) over a field subsample, LOS members, and
   r_h and r_t circles. In 47 Tuc the SMC field is obvious in the south-east beyond about
   60′. Members are concentrated well inside r_t. The Gaia hole in the core is visible
   (crowding).
2. **`vpd.png`**: vector-point diagram after perspective correction, full view and zoom.
   The cluster is a tight round clump at (0, 0). For 47 Tuc the SMC clump sits at about
   (−4.7, +1.3) mas/yr, well separated.
3. **`cmd.png`**: G vs BP−RP, coloured by p_mem. Members trace the RGB, HB (including the
   extended blue HB of NGC 6752), SGB and upper MS. LOS members include some stars with odd
   compilation colours (blends in the core).
4. **`dispersion_profiles.png`** (the key figure): σ_los, σ_pm,R and σ_pm,T in km/s vs log R,
   with r_c, r_h and r_t marked and reference profiles overlaid. Gaia DR4, HST, and for
   47 Tuc the crowded field all join smoothly. Our LOS profile matches Baumgardt's rv.dat
   RV points. Our σ_R lies *above* VB21's 1D EDR3 profile just outside r_h, and our σ_T
   lies on or slightly below it. That is the anisotropy, since VB21 averages R and T.
5. **`anisotropy_proxy.png`**: σ_T/σ_R vs R for Gaia, HST bright, HST faint, crowded field,
   and the ratio from Libralato's vdisp.txt.
6. **`rotation.png`**: left, Gaia mean v_T and v_R vs R (v_R is a null test) with the
   LOS-rotation amplitude per radial bin; right, LOS velocity vs PA with 30° sector means
   and the sinusoid fit v = v₀ + A sin(PA − PA₀), with and without the perspective
   correction.
7. **`surface_density.png`**: member counts per arcmin² vs R for Gaia (Σp), HST, LOS
   members and crowded field, plus the field level. **Not completeness-corrected:** the
   Gaia curve *drops* inward of about r_h (NGC 6752 ~2′, 47 Tuc ~4′) because of crowding
   and the quality cuts. The HST curve is truncated by its field (R_max 4.2′ and 3.6′).
   Only the shape outside ~2 r_h is usable. For Σ(R) use a dedicated photometric profile
   (THEORY §3.3).
8. **`diagnostics.png`**: Gaia−Baumgardt LOS differences vs G_RVS; Gaia−HST normalised PM
   differences vs R; Gaia σ vs magnitude at three radii (§8).

---

## 11. Key numbers

### NGC 6752 (1′ = 1.20 pc; 1 mas/yr = 19.53 km/s)

| | value |
|---|---|
| central σ (HST, 0.14′) | σ_R 7.86 ± 0.18, σ_T 8.52 ± 0.19 km/s |
| σ_los innermost (0.57′) | 7.4 ± 0.5 km/s |
| σ at r_h (Gaia, 2.4′) | σ_R 6.14 ± 0.18, σ_T 6.09 ± 0.18; σ_los ≈ 5.5–5.9 |
| outer (Gaia, 18.8′ / 24.6′) | σ_R 2.49 / 2.27, σ_T 2.29 / 1.95 km/s; σ_los 2.29 ± 0.20 at 16′ |
| ⟨σ_T/σ_R⟩, HST < r_h | 0.986 ± 0.009 (faint stars 0.993 ± 0.010) |
| ⟨σ_T/σ_R⟩, Gaia 1–3 r_h (2.4–7.2′) | 0.959 ± 0.011 (reduced χ² 2.1) |
| ⟨σ_T/σ_R⟩, Gaia 3–8 r_h (7.2–19′) | **0.920 ± 0.014** |
| ⟨σ_T/σ_R⟩, Gaia 22–30′ | 0.86 ± 0.07 |
| plane-of-sky rotation, Gaia mean v_T | **+0.94 ± 0.06 km/s** (2.4–7.2′), +0.73 ± 0.04 (> 7.2′); flat from 2′ to 15′, falling to 0.3–0.4 km/s at 25–33′ |
| LOS rotation (all, perspective-corrected) | A = 0.27 ± 0.18 km/s, not significant (bias-corrected about 0); per-bin A ≤ 0.7 ± 0.45 |
| mean v_los − v_sys | −0.67 ± 0.12 km/s, i.e. v_sys = −26.68 against Baumgardt −26.01 |

### 47 Tuc (1′ = 1.31 pc; 1 mas/yr = 21.43 km/s)

| | value |
|---|---|
| central σ (HST, 0.24′) | σ_R 12.71 ± 0.17, σ_T 12.69 ± 0.17 km/s |
| σ_los innermost (0.37′) | 12.0 ± 0.5 km/s |
| σ near r_h (Gaia 3.65′ / HST 2.44′) | σ_R 9.93 / 10.46, σ_T 9.18 / 9.83; σ_los 9.2 ± 0.4 at 3.0′ |
| outer (Gaia, 31.6′ / 42.2′) | σ_R 3.33 / 2.59, σ_T 3.26 / 2.71 km/s; σ_los 3.8 ± 0.2 at 23′ |
| ⟨σ_T/σ_R⟩, HST < r_h | 0.969 ± 0.005 (faint 0.968 ± 0.006); crowded field 0.944 ± 0.017 |
| ⟨σ_T/σ_R⟩, Gaia 1–3 r_h (3.1–9.2′) | **0.898 ± 0.007** |
| ⟨σ_T/σ_R⟩, Gaia 3–8 r_h (9.2–24.5′) | 0.933 ± 0.007 |
| ⟨σ_T/σ_R⟩, Gaia > 8 r_h (25–42′) | 0.962 ± 0.019 (1.05 ± 0.07 at 42′) |
| plane-of-sky rotation, Gaia v_T | **6.3–6.5 km/s at 3.6–5.3′** (peak, about 1.2–1.7 r_h), 4.2 at 10′, 2.0 at 25′, 1.0 at 42′; crowded field 3.5 → 6.1 km/s rising from 1′ to 2.4′ |
| LOS rotation per bin (A, PA₀) | < r_h: 3.0 ± 0.4, 131°; 1–2 r_h: **4.5 ± 0.4**, 138°; 2–5 r_h: 3.5 ± 0.2, 140°; > 5 r_h: 1.8 ± 0.25, 148° |
| LOS rotation, all | A = 3.43 ± 0.16 km/s, PA₀ = 137 ± 3° (Baumgardt A_rot = 5.0 ± 0.3) |

---

## 12. What the data suggest vs our expectations

1. **Isotropic core? Yes, nearly.** HST gives σ_T/σ_R = 0.99 ± 0.01 (NGC 6752) and
   0.97 ± 0.005 (47 Tuc) inside r_h, and the result does not depend on stellar mass
   (bright and faint HST samples agree). The innermost HST bins are consistent with 1:
   47 Tuc 1.00 ± 0.02 at 0.24′. For 47 Tuc the small 3% deficit already sets in at about
   1′ (0.95 at 1–2.5′). A DF that is isotropic at the centre (THEORY §4, §7.4) is what the
   data want.
2. **Radial anisotropy beyond r_h? Yes, mild.** σ_T/σ_R falls to 0.90 ± 0.01 (47 Tuc,
   1–3 r_h) and 0.92 ± 0.01 (NGC 6752, 3–8 r_h). In β terms, for σ_T/σ_R ≈ 0.9 the
   projected ratio implies intrinsic β of roughly 0.2–0.35, depending on the
   deprojection. **This is modest**: no orbit family is strongly radial. The radius where
   the ratio is lowest differs. In 47 Tuc it is about 1–3 r_h (2–5 r_h,m in mass terms)
   with recovery outward. NGC 6752 declines more gradually and stays at about 0.9 out to
   at least 8 r_h.
3. **Tangential near r_t? Weak hint in 47 Tuc only, not significant.** In 47 Tuc the ratio
   recovers to 0.96 ± 0.02 at 25–32′ and 1.05 ± 0.07 at 42′ (≈ 0.45 r_t). That is the
   isotropic-to-tangential turnover expected from tidal stripping of radial orbits. Further
   out the Gaia bins are contamination-limited: 56′ gives 0.69 ± 0.09 from 98 members and
   76′ is meaningless with 34. We cannot claim anything closer to r_t. NGC 6752 has no
   reliable bins beyond about 0.55 r_t.
4. **Rotation amplitude.**
   * 47 Tuc rotates strongly. The plane-of-sky v_T peaks at about 6.4 km/s near 1.2–1.7
     r_h. The LOS amplitude peaks at 4.5 km/s at 1–2 r_h, with a stable PA₀ ≈ 131–148°.
     The two amplitudes are comparable. A crude estimate, tan i ≈ A_los / v_T,peak ≈ 0.7,
     puts the rotation axis about 35° from the line of sight; this needs a proper model.
     The ratio of rotation to dispersion is v_T/σ ≈ 0.7 at 4–5′ and still about 0.4–0.5 in
     the outer Gaia bins (v_T 2.0 vs σ 3.9 at 25′; 1.0 vs 2.65 at 42′). **This requires the rotating
     (odd-L_z) DF of decision D5 from the start; the flattening it implies should also be
     checked.** Our LOS amplitude, 3.4 overall and 4.5 at peak, is below Baumgardt's
     A_rot = 5.0. That is probably a definition difference (peak vs fitted
     profile), but worth checking.
   * NGC 6752 rotates slowly: v_T ≈ 0.9 km/s on the sky, robust across magnitude bins and
     PA quadrants (0.89–1.03 km/s; v_R ≈ 0). The LOS rotation is insignificant
     (A = 0.27 ± 0.18 km/s), which suggests a rotation axis close to the line of sight
     (low inclination). The v_T curve is roughly flat from 2′ to 15′ rather than
     rising-then-falling. A 0.045 mas/yr signal is near the level of possible DR4
     systematics. A rigid frame spin would give v_T ∝ R, which we do not see, but a check
     against independent work (e.g. VB21 or Sollima et al. 2019 rotation maps) is needed.
5. **Extra-tidal stars or potential escapers?** Gaia finds 16 (NGC 6752) and 9 (47 Tuc)
   p > 0.5 members beyond the Baumgardt r_t. That is consistent with a small number of
   escapers or tidal-tail stars, but the field expectation with cluster-like PMs has not
   been computed, so this is not yet a detection. The outer dispersion profiles fall
   smoothly. In 47 Tuc, σ goes from 3.3 km/s at 32′ to 2.6–2.7 km/s at 42′ (≈ 0.45 r_t).
   That is already slightly steeper than Keplerian (R^−1/2 predicts 2.9), so we see **no**
   flattening of σ in the regions we can measure. Potential escapers should
   show up as a σ floor plus tangential bias beyond about 0.5 r_t. The current Gaia cone,
   G < 19 and the SMC contamination do not reach that regime with useful statistics.
6. **Mass segregation / equipartition is visible in HST.** Fainter (lower-mass) stars at
   19 < F606W < 21 are about 4–8% hotter than F606W < 19 stars at the same R, in both
   clusters. For example, NGC 6752 at 0–1′ gives 0.413 vs 0.399 mas/yr, and at 1–2′ 0.365
   vs 0.350. Single-mass models must be fitted to a well-defined tracer: giants, SGB and
   upper MS (G < 19 and F606W < 19 are close to that). The Gaia DR4 profile shows **no**
   magnitude trend between G < 17 and G = 18–19, as expected for that narrow mass range.

---

## 13. Caveats and open issues

* **Gaia hole in the cores.** `unreliable_astrometry` plus crowding leave almost no Gaia
  stars inside about 1.5′ (NGC 6752) and about 3′ (47 Tuc). Kinematics there come from HST
  only. MUSE per-star data are not public.
* **HST mean motions are not physical** (linear transformations). Only use HST
  dispersions. HST PM error scale is uncertain (the Gaia×HST test gives a combined scale of
  about 1.5); its effect on σ is ≤ 3%.
* **Distance.** Every PM dispersion in km/s scales with D. The DR4 parallax of members is
  about 4–5% larger than 1/D after the tentative bias correction. Fit D jointly from
  σ_los vs σ_pm (THEORY §3.1).
* **Systemic LOS velocity of NGC 6752.** Our mean is 0.67 ± 0.12 km/s more negative than
  Baumgardt's value. Fit it as a free parameter.
* **Baumgardt LOS compilation.** It mixes instruments with different binary detection
  power (`NRV` = 1 for about half the stars), so undetected binaries inflate σ_los
  slightly, mostly in the outer, sparse bins. We did not model binaries statistically.
* **Membership model.** The cluster component is an isotropic Gaussian with no rotation
  term. 47 Tuc rotates at up to 6 km/s (0.3 mas/yr), comparable to the outer σ, so
  outer-bin membership probabilities are slightly mis-weighted. The profile fits re-fit the
  mean and dispersions in each bin, so they are robust to this, but the p_mem column is
  not.
* **Outer bins** (fewer than 150 members, hollow symbols) are contamination-dominated
  (η < 0.05). Treat them as indicative only. The 47 Tuc 56′ bin, with σ_T/σ_R = 0.69, is
  probably an SMC/field artefact until shown otherwise.
* **Crowded-field catalogue:** the magnitude-dependent zero point is corrected only for
  G = 11.75–17.75 (clamped outside). The meaning of the `matched` flag is unclear.
* **HST selection** is our own, not the paper's (the readme does not include it). A
  comparison with the published Libralato+22 selection is still outstanding.
* **Not done yet.** No dedicated test of spatially correlated DR4 PM systematics
  (angular covariance). No completeness model for Σ(R). No extra-tidal significance test.
  No check of 47 Tuc flattening.

---

## 14. Recommendations for the modelling (Phases 1–3)

1. **Datasets per cluster:**
   * HST bright sample for R < 2′ (NGC 6752) or < 3′ (47 Tuc).
   * Gaia DR4 `pass_kin` for R ≥ 1.5′ / 3′ out to about 0.5 r_t.
   * The union LOS catalogue at all R.
   * Skip the crowded field for now.
   * Use per-star likelihoods (T.21) with η(R) and the stored `logLf` field likelihood, not
     hard membership cuts.
2. **Nuisance parameters:** a per-dataset error scale (Gaia inside about 5′, HST), a Gaia
   floor of about 0.01 mas/yr, D with the Baumgardt prior (not the DR4 parallax), and free
   systemic v_los and PM.
3. **Anisotropy family:** the data want β ≈ 0 at the centre, rising to about 0.2–0.3
   around 1–3 r_h. In 47 Tuc β also *decreases* again towards about 0.5 r_t. This suits
   the β(E) Cuddeford–Louis or circularity h(c) families (D1). Osipkov–Merritt, where β
   rises monotonically to 1, is likely to overshoot outside about 5 r_h, so it is a useful
   contrast.
4. **Rotation:** must be modelled for 47 Tuc (v_T/σ up to about 0.7 in the plane of the
   sky; crude axis angle about 35° from the line of sight). It is small but non-zero, and mostly in the plane of the
   sky, for NGC 6752. Fit LOS and PM rotation jointly to constrain the inclination.
5. **Tracer:** use single-mass models for giants and upper-MS stars only (G < 19 and
   F606W < 19). Keep the faint HST sample for the later multi-mass step (equipartition
   signal of about 5%).
6. **Σ(R):** take it from a photometric profile (e.g. Baumgardt/de Boer star counts), not
   from these kinematic samples.

---

## 15. 47 Tuc: Gaia DR3 vs DR4 for the same stars (`fetch_gaia_dr3.py`, `compare_edr3_dr4.py`)

**Question.** At R ≈ 3.5–8′ the DR4 σ_pm,R lies ~0.5 km/s above the VB21 (EDR3) profile
while σ_pm,T agrees, which produces the σ_T/σ_R ≈ 0.88–0.93 dip at 1–3 r_h. Real, or a
DR4 systematic?

**Data and matching.** `gaiadr3.gaia_source`, pmra not null, 16.5′ cone (100,211 rows,
epoch J2016.0; `data/raw/gaia_dr3/NGC104_gaia_dr3.csv.gz`). The official association
table `gaiadr4.dr3_neighbourhood` was downloaded for all DR4 sources in the cone (a JOIN
with `gaia_source` times out on the server, so it is selected by `source_id` range, i.e.
HEALPix, and trimmed locally). Of the 29,448 DR4 `pass_kin` stars at R < 16.5′, 29,343
have a unique `probable_match` DR3 counterpart; 29,252 of those keep the same `source_id`
(99.7%). An independent positional match (DR3 propagated to J2017.5 with its PMs, ≤ 0.1″,
unique pairs) gives 29,354 pairs, of which 29,343 are the same pairs. DR3 cuts:
`ruwe` < 1.4, `ipd_frac_multi_peak` ≤ 2, `visibility_periods_used` ≥ 10,
`astrometric_excess_noise` < 0.5 mas → **27,007 matched stars** (26,045 members p > 0.5 in
the 16 profile annuli, 0.39–15.97′). A "strict" VB21-like variant (DR3 `ruwe` < 1.15 and
the `ipd_gof_harmonic_amplitude` cut) keeps 26,157 and gives the same profiles to within
0.1 km/s.

**Method.** Both releases use the same DR4 positions, the same membership (DR4 XD model;
DR3 field likelihood re-evaluated with DR3 errors), each release's own systemic PM (DR3 −
DR4 = (+0.003, +0.004) mas/yr), raw catalogue errors (no floor or inflation), and the same
ML mixture fit (`gcdata.fit_pm_bin`) as `NGC104_prof_gaia.csv`. Errors on DR4 − DR3
differences come from a paired bootstrap (40 resamples), since the two fits share stars.

**Results** (`data/interim/NGC104_edr3_dr4_{prof,diff_R,diff_G,diff_dens,gsplit}.csv`,
`NGC104_edr3_dr4_summary.json`):

| | DR3 (same stars) | DR4 (same stars) |
|---|---|---|
| σ_T/σ_R, weighted mean 3.5–8′ | 0.920 ± 0.010 | 0.901 ± 0.009 |
| σ_T/σ_R, weighted mean 8–16′ | 0.922 ± 0.009 | 0.914 ± 0.008 |
| mean σ_R − VB21 (1D), 3.5–8′ | +1.16 km/s | +0.81 km/s |
| mean σ_T − VB21 (1D), 3.5–8′ | +0.47 km/s | −0.03 km/s |
| paired DR4 − DR3, 3.5–8′: Δσ_R / Δσ_T / Δ(σ_T/σ_R) | | −0.36 ± 0.04 / −0.47 ± 0.04 km/s / −0.018 ± 0.006 |

1. **The anisotropy dip is present in DR3 for the same stars.** DR3 σ_R exceeds σ_T by
   the same ~0.6–1 km/s at 3.5–8′. DR4 does not inflate σ_R: DR4 gives *lower* σ_R and σ_T
   than DR3 in every annulus.
2. **The "σ_R above VB21" offset is not a DR4 effect.** Our raw-error DR3 fit of the same
   stars is even further above VB21. VB21 is a 1D (R and T averaged) profile from a
   different sample, with EDR3 errors inflated and a systematic floor, so it is not a
   like-for-like reference for σ_R alone.
3. **Per-star differences** (members p > 0.9 in both, 5σ clip removes 419 of 26,623):
   the scatter of Δμ_R and Δμ_T is the same once normalised by the errors, at every R,
   G and local density (3.5–8′: z_R = 1.26, z_T = 1.25). There is no extra radial-direction
   scatter. Mean Δμ_R is −0.06 to −0.2 km/s (a slight apparent contraction of DR4
   relative to DR3), far too small to matter.
4. **Error scale.** The robust std of Δμ/√(e₃² + e₄²) is 1.0–1.1 beyond 9′ and at low
   density, rising to 1.3–1.55 inside 6′ and 1.4 at the highest densities, identically in
   R and T. Caveat: DR4 contains all DR3 observations, so the two measurements are
   correlated. For fully nested data and optimal estimators var(Δ) = e₃² − e₄², i.e. an
   expected z ≈ 0.90, so the true excess is ~10–15% outside 9′ and ~40–70% inside 6′.
   Since e₃ ≈ 3 e₄, the excess comes mostly from **underestimated DR3 errors**. It explains
   why the DR3 deconvolved σ is higher than DR4's in both components, and why that offset
   is largest for faint stars (DR3 − DR4 σ_R = 0.06 / 0.27 / 0.51 km/s at G < 17 / 17–18 /
   18–19). Direct check (all matched stars at 3.5–8′, one bin): DR4 gives σ_R, σ_T, ratio =
   8.47, 7.63 km/s, 0.902. DR3 with raw errors gives 8.82, 8.11, 0.920. DR3 with errors × 1.3
   gives 8.49, 7.72, 0.909, and × 1.4 gives 8.38, 7.60, 0.906. The ~0.02 shallower DR3 dip follows from the same effect: unresolved error
   variance added equally to σ_R² and σ_T² pushes the ratio towards 1.
5. **Magnitude split** (3.5–8′, DR4): σ_T/σ_R = 0.900 / 0.912 / 0.893 for G < 17 / 17–18 /
   18–19, and σ_R = 8.62 / 8.48 / 8.41 km/s. There is no faint-star (crowding) excess in σ_R.

**Verdict.** The σ_R > σ_T feature at 3.5–8′ (σ_T/σ_R ≈ 0.90–0.92) is astrophysical
radial anisotropy, not a DR4 systematic (high confidence). It appears in both releases for
the same stars, with no radial-only scatter in the differences and no magnitude or density
dependence. Limitation: DR3 and DR4 share 34 months of data and similar pipelines, so a
systematic common to both cannot be excluded by this test alone. The absence of any G or
density trend argues against a crowding origin. Within 16′ the ratio stays at ≈ 0.91–0.92
in both releases (the recovery towards 1 seen in `NGC104_prof_gaia.csv` happens beyond
~16′, outside this test). For modelling: DR4 errors look right to ~10% outside ~9′. Keep a
free Gaia error scale inside ~6′, where even DR4 errors are probably underestimated
(Gaia–HST also gave ~1.5, §8).

Figures: `figures/data/NGC104/edr3_vs_dr4_profiles.png` (σ_R, σ_T, σ_T/σ_R, and paired
Δσ vs R; DR3, DR4, the full DR4 profile, and VB21) and `edr3_vs_dr4_diffs.png` (robust
scatter, normalised scatter and mean of DR4 − DR3 vs R, G and local density).

---

## 15. Extension to the survey sample (2026-12-04, second agent)

The pipeline now runs for any cluster in Baumgardt's table. The qualitative comparison of the
15 clusters is in [SURVEY.md](SURVEY.md). Everything in §1–14 for 47 Tuc and NGC 6752 is
unchanged: their `prepare_*` outputs were not regenerated, and re-running
`explore_kinematics.py` reproduces their `*_prof_*.csv` values exactly (checked bin by bin).
Only new columns were added.

```
.venv/Scripts/python scripts/fetch_gaia_dr4.py --survey      # Gaia DR4 cones
.venv/Scripts/python scripts/fetch_survey_aux.py              # HACKS + Baumgardt per-star RVs (run from PowerShell, see below)
.venv/Scripts/python scripts/run_phase_d.py --survey          # per-cluster pipeline
.venv/Scripts/python scripts/survey_compare.py                # figures/survey/*, survey_table.{csv,json}
```

**Code changes**

* `gcdata.py`: `canonical_name()` ('NGC6121', 'M4' → 'NGC_6121'), `file_names()` (Gaia/interim
  name, Baumgardt RV file `ngcNNN.txt`, HACKS `ngcNNNN`), `SURVEY` list, display names.
  `cluster_params()` now accepts any cluster.
* `fetch_gaia_dr4.py`: the original two cones are unchanged. New clusters use a cone of
  radius min(1.1 r_t, 1°) and **G < 19.5 in the query**. Each piece is checked against a
  server-side COUNT(*). Since 2026-12-04 afternoon the archive often aborts jobs after 60 s,
  and large low-latitude COUNTs hit this limit. Such cones are split into declination strips
  (recursively halved on failure). Annuli built with `0=CONTAINS(...)` and magnitude slices
  were tried first, but both scan the whole cone and time out. COUNT results are cached in
  `data/raw/gaia_dr4/_counts.json`.
* `fetch_survey_aux.py` (new) downloads the per-star RV compilations from
  `https://people.smp.uq.edu.au/HolgerBaumgardt/globular/appendix/ngcNNN.txt`, the
  Libralato+22 `vdisp.txt` and the HACKS bundles from
  `https://archive.stsci.edu/hlsps/hacks/bundles/`. From each bundle it extracts only the PM
  catalogue and the ACS/WFC F606W/F814W photometry, using the tarfile `data` filter.
  **archive.stsci.edu is unreachable from the Git-Bash sandbox; run this script from
  PowerShell.** HACKS has **no catalogue for ω Cen (NGC 5139)**, so ω Cen has no HST data here.
* `prepare_gaia.py`: the SMC field component is also used for NGC 362.
* `prepare_hst.py`:
  - The bright tracer limit is F606W < max(19, 19 + DM − 13.3), i.e. 19 for 47 Tuc and
    NGC 6752 and up to 20.8 for M15. The faint sample is the next 2 mag.
  - The PM-error cut is min(0.1, 0.5 σ₀/(4.74 D)) mas/yr. It stays 0.1 for 47 Tuc and
    NGC 6752 but tightens to 0.036 for NGC 288 and 0.074 for M30. Without this the
    error-dominated faint stars in cold clusters gave σ(faint)/σ(bright) = 1.3.
  - The baseline cut is min(4 yr, 0.9 × median baseline).
  - Two catalogue formats are now read: the Libralato+18-derived catalogue of NGC 362 has
    18 PM columns (no correction flag) and 9-column photometry with no saturation flag.
    The header lists RADXS after N_f/N_u, but the data show it is column 5.
* `explore_kinematics.py`:
  - Handles clusters without HST and with few Gaia-only RVs.
  - Adds R_rh and R_arcsec columns.
  - **Gaia crowding limit** `R_gaia_min`: the radius outside which ≥ 25% of the G < 19 PM
    members pass the astrometric cuts. This gives 4.6′ for 47 Tuc and 2.1′ for NGC 6752,
    slightly more conservative than the 3′ / 1.5′ chosen by hand in §14. Gaia profile bins
    get a `reliable` flag.
  - New summary entries: HST faint/bright σ ratio, member ellipticity (shape tensor of
    p_mem-weighted unit position vectors, outside R_gaia_min; qualitative only), and the
    Gaia×HST error scale.
* `survey_compare.py` (new) makes the survey figures and table, the fine central HST bins
  (`*_prof_hst_inner.csv`, ~120 stars per bin) and the per-annulus PM pattern test
  (`*_pm_pattern.csv`). It also computes the total tangential moment
  √(σ_T² + ⟨v_T⟩²)/σ_R. See SURVEY.md.
* `run_phase_d.py`: takes `--survey` and skips HST when no HACKS directory exists.
