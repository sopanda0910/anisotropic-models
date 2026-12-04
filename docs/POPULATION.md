# POPULATION: the 15-cluster survey in the context of the Milky Way globular-cluster system

**Purpose.** [SURVEY.md](SURVEY.md) describes the kinematics of 15 globular clusters (GCs). This
document asks whether those 15 clusters are typical. It also asks which of their features are
likely to hold for GCs in general, so that the distribution-function (DF) models are not tuned to
a small sample by accident. **No model was fitted.** Every statement is either a catalogue
comparison or a rank correlation. With 15 clusters, any trend inside the survey is a **hint**,
not a result.

Regenerate everything with `PYTHONPATH=. .venv/Scripts/python scripts/population_context.py`.
Outputs go to `figures/population/`:

| File | Content |
|---|---|
| `a_context.png` | Survey (orange) vs all 167 catalogue GCs: mass–distance, concentration, Roche filling, orbit, mass function, rotation, equipartition, [Fe/H]–E(B−V) |
| `b_cdf_bias.png` | Cumulative distributions, survey vs the rest, with KS p-values |
| `c_trends.png` | Population trends: rotation vs mass / dynamical age / ellipticity; η and MF vs dynamical age; Roche filling; LIMEPY g and potential-escaper fraction |
| `d_survey_vs_params.png` | Survey findings (anisotropy t, outer σ slope) vs cluster parameters |
| `f_aniso_vs_filling.png` | Anisotropy vs Roche filling at pericentre, with slow and fast rotators marked separately (the main hint) |
| `e_candidates.png` | Recommended extra clusters in parameter space |
| `population_table.csv` | Merged catalogue and derived quantities for all 167 GCs |
| `sample_percentiles.csv` | Percentile rank of each survey cluster in the population |
| `sample_vs_population.csv`, `sample_vs_gaia_feasible.csv` | Medians and KS tests |
| `correlations.csv` | Every Spearman correlation quoted here, plus the ones not quoted |
| `candidates.csv` | Gaia-feasible clusters not in the survey, with "gap" flags |

## 1. Data and definitions

| Source | File | URL (downloaded 2026-12-04 unless stated) |
|---|---|---|
| Baumgardt et al. GC database: structural, N-body and orbital parameters, 167 GCs | `data/raw/baumgardt/combined_table.txt`, `orbits_table.txt` | https://people.smp.uq.edu.au/HolgerBaumgardt/globular/. These were already in the repo, download date not recorded. Column definitions were checked on `.../globular/parameter.html` on 2026-12-04. |
| Harris (1996), 2010 edition: [Fe/H], E(B−V), ellipticity, core-collapse flag | `data/raw/harris2010/mwgc.dat` | https://physics.mcmaster.ca/~harris/mwgc.dat |
| de Boer et al. (2019): King, Wilson, LIMEPY and SPES fits to Gaia DR2 number-density profiles, 81 GCs (VizieR J/MNRAS/485/4906, table B1) | `data/raw/deboer2019/tableb1.tsv` | https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/485/4906/tableb1&-out.max=unlimited&-out.all (the CDS Strasbourg mirror was down; the CfA mirror was used) |
| Vasiliev & Baumgardt (2021): Gaia EDR3 mean PMs and member counts (VizieR J/MNRAS/505/5978, table A1) | `data/raw/vasiliev2021/tablea1.tsv` | https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/505/5978/tablea1&-out.max=unlimited&-out.all |

Definitions:

* **Dynamical age** N_relax = 12 Gyr / T_rh, with T_rh from Baumgardt. A single age is used for
  every cluster. Age scatter of ~1 Gyr is 0.04 dex, against a 2.5 dex spread in T_rh. Large
  N_relax means "dynamically old", i.e. many two-body relaxation times have passed.
* **Roche filling** compares the cluster's size with the tidal limit set by the Galaxy.
  - r_h,m / r_t uses Baumgardt's r_t (Webb et al. 2013, eq. 8).
  - r_h,m / r_J(peri) uses r_J = (G M R² / 2V_c²)^{1/3} at the orbital pericentre, for a
    flat rotation curve with V_c = 220 km/s. This is crude inside ~2 kpc.
  - Small values mean "underfilling": the cluster is compact compared with its Roche lobe.
* **η_c, η_h** (Baumgardt, after Trenti & van der Marel 2013): σ ∝ m^η for 0.5–0.8 M☉ stars in
  the core and at r_h. η = 0 means no energy equipartition and η = −0.5 means full
  equipartition. These values come from Baumgardt's best-fitting **N-body models**, not from
  direct measurements, so their correlation with N_relax is partly built into the models.
* **MF slope α** (Baumgardt et al. 2023) is the global mass function, with Salpeter = −2.3.
  Larger (less negative or positive) α means a cluster depleted of low-mass stars.
* **Rotation** is A_rot / σ₀. A_rot is the rotation amplitude of Sollima, Baumgardt & Hilker
  (2019), measured for 62 GCs. "Detected" means P_rot ≥ 95% and A > 2σ_A (25 of 62 GCs).
  Trends use only amplitudes with error < 0.2 σ₀.
* **LIMEPY g** (Gieles & Zocchi 2015) sets the truncation: g = 0 is Woolley, 1 is King and 2 is
  Wilson. Larger g means a more extended, softer edge. **f_PE** is the fraction of potential
  escapers in the SPES model fit of de Boer et al. (2019).
* **Anisotropy t** = √(σ_T² + ⟨v_T⟩²)/σ_R from SURVEY.md, at 1–3 r_h and 3–8 r_h, with rotation
  included. t < 1 is radial and t > 1 is tangential.
  M15 has no Gaia data at 1–3 r_h, so there its HST σ_T/σ_R about the mean (0.87) is used.
  That value is not rotation-corrected.

## 2. Is the sample biased? Yes, in the ways Gaia imposes

The figures are `a_context.png`, `b_cdf_bias.png` and `sample_vs_population.csv`. "Population"
means the other 152 catalogue GCs.

| Quantity | Survey median (range) | Population median (10–90%) | KS p | Verdict |
|---|---|---|---|---|
| log M/M☉ | 5.29 (4.92–6.60) | 5.02 (4.25–5.69) | 0.009 | **biased massive**. No cluster below 8×10⁴ M☉, though 61 of 167 GCs are below that. |
| Distance [kpc] | 5.1 (1.9–10.7) | 9.6 (5.8–30) | 3×10⁻⁵ | **strongly biased nearby** (by design) |
| E(B−V) | 0.10 (0.03–0.35) | 0.28 (0.02–1.07) | 0.008 | low extinction (by design) |
| c = log r_t/r_c | 1.94 (1.32–3.34) | 1.70 (1.14–2.40) | 0.15 | slightly concentrated; 4 core-collapsed |
| log N_relax | 0.78 (−0.24–1.37) | 0.95 (0.24–1.64) | 0.28 | **not biased in the middle, but truncated at the old end**: 26 GCs have log N_relax > 1.37 and none is in the survey |
| r_h,m / r_t | 0.069 (0.028–0.130) | 0.115 (0.040–0.27) | 6×10⁻⁴ | **biased Roche-underfilling**: nothing above 0.13, while ~40% of the population lies above it |
| r_h,m / r_J(peri) | 0.14 (0.05–0.34) | 0.23 (0.11–0.47) | 0.008 | same |
| Pericentre [kpc] | 2.2 (0.6–8.3) | 1.5 (0.4–14.6) | 0.04 | few inner-bulge orbits (peri < 0.6 kpc) and no outer-halo orbits (peri > 9 kpc) |
| Eccentricity | 0.53 (0.16–0.88) | 0.64 (0.23–0.86) | 0.84 | representative |
| MF slope α | −0.75 (−1.02 to −0.31) | −0.59 (−1.38 to +0.37) | 0.10 | **narrow**: no strongly depleted (α > −0.3) and no steep (α < −1.05) MFs |
| η_h | −0.10 | −0.10 | 1.0 | representative (but model-derived, see §1) |
| A_rot/σ₀ (good data) | 0.18 | 0.17 | 0.95 | representative among clusters with measured rotation |

**How much of this bias is unavoidable?** Restrict the comparison to the other 20 GCs that pass
a crude Gaia-feasibility cut: ≥ 1500 EDR3 members (Vasiliev & Baumgardt 2021), E(B−V) ≤ 0.45,
r_h ≥ 0.75′, and not a reddened bulge field (see `sample_vs_gaia_feasible.csv`). Against these,
the survey is representative in mass, N_relax, pericentre, eccentricity, MF slope and
concentration (KS p = 0.3–0.94). It is still nearer (p = 0.002) and somewhat more underfilling
(r_h/r_t, p = 0.035). **The survey already holds 15 of the 35 Gaia-feasible GCs.** Most of
its bias relative to the whole Galaxy is therefore the bias of Gaia itself.

Regions of parameter space that the survey does **not** sample:

1. **Low-mass GCs** (M < 8×10⁴ M☉, about a third of the population). These are mostly too
   sparse or distant for Gaia kinematics. NGC 6838 (M71) is the exception.
2. **Strongly Roche-filling** clusters (r_h/r_t ≳ 0.15). They are distant halo clusters (Pal 5,
   NGC 5053, NGC 5466) or bulge clusters.
3. **Dynamically very old, depleted-MF** clusters (log N_relax > 1.4, α > −0.3). Most are
   bulge or disc clusters with high extinction (NGC 6535, 6544, 6366, ...). NGC 6171, 6144 and
   6352 are the Gaia-reachable ones.
4. **Dynamically young, low-density outer-halo** clusters (log N_relax < 0.3: NGC 5024, 5053,
   5466, 6101, 2419). Their central σ is ≤ 0.08 mas/yr, near the Gaia systematic floor of
   ~0.025 mas/yr (Vasiliev & Baumgardt 2021). They need LOS velocities, not Gaia PMs.
5. **Massive clusters on very eccentric, plunging orbits**: NGC 2808, NGC 7089 (e ≈ 0.86–0.91,
   peri ≈ 1 kpc).

## 3. Population trends relevant to DF modelling

See `c_trends.png` and `correlations.csv`; ρ is Spearman's rank correlation.

**Rotation.**
* 25 of the 62 GCs with Sollima et al. (2019) measurements show detected rotation. The median
  A/σ₀ among them is 0.24.
* Rotation correlates with Harris ellipticity: ρ = +0.33, p = 0.02, N = 49.
* In our survey, Sollima's A/σ₀ against our own member-count ε gives ρ = +0.93
  (p = 6×10⁻⁷, N = 15). The rotation–flattening link of SURVEY.md §3.2 is therefore not a
  quirk of our measurement.
* In the Baumgardt/Sollima numbers, the correlation of A/σ₀ with T_rh is weak: ρ = +0.09 with
  the error cut, +0.23 (p = 0.08) without it. Bianchini et al. (2018) and Kamann et al. (2018)
  do report a correlation between rotation and relaxation time, so the sign is expected. Our
  crude test is just not sensitive to it.
* With mass: ρ = +0.20, p = 0.16.
* Rotation is therefore **common, not confined to the most massive clusters, and accompanied by
  flattening**.

**Mass function and equipartition.**
* α rises strongly with dynamical age: ρ = +0.65, p = 3×10⁻²¹, N = 167. This is the known
  result of Sollima & Baumgardt (2017) and Baumgardt et al. (2023).
* The population spans α = −2.8 to +1.5. Low-mass-star depletion is therefore a first-order
  structural parameter, not a detail.
* η_c clusters tightly around −0.35 ± 0.08 and η_h around −0.10 ± 0.03, with clear trends with
  N_relax (ρ = −0.49 and −0.60). Every cluster is in partial equipartition, never full. This
  matches Watkins et al. (2022), who measured it directly with HST for 9 GCs.
* **Check against the survey:** with the 47 Tuc tracer masses (HST faint 0.63 M☉, bright
  0.78 M☉; PLAN.md), the N-body η values predict a faint/bright σ ratio of 1.00–1.03 at r_h
  (η_h) and 1.04–1.09 in the core (η_c). We observe 1.03–1.10 (SURVEY.md §3.5), between the
  two. The mild faint-star excess is the **population norm** and is quantitatively what
  partial equipartition predicts. It also implies δ ≈ 0.1–0.4 in LIMEPY terms, depending on
  radius, consistent with PLAN.md's "δ ≈ 0.1–0.2 at r_h". The effect is small but universal,
  so mass-dependent kinematics are needed for any precise fit, whatever the cluster.

**Roche filling and truncation.**
* r_h/r_t does not correlate with N_relax across the population: ρ = +0.06.
* LIMEPY g falls with dynamical age: ρ = −0.47, p = 10⁻⁵, N = 80. Dynamically old clusters have
  sharper, King/Woolley-like edges; young ones have Wilson-like extended envelopes.
* The population median is g = 1.59 (interquartile range 1.18–2.15). Only 19% of clusters have
  g < 1, i.e. are more truncated than King. The survey spans g = 0.18 (M4) to 2.69 (NGC 288).
  **Most GCs are less truncated than King.** This agrees with our outer σ ∝ R^−0.5 being above
  the c-matched King curves (SURVEY.md §3.4).
* The potential-escaper fraction is small within r_t: median log f_PE = −2.4, 10–90% from
  −4.7 to −1.7. It grows for smaller pericentres (ρ = −0.28, p = 0.01) and higher
  concentrations (ρ = +0.31). This matches de Boer et al. (2019).
* Potential escapers matter only near r_J, i.e. in our last bins (0.4–0.6 r_t) at most.

## 4. Do the survey's qualitative findings track cluster parameters? (hints only)

See `d_survey_vs_params.png` and `f_aniso_vs_filling.png`. About 80 rank correlations were
computed (`correlations.csv`). At that number, a couple with p ≈ 0.01 are expected by chance.

* **Anisotropy sign vs Roche filling, slow rotators only** (v/σ < 0.3 at r_h, N = 10):
  - The mean t correlates with r_h,m/r_J(peri): ρ = +0.79, p = 0.006.
  - The radially biased clusters (NGC 3201, 6752, 6397) are underfilling at pericentre
    (r_h/r_J ≈ 0.09–0.11).
  - The tangential or marginally tangential ones (M4, M55, NGC 288, M10) are the most filling
    (0.15–0.34).
  - This is what N-body models predict: Tiongco, Vesperini & Varri (2016) find that initially
    underfilling clusters develop radial anisotropy beyond r_h. Initially filling clusters never
    develop significant radial anisotropy and become isotropic or mildly tangential outside.
  - With Baumgardt's r_t instead of r_J(peri) the correlation is weaker (ρ = +0.32). With
    pericentre alone it is ρ = −0.59. So "tidal stress at pericentre" is the operative
    variable, if any.
  - **Caveats.** This is a single a-posteriori split. r_J uses a crude flat-V_c potential. M4
    and M55 are also the bulge-adjacent, low-σ-in-mas/yr clusters that SURVEY.md flags for
    possible Gaia systematics.
* **Fast rotators break the pattern.** 47 Tuc, M5 and ω Cen are the most underfilling clusters
  in the sample, yet their total ratio t is tangential (1.08–1.16). In these the rotating
  component itself carries tangential energy (THEORY.md §10.3). So "underfilling → radial"
  holds, if at all, only for the non-rotating part.
* **Dynamical age does not separate the anisotropy classes**: for slow rotators, ρ(N_relax, t)
  = −0.02. Radial clusters span log N_relax = 0.42–1.37 and tangential ones −0.24–1.14. Watkins
  et al. (2015) and Jindal et al. (2019) linked radial anisotropy to long relaxation times
  (dynamical youth). Our sample does not reproduce that, once rotation is included.
* **Concentration:** more concentrated clusters are more radial at 3–8 r_h (ρ = −0.52,
  p = 0.05, all 15). This is driven by the core-collapsed M15, NGC 6752 and NGC 6397. The excess of
  the outer σ slope over the c-matched King slope also grows with c: ρ(c, slope − King slope)
  = +0.62. That mostly reflects the steep high-W0 King reference, not the data, since the
  observed slopes themselves do not depend on c.
* **Rotation tracks mass** within the survey (ρ(log M, v/σ at r_h) = +0.82). It also tracks
  underfilling (ρ(r_h/r_J, v/σ) = −0.78). These two are themselves correlated, since massive
  clusters have large r_J. The population data do not show a strong mass dependence
  (ρ = +0.20), so the survey's "only massive clusters rotate strongly" pattern may partly be a
  sample effect. NGC 4372 and NGC 6838 (§6) test it.
* **Outer slope:** all 14 measured slopes (−0.40 to −0.58) show no significant correlation with
  N_relax, filling, pericentre or g (p > 0.1). The flat-ish outer profile looks generic.

## 5. What the literature leads us to expect

The references below were checked against arXiv/ADS abstracts on 2026-12-04. Claims beyond the
abstracts are marked as unverified.

* **Anisotropy.**
  - Watkins et al. (2015, HSTPROMO II; arXiv:1502.00005, doi:10.1088/0004-637X/803/1/29), 22
    GCs: cores isotropic to 1% (σ_t/σ_r = 0.992 ± 0.005). Mildly radial near r_h (0.8–1.0),
    with larger deviations in clusters with longer relaxation times. More flattened clusters are
    more anisotropic.
  - Jindal, Webb & Bovy (2019; arXiv:1903.11070, doi:10.1093/mnras/stz1586), Gaia DR2 for 11
    nearby GCs: isotropic cores, then radial anisotropy out to ~4 r_h, then isotropic. Radial
    anisotropy reported in 47 Tuc, M3, M13, M15, ω Cen and M22. They interpret it as
    underfilling or dynamically young clusters versus filling or old ones.
  - Vasiliev & Baumgardt (2021; arXiv:2102.09568, doi:10.1093/mnras/stab1475), Gaia EDR3:
    radial **or tangential** PM anisotropy in about a dozen of the richest clusters.
  - Our survey reproduces the about-the-mean radial signal in 47 Tuc, M22 and ω Cen. Once
    ⟨v_T⟩² is included, it vanishes or turns tangential. **Whether the earlier radial detections
    in rotators are partly rotation depends on how each paper defined σ_T. That is not verified
    here and should be checked before claiming disagreement.**
  - Theory: Tiongco, Vesperini & Varri (2016; arXiv:1511.02236, doi:10.1093/mnras/stv2574). See
    §4.
  - The user asked about "Sollima et al. 2019" on anisotropy. I could verify only Sollima,
    Baumgardt & Hilker (2019) on **rotation** (below). I did not confirm a separate 2019
    Sollima anisotropy paper and cite none.
* **Rotation.**
  - Bianchini et al. (2018; arXiv:1806.02580, doi:10.1093/mnras/sty2365), Gaia DR2: plane-of-sky
    rotation at > 3σ in 11 of 51 GCs, plus 11 at 2σ. V/σ ≈ 0.08–0.51, correlated with
    relaxation time.
  - Kamann et al. (2018, MUSE; arXiv:1710.07257, doi:10.1093/mnras/stx2719): significant central
    rotation in 13 of 22 GCs. Linked to ellipticity and to relaxation time, which suggests a
    primordial origin with gradual dissipation by relaxation.
  - Sollima, Baumgardt & Hilker (2019; arXiv:1902.05895, doi:10.1093/mnras/stz505): 3D rotation
    in 15 of 62 GCs, weakly correlated with r_h and T_rh. No alignment with orbital poles.
  - Theory: Tiongco, Vesperini & Varri (2017; arXiv:1704.05918, doi:10.1093/mnras/stx853).
    Rotation decays as mass is lost but can survive tens of relaxation times at non-negligible
    V/σ.
* **Equipartition.** Watkins et al. (2022, HSTPROMO VII; arXiv:2206.05300,
  doi:10.3847/1538-4357/ac77f7), 9 GCs: all in partial equipartition, none near full. η
  correlates most strongly with the number of relaxation times. No significant radial trend in η
  was detected.
* **Mass functions.** Sollima & Baumgardt (2017; arXiv:1708.09529, doi:10.1093/mnras/stx1856)
  and Baumgardt, Hénault-Brunet, Dickson et al. (2023; arXiv:2303.01636,
  doi:10.1093/mnras/stad631): global MF slopes correlate strongly with relaxation time and
  remaining lifetime. The IMF is bottom-light in massive clusters.
* **Outskirts and escapers.**
  - Claydon, Gieles & Zocchi (2017; arXiv:1612.02253, doi:10.1093/mnras/stw3309): potential
    escapers (energetically unbound stars still inside r_J) can flatten the outer σ profile. Their
    importance depends on cluster mass, orbital frequency and the Galactic mass profile.
  - Claydon, Gieles & Varri (2019; arXiv:1903.05954, doi:10.1093/mnras/stz1109): the SPES
    models.
  - Gieles & Zocchi (2015; arXiv:1508.02120, doi:10.1093/mnras/stv1848): LIMEPY, with
    truncation g and anisotropy radius r_a.
  - de Boer et al. (2019; arXiv:1901.08072, doi:10.1093/mnras/stz651): King and Wilson fits are
    too simple. LIMEPY truncation radii match Jacobi radii. f_PE correlates with pericentre,
    luminosity and concentration. r_h/r_J correlates with g and f_PE.
* **Dark matter.**
  - Conroy, Loeb & Spergel (2011; arXiv:1010.5783, doi:10.1088/0004-637X/741/2/72): the outer
    density profiles of the isolated halo GCs NGC 2419 and MGC1 argue against extended DM halos.
  - Ibata, Nipoti, Sollima et al. (2013; arXiv:1210.7787, doi:10.1093/mnras/sts302), NGC 2419:
    < 6% DM within the tidal limit for Michie models. More general Jeans models allow more, so
    a halo is not fully excluded.
  - Peñarrubia, Varri & Breen (2017; arXiv:1706.02710, doi:10.1093/mnrasl/slx094): GCs embedded
    in DM would build bound stellar envelopes beyond the nominal tidal radius.
  - The cleanest DM tests are therefore isolated outer-halo clusters. Our nearby, tidally
    stressed sample is where potential escapers are expected to **mimic** a DM-like outer σ
    (Claydon et al. 2017).

## 6. Recommended extra clusters for the Gaia sample

These are chosen from `candidates.csv`: ≥ 1500 EDR3 members, E(B−V) ≤ 0.45, r_h ≥ 0.75′, and not
a reddened bulge field. Each fills a specific gap. The columns are central σ₀ in mas/yr, which
sets how far out Gaia can measure σ, and the number of Gaia EDR3 members.

| Priority | Cluster | Why | σ₀ [mas/yr], N_EDR3 |
|---|---|---|---|
| A | **NGC 5272 (M3)** | Clear rotator (A/σ₀ = 0.21) that is nearly round (ε = 0.04): tests the rotation–flattening link. Dynamically young (log N_relax = 0.58). Jindal et al. claim radial anisotropy, so this tests whether it is rotation. E(B−V) = 0.01. | 0.17, 8,992 |
| A | **NGC 6205 (M13)** | Rotator (0.17, ε = 0.11) with the most extended envelope of any feasible cluster (g = 2.63). Jindal radial claim as above. | 0.25, 9,638 |
| A | **NGC 4372** | Low-concentration (c = 1.32), dynamically young (0.45), **non-massive rotator** (A/σ₀ = 0.31, ε = 0.15). All the survey's strong rotators are massive and concentrated. Differential reddening (E(B−V) = 0.39). | 0.16, 2,552 |
| A | **NGC 6171 (M107)** | Dynamically old (1.33), **strongly depleted MF** (α = −0.20, beyond the survey's maximum), sharp truncation (g = 0.43), peri 1.2 kpc. Tests the strong-tidal-field, equipartition-advanced regime. | 0.15, 1,668 |
| A | **NGC 6838 (M71)** | **Low mass** (3.8×10⁴ M☉, below the survey's minimum). Depleted MF (−0.17), D = 4 kpc, rotation detected (0.28). Low latitude (b = −4.6°), so field modelling matters. | 0.14, 3,021 |
| A | **NGC 6362** | Low concentration (1.24), **Roche-filling** (r_h/r_t = 0.14), α = −0.49, little rotation, low extinction. A clean test of "filling → tangential" (§4). | 0.10, 5,678 |
| A | **NGC 2808** | Massive (8×10⁵ M☉), **very eccentric orbit** (e = 0.86, peri 1.1 kpc), very underfilling, rotator. Dense: Gaia usable only outside ~2 r_h; HST exists. | 0.29, 4,740 |
| A | **NGC 7089 (M2)** | The most eccentric feasible orbit (e = 0.91, peri 0.9 kpc). Massive rotator (0.27). Distant (11.7 kpc). | 0.20, 3,091 |
| B | NGC 6341 (M92) | Compact, eccentric (0.79), metal-poor rotator; a second test of plunging orbits. | 0.23, 4,365 |
| B | NGC 6352 | Very truncated (g = 0.16), filling (0.15), α = −0.37, nearly circular orbit (e = 0.12). Bulge direction. | 0.13, 2,335 |
| B | NGC 6144 | The most depleted MF that is feasible (α = +0.07), g = 0.22, filling (0.17). Heavy differential reddening near ρ Oph. | 0.10, 1,586 |
| B | NGC 4590 (M68) | **Weak tidal field** (peri 8.9 kpc), steep MF (−1.17), g = 2.46. Cold, near the Gaia floor; best with LOS. | 0.08, 3,284 |
| B | NGC 6723 | Filling (0.13), low eccentricity (0.15), α = −0.33. | 0.15, 2,330 |

These are wanted scientifically but are not Gaia-PM-feasible:
* NGC 5024, 5053, 5466, 6101 and 2419: the dynamically youngest, low-density halo clusters, with
  σ₀ ≤ 0.08 mas/yr. NGC 2419 is also the DM test case.
* NGC 6535, 6544 and 6366: depleted, dynamically old, high extinction.

These need LOS spectroscopy or HST.

## 7. Implications for models

**Features likely needed across the population, not just for our 15:**

1. **Rotation, with flattening.** About 40% of GCs with good data rotate (A/σ₀ ~ 0.1–0.5), and
   rotation goes with ellipticity in the population too. A spherical f_even + odd-L_z family is a
   first approximation only. An axisymmetric (flattened) rotating family is needed generically,
   and anisotropy must be judged from rotation-inclusive moments.
2. **Mass-dependent kinematics (multi-mass, partial equipartition).** All GCs show partial
   equipartition, with η_c ≈ −0.35 and η_h ≈ −0.10 in the N-body fits; Watkins et al. (2022)
   measure it directly. Our 3–10% faint-star excess matches. The MF slope ranges over
   α ≈ −1.4 to +0.4 (10–90%). MF and δ (or equivalently η) must be free parameters, not fixed
   to 47 Tuc values.
3. **Flexible truncation.** LIMEPY g has median 1.6, and only 19% of GCs have g < 1. g falls with
   dynamical age. A King-only (g = 1) outer boundary is wrong for most clusters, so g (or an
   equivalent energy-truncation shape) must be free over ~0–2.7.
4. **Anisotropy of either sign beyond r_h, with an isotropic core.** Isotropic cores are
   universal (Watkins et al. 2015). Beyond r_h, both mild radial (β ≈ 0.1–0.2) and mild
   tangential anisotropy occur in the population (Vasiliev & Baumgardt 2021; our survey). The
   anisotropy family must allow β < 0 at large radius: β(E)-Cuddeford–Louis with a negative
   branch, or h(c). Osipkov–Merritt (β → 1) is excluded. Radially-biased-only LIMEPY/Michie
   (r_a) can describe only the underfilling slow rotators.
5. **Potential escapers / tidal boundary physics**, but only near r_J. f_PE is ≲ 1–2% inside
   r_t for most GCs and grows for small pericentres. It matters for our last bins and for any
   DM claim, not for the bulk of the profile.

**Parameters that must be free per cluster:** W0 (or the central potential), g, r_a or the β(E)
shape parameters including the sign of β, rotation amplitude and scale, inclination,
flattening, MF slope (or tracer-mass mapping), δ, distance (PLAN.md: 47 Tuc kinematic distance
tension), and M/L. **Not needed generically:** a central IMBH, since no σ rise is seen and the
data cannot test < 1% black holes. **Probably not needed:** dark matter. The expected
signatures overlap with escapers in tidally stressed clusters, and the clean tests are outer-halo
clusters we cannot observe with Gaia.

**What our sample cannot tell us:**
* The behaviour of low-mass (< 8×10⁴ M☉), strongly Roche-filling (r_h/r_t > 0.15) and very
  depleted-MF clusters. This is about a third of the GC population.
* Dynamically young, low-density outer-halo clusters, the regime where primordial anisotropy
  and DM would be clearest.
* Whether "underfilling → radial, filling → tangential" (§4) is real. It rests on 10 slow
  rotators and needs at least NGC 6362, 6352, 6171 and M71 added.
* Whether strong rotation is confined to massive clusters (test: NGC 4372, M71) or tied to
  flattening (test: M3).
* Plunging-orbit effects (tidal shocks) on the outer anisotropy and σ profile (NGC 2808, M2).

**Recommended additions, in order:** NGC 5272, 6205, 4372, 6171, 6838, 6362, 2808, 7089, then
6341, 6352, 6144, 4590 and 6723 (§6). Adding the A list brings the Gaia sample to 23 of the
~35 Gaia-feasible GCs. The remaining gaps can then only be closed with LOS or HST data.

## 8. Caveats

* Every population parameter is a catalogue value derived from models:
  - T_rh, η, MF, r_t and M_ini come from Baumgardt's N-body grid and orbit integrations.
  - g and f_PE come from single-mass fits to Gaia DR2 densities.
  - Correlations between model-derived quantities (η vs N_relax, MF vs N_relax) are partly built
    in.
* r_J(peri) assumes a flat 220 km/s rotation curve. It is unreliable for peri ≲ 2 kpc, which
  includes M4 and NGC 362, and its absolute values are not physical Roche-lobe fractions.
* Harris (2010) ellipticities exist for only 100 GCs and are heterogeneous.
* The Gaia-feasibility cut is a heuristic, not a simulation of our pipeline.
* The rotation sample (Sollima et al. 2019) contains 62 GCs that are themselves biased toward
  well-observed clusters.
* The survey trends use 15 (or 10) clusters, with ~80 correlations computed. Treat every
  survey-internal p-value as exploratory.
