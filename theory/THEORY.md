# THEORY — Anisotropic distribution-function models of globular clusters

This document records the theory behind the project, the derivations we rely on, and the
reasoning behind each modelling choice. It is meant to be read top to bottom by someone who
knows basic stellar dynamics (Binney & Tremaine level) but has not followed the project.
Equation numbers of the form (3.xx) refer to the provided excerpt of Binney's text
(`binney-text.pdf`, Chapter 3 "Mean-field theory II: Models", §3.2–3.3, pp. 128–139).
Equation numbers of the form (T.n) are local to this document.

Conventions: Φ(r) < 0 is the potential, zero at infinity unless stated; E = ½v² + Φ is the
specific energy (bound stars have E < 0); L = |x × v| is the specific angular momentum;
v_r, v_t are radial and tangential speeds; G is the gravitational constant. Where a model is
tidally truncated we use the relative potential ψ = Φ_t − Φ and relative energy ε = Φ_t − E
so that ψ, ε > 0 inside the cluster.

---

## 1. What we are trying to do

A globular cluster (GC) in steady state is described by a distribution function (DF)
f(x, v) ≥ 0. By the Jeans theorem a steady-state DF depends on (x, v) only through
integrals of motion. For a spherical, non-rotating system the natural choice is f(E, L).
If f depends on E alone ("ergodic") the velocity distribution is isotropic everywhere.
Real GCs are not expected to be isotropic: two-body encounters in the dense core scatter
stars onto energetic, low-angular-momentum (radial) orbits, so the outer parts should be
radially biased, while symmetry forces isotropy at the centre (§4 below). Tidal stripping
by the Galaxy preferentially removes radial orbits near the tidal radius and can make the
outskirts isotropic or even tangential again.

The project: build families of anisotropic f(E, L) (and later f(E, L, L_z) to include
rotation), generate the self-consistent potential, predict every observable that Gaia DR4
(plus HST and MUSE) measures, and fit the models star by star to real clusters. The
science questions are:

1. What is the radial anisotropy profile β(r) of GCs, and which DF families describe it
   naturally and stably?
2. How much dark matter can a GC contain? (Anisotropy is the main systematic: radial bias
   and extra mass both alter the outer velocity-dispersion profile.)
3. Can anisotropy mimic a central intermediate-mass black hole (IMBH)? (Binney Fig 3.7.)

---

## 2. Moments and the anisotropy parameter

For a spherical f(E, L), at radius r, use velocity-space polar coordinates (3.33):
v_r = v cos η, v_t = v sin η, so that L = r v sin η and d³v = 2π v² dv sin η dη.

  ρ(r)        = ∫ d³v f                                          (T.1)
  ρσ_r²(r)    = ∫ d³v v_r² f
  ρσ_t²(r)    = ∫ d³v v_t² f       (σ_t² = σ_θ² + σ_φ², two components)

The anisotropy parameter (Binney's B, eq 3.37; conventionally β):

  β(r) = 1 − σ_θ²/σ_r² = 1 − σ_t²/(2σ_r²).                       (T.2)

β = 0 isotropic, β → 1 purely radial, β → −∞ purely circular.

The density integral in energy form: with v = √(2(E−Φ)), v² dv = v dE,

  ρ(r) = 2π ∫_Φ^0 dE √(2(E−Φ)) ∫_0^π dη sin η f(E, r√(2(E−Φ)) sin η).   (T.3)

For an ergodic DF this reduces to the familiar ρ = 4π ∫_Φ^0 f(E) √(2(E−Φ)) dE.

---

## 3. Observables

### 3.1 Projected moments (what Gaia, HST and MUSE measure)

Place the line of sight along z, projected radius R, r = √(R² + z²). For a spherical
system with σ_θ = σ_φ (no rotation) the line-of-sight, projected-radial and
projected-tangential velocity dispersions are (e.g. Strigari, Bullock & Kaplinghat 2007;
van der Marel & Anderson 2010):

  Σ(R)            = 2 ∫_R^∞ ρ r dr / √(r²−R²)                                (T.4)
  Σσ_los²(R)      = 2 ∫_R^∞ ρσ_r² (1 − β R²/r²)       r dr / √(r²−R²)        (T.5)
  Σσ_pm,R²(R)     = 2 ∫_R^∞ ρσ_r² (1 − β + β R²/r²)   r dr / √(r²−R²)        (T.6)
  Σσ_pm,T²(R)     = 2 ∫_R^∞ ρσ_r² (1 − β)             r dr / √(r²−R²)        (T.7)

Why proper motions matter: with only σ_los(R) the anisotropy β(r) and the mass profile
M(r) are degenerate (the "mass–anisotropy degeneracy"; Binney Fig 3.7 shows radial bias
raising the central σ_los just as a black hole would). The ratio σ_pm,T/σ_pm,R depends
almost only on β, so Gaia/HST proper motions break the degeneracy. Proper motions μ in
mas/yr convert to km/s as v = 4.74047 μ D, with D in kpc — so the distance D is a fitted
parameter (with a prior), and the same D links PM and LOS dispersions.

### 3.2 The full line-of-sight velocity distribution (LOSVD)

Moments throw information away (3.2.1, end): the LOSVD

  ℓ(v_los | R) = (1/Σ(R)) ∫ dz ∫∫ dv_x dv_y f(E, L)                          (T.8)

carries the shape of the velocity distribution (e.g. its kurtosis, Gauss–Hermite h₄),
which differs between DF families with the same β(r). Radially biased systems have
flat-topped/peaked LOSVDs at different radii than isotropic ones. We will compute (T.8)
either by direct quadrature or by Monte-Carlo sampling the DF, and the analogous
distributions of the two proper-motion components.

### 3.3 Practical complications (recorded so they are not forgotten)

* Perspective effects: 47 Tuc spans ~1° and has a large systemic proper motion; the
  projection of its bulk motion onto different lines of sight creates apparent rotation /
  expansion. Positions are mapped to a cluster-centred orthographic frame and the
  systemic 3D velocity is projected properly at each star (van de Ven et al. 2006).
* Binaries inflate σ_los. Gaia DR4 epoch RVs and MUSE multi-epoch data allow flagging.
* Mass segregation: observed stars (giants, upper main sequence) are more massive than the
  mean and are more centrally concentrated / kinematically colder. Single-mass models
  will be fitted first; multi-mass is a later extension.
* Selection: Gaia is very incomplete in crowded cores. We therefore fit the kinematics
  *conditional on position* (we do not ask the model to predict Gaia star counts), and fit
  the surface-density profile Σ(R) from a dedicated photometric profile.

---

## 4. Constraints every DF must satisfy

1. Positivity, f ≥ 0. Inversion schemes do not guarantee this; must be checked.
2. Central isotropy. At r = 0 every star's velocity is radial, so the distribution of
   v_r at L = 0 is the velocity distribution in every direction. Just off-centre the
   tangential velocities are governed by the L-dependence of f. Continuity of the velocity
   distribution in a cored system therefore requires (3.47)

     lim_{L→0} ∂f/∂L = 0.                                                   (T.9)

   (For f = h(L) f₁(E) this is lim dh/dL = 0, eq 3.48.)
3. Cusp–anisotropy relation (An & Evans 2006): if ρ ∝ r^{−γ} and β → β₀ at the centre,
   then γ ≥ 2β₀. GCs have cores (γ ≈ 0) except core-collapsed clusters, so β₀ ≤ 0 is
   required — consistent with (T.9).
4. Stability: strongly radially biased systems suffer the radial-orbit instability.
   A common rule of thumb is 2K_r/K_t ≲ 1.7 (K = kinetic energy in radial/tangential
   motion). Models violating it are flagged; N-body tests can be added later.

---

## 5. Building models: inversion (Mode I) vs forward integration (Mode II)

Note on terminology: Eddington's inversion determines the *DF* given ρ(r) and Φ(r); it
does not give the potential. The potential always comes from Poisson's equation
∇²Φ = 4πG ρ_total. There are two complementary routes.

**Mode I — inversion.** Choose ρ_*(r) (an analytic profile, or a deprojection of the
observed Σ(R)), choose Φ (self-consistent: ρ_total = ρ_*, or including dark matter /
a black hole), express ρ_* as a function of Φ (requires Φ monotonic in r), and solve an
integral equation for the energy part of the DF. Great for validation (analytic answers
exist) and for asking "what DF does this density need in this potential?" — e.g. "is
there any positive DF if we add this much dark matter?".

**Mode II — forward.** Choose a functional form for the energy part f₁(E) (e.g. King's
lowered isothermal, eq 3.4 of the text, which goes to zero at the tidal energy) and an
anisotropy factor; integrate

  dM/dr = 4π r² ρ(r; Φ),   dΦ/dr = G M / r²                                  (T.10)

outward from the centre until ρ = 0. This naturally produces tidally truncated GC-like
models and is how Michie / LIMEPY models are built. Models with circularity-dependent
anisotropy need iteration (§9).

---

## 6. Constant-anisotropy models (Binney §3.2.1) — a toy, and why it fails

f(E, L) = L^{−2β} f₁(E) (3.32) gives β(r) = β exactly at all radii (3.34–3.37), using

  ∫_0^π dη sin^γ η = √π Γ((γ+1)/2) / Γ(γ/2 + 1)   (3.35, written with Γ)     (T.11)

and Eddington's inversion generalises to an Abel equation (3.39). Analytic Hernquist
results (3.41, 3.43) are our first code tests.

**Correction to (3.43).** For β = −½ the factor h = L, and ∫_0^π sin²η dη = π/2, so (3.38) gives
ρ = 2π² r ∫_Φ^0 (E − Φ) f₁(E) dE. Differentiating twice with respect to Φ,

  f₁(E) = (1/2π²) d²(ρ/r)/dΦ² |_{Φ=E}.

For Hernquist (G = M = a = 1), ψ = −Φ, r = (1−ψ)/ψ, ρ/r = ψ⁵ / (2π(1−ψ)²), which gives

  f₁ = ψ³ (10 − 10ψ + 3ψ²) / (2π³ (1−ψ)⁴) = (−Φ̃)³ (5 + 5Φ̃ + (3/2)Φ̃²) / (π³ (1+Φ̃)⁴).   (T.11a)

The printed (3.43) has 3Φ̃² in place of (3/2)Φ̃². Numerically (T.11a) reproduces the
Hernquist density to 4e-12, and the printed form misses it by up to 92%
(`tests/validate_binney.py`, test T3). The same method for β = +½ (h = 1/L, η integral = π)
gives f₁ = −(1/2π²) d(rρ)/dΦ = 3E²/(4π³), in agreement with (3.41).

Why unrealistic: for β > 0 the v_t-distribution diverges as v_t → 0, for β < 0 it vanishes
there; and dh/dL = −2β L^{−2β−1} violates (T.9) for every β ≥ −½. A constant-β model with
β > 0 also forces a central cusp ρ ∝ r^{−2β} (directly visible from the r^{−2β} prefactor
in 3.38).

---

## 7. Our energy-dependent β(E) idea — analysis and the corrected version

### 7.1 The idea

Let β depend on energy:

  f(E, L) = L^{−2β(E)} f₁(E),   β(E) ≈ 0 for deeply bound E, rising toward the edge. (T.12)

Intuition: deeply bound stars live in the centre, which should be isotropic; loosely
bound stars live in the outskirts, which should be radially biased.

### 7.2 What it gives

Repeating the derivation of (3.38) with β → β(E) (all η and v integrals are at fixed E,
so they go through unchanged):

  ρ(r) = 2π^{3/2} ∫_Φ^0 dE  r^{−2β(E)} [2(E−Φ)]^{½−β(E)}
                       × Γ(1−β(E)) / Γ(3/2−β(E)) · f₁(E).                    (T.13)

Similarly each energy shell contributes to ρσ_r² and ρσ_t² in the fixed ratio
σ_t²/σ_r² = 2(1−β(E)) of (3.36). Writing P(E; r) for the contribution of energy E to
ρσ_r²(r), it follows that

  β(r) = ∫ dE β(E) P(E; r) / ∫ dE P(E; r),                                  (T.14)

i.e. the local anisotropy is the pressure-weighted average of β(E) over the energies
present at r. This is a neat interpretation and confirms the intuition *away from the
centre*.

### 7.3 The problem: it fails at the centre

Isotropy at the centre is a statement about L → 0, not about E → Φ(0). In a cored
cluster, stars of *every* energy — including loosely bound ones on radial orbits — pass
through the centre. In (T.13) every energy contributes a factor r^{−2β(E)}, so as r → 0

  ρ(r) ∝ r^{−2 β_max}   (up to logarithmic factors), β_max = max_E β(E) over occupied E.

So any energy with β(E) > 0 forces a central density cusp and a discontinuous central
velocity distribution, no matter how small β is at the most bound energies.

How fast the asymptote is reached depends on how well populated the energies with the
largest β are. If β is largest for loosely bound stars, which is our intuition, those
energies are sparsely populated (f₁ → 0 as ε → 0), and the slope approaches −2β_max only
logarithmically slowly. Numerically (Plummer potential, β(ε) = β_out(1−ε)², validation
F5), for β_out = 0.4 the log-slope is −0.18 at r = 10⁻³b and −0.40 at 10⁻⁶b, still
steepening, and β(10⁻³b) = 0.14 instead of 0. For β_out = 0.1 the effect is tiny over
observable radii (slope −0.02). So the failure is real but mild when β(E) is small and
confined to loosely bound stars. It grows with β_out. Either way it breaks the exact
central-isotropy requirement (T.9), and the corrected form (T.15) costs nothing. Equivalently,
(T.9) fails for every E with β(E) > −½. We will still build (T.12) — as a diagnostic that
demonstrates this numerically — but not use it as a fitting model.

### 7.3a Note on Binney's Fig 3.11

The caption of Fig 3.11 defines the plotted anisotropy as β′ = 1 − ⟨v_t²⟩/⟨v_t²/2 + v_r²⟩.
In terms of the standard β of (T.2) this is β′ = β/(2 − β). Our Cuddeford–Louis Plummer
models (r_a = b) give standard β(10b) = +0.694 (α = +1) and −0.948 (α = −1), which tend to
β → α at large r as (3.55) requires. Converted, these are β′ = 0.531 and −0.322. Those
match the figure's 0.53 and −0.32. So the figure is right, but it does not show the standard β:
the anisotropy of Cuddeford–Louis models is much stronger at large r than the figure suggests.

### 7.4 The corrected version: "β(E) Cuddeford–Louis"

Keep the energy dependence but make the L-dependence switch on only above an
energy-dependent angular-momentum scale L_a(E):

  f(E, L) = f₁(E) · [1 + L²/L_a²(E)]^{−β∞(E)}.                               (T.15)

* L ≪ L_a(E): f ≈ f₁(E), ergodic, so (T.9) holds and the core is isotropic.
* L ≫ L_a(E): f ≈ L_a^{2β∞} L^{−2β∞(E)} f₁(E), i.e. our original idea (T.12).
* With L_a² = 2r_a²|E| and β∞ = α constant this is exactly the Cuddeford–Louis DF
  (3.53–3.54), f = g(E)(1+k)^{−α} with k = L²/(2r_a²|E|). Since L²/|E| is small at small
  radii and large at large radii, k is a surrogate for radius. So (T.15) is the
  generalisation α → α(E) of Cuddeford–Louis, and recovers constant-anisotropy
  outskirts at fixed α.

Proposed parameterisation (2–3 extra parameters): L_a² = 2 r_a² |E| (one scale r_a) and

  β∞(E) = β_out · S((E − E_mid)/ΔE),  S a smooth step (e.g. logistic), or simply
  β∞ constant (= pure Cuddeford–Louis) as the nested baseline.

Density for Mode I (from T.3, using symmetry η → π−η):

  ρ(r) = 4π ∫_Φ^0 dE f₁(E) √(2(E−Φ)) ∫_0^{π/2} dη sin η
                [1 + 2(E−Φ) r² sin²η / L_a²(E)]^{−β∞(E)}.                   (T.16)

This is a Volterra integral equation of the first kind for f₁,
ρ(Φ) = ∫_Φ^0 f₁(E) K(E, Φ) dE, solved by Binney's marching scheme (3.62): factor out the
asymptotic behaviour g ∝ |E|^ν (Box 3.1), discretise E on a uniform grid from E = 0
inward, and solve for one grid value at a time. The η integral is ₂F₁(1, β∞; 3/2; −χ)
(footnote 4) but we evaluate it by quadrature.

**Numerical method.** Binney's marching scheme (piecewise-constant g, collocation at bin
edges, forward substitution) is unstable here. When K vanishes on the diagonal
(K ∝ √(E−Φ) for any h that is finite at L = 0, i.e. every model with central isotropy),
the diagonal matrix elements are O(ΔE^{3/2}), and the errors grow without bound. It works
only for β = ½, where K stays finite on the diagonal. We instead write
f₁ = f_Eddington(ε) · g(s), with s = ln[ε/(ε_max − ε)]. g is a sum of piecewise-linear hats,
and we solve by over-collocated least squares with relative weights and a tiny
second-difference penalty (gcdf/inversion.py). Since g ≡ 1 for an isotropic model, the
unknowns are well scaled. Validated on analytic Hernquist DFs to 1e-4–1e-2.

**Normalisation check (verified).** For β∞ = 0 (T.16) correctly reduces to
ρ = 4π ∫ f₁ √(2(E−Φ)) dE, i.e. a prefactor 4π√2 (E−Φ)^{½} = 2^{5/2}π (E−Φ)^{½}. The text's
kernel (3.61b) has 2^{3/2}π. The difference looks like the factor 2 from v_r taking both
signs (the text points out the same factor in its eq 3.44). Our code uses (T.16). It
reproduces analytic ergodic DFs exactly (validation T1, T5), so (3.61b) as printed is low by
a factor 2. This is a pure normalisation. It does not affect the shape of g or β(r).

---

## 8. Michie and Osipkov–Merritt models (baselines)

* Michie: f = f_King(E) · exp(−L²/(2r_a²σ²)) (3.49). Isotropic inside r_a, radial outside,
  then back to β → 0 at the sharp tidal edge (all stars at apocentre). If r_a is too small
  the model never truncates and grows an infinite radial halo with ρ ∝ r^{−5/2}
  (Fig 3.10); those models are unphysical. The LIMEPY code (Gieles & Zocchi 2015) builds the
  generalised family and is our external cross-check: our King and Michie models agree with
  it to <0.1% in r_t (validation F13; LIMEPY needs the SciPy 1.18 shim in `gcdf/compat.py`).
* Osipkov–Merritt: f = f(Q), Q = E + L²/(2r_a²) (3.50), giving
  β(r) = r²/(r² + r_a²) (from 3.52). Eddington inversion works with E → Q and
  ρ → (1 + r²/r_a²)ρ. Drawback: β → 1 at large r regardless of energy, too radial in the
  outskirts.

---

## 9. Circularity-based models, h(c) (Binney §3.2.6)

Circularity c(E, L) = L / L_c(E) ∈ [0, 1], with L_c(E) the angular momentum of the circular
orbit of energy E (3.63). DF:

  f(E, L) = [1 + h(c)] f₁(E).                                                (T.17)

The energy distribution is (3.65) dP/dE = 2(2π)² f₁(E) ∫_0^{L_c} dL L [1 + h(c)] T_r(E, L),
with T_r the radial period. If

  ∫_0^1 dc c h(c) T_r(E, c L_c) = 0                                           (T.18)

for every E (3.66), dP/dE is the same as for the ergodic model. Binney's Fig 3.8 suggests
the radial density profile then hardly changes. So h changes the *kinematics* at nearly
fixed *structure*, which is useful for fitting. A choice that satisfies (T.18) exactly is (3.67)

  h(c) = A(E) · [sin(2πc)/c] · T_r(E, L_c) / T_r(E, c L_c).                    (T.19)

(Check: c h(c) T_r(E, cL_c) = A T_r(E,L_c) sin 2πc, and ∫_0^1 sin 2πc dc = 0.)
A > 0 boosts low-c (radial) orbits and suppresses near-circular ones (sin changes sign at
c = ½), giving radial bias; A < 0 gives tangential bias. Making A(E) → 0 as E → Φ(0)
enforces central isotropy. Here an *energy-dependent* amplitude is natural, which is the
correct home for the "β depends on E" intuition.

Constraints / checks:
* positivity: 1 + h(c) ≥ 0 for all c bounds |A(E)| (the sinc factor ranges over
  [−~0.22·2π, 2π] times the period ratio); enforced by a bounded parameterisation of A(E).
* (T.9): sin(2πc)/c is even in c, so its contribution to ∂f/∂L vanishes at c = 0;
  the factor T_r(E,L_c)/T_r(E,cL_c) must also be smooth in L² at L = 0. True for cored
  potentials; to be verified numerically.
* Self-consistency: L_c(E) and T_r(E, L) depend on Φ, which depends on f, so the
  model is iterated: trial Φ → L_c, T_r → ρ via (3.68) and (T.10) → new Φ → … until
  converged.

---

## 10. Rotation: f(E, L, L_z)

Many GCs rotate (47 Tuc, ω Cen notably). The cleanest extension keeps all of the above:
add a part that is odd in L_z,

  f(E, L, L_z) = f_even(E, L) · [1 + κ · R(L_z / L)],   R odd, |R| ≤ 1,       (T.20)

e.g. R(x) = tanh(x/δ) or simply x. Because the added term is odd in L_z, it integrates to
zero in the density. ρ, Φ and every inversion above are therefore unchanged (the
Lynden-Bell trick). It produces a mean streaming ⟨v_φ⟩(r, θ) and changes σ_φ about that
mean. The model is no longer strictly isotropic in the tangential plane, and the
projected observables pick up a dependence on the inclination of the rotation axis
(fitted). Flattening from rotation is ignored at this stage. That is a small effect for
most GCs, but a true f(E, L_z, ...) axisymmetric model (Binney §3.3) would be the next
step.

---

### 10.1 Mean streaming separates (derivation used in gcdf/rotation.py)

At (r, θ), θ measured from the rotation axis, use v_r = v cos η, v_θ = v sin η cos ψ,
v_φ = v sin η sin ψ. Then L = r v sin η and L_z = r sin θ · v_φ, so L_z/L = sin θ sin ψ. For
(T.20),

  ρ⟨v_φ⟩(r, θ) = κ Q(sin θ) T(r),
  Q(s) = ∫_0^{2π} sin ψ R(s sin ψ) dψ,
  T(r) = 2 ∫_0^{v_max} v³ dv ∫_0^{π/2} sin²η f_even(E, r v sin η) dη.               (T.20a)

The rotation field is a radial profile times an angular factor, for any f_even and any
odd R. For R(x) = x, Q(s) = π s. We use R(x) = tanh(x/δ)/tanh(1/δ): δ → ∞ gives the
linear case, and small δ gives near-maximal rotation for a given κ. Verified against a
brute-force 3-D velocity integral to 1e-5. Second moments ⟨v_i v_j⟩ are those of f_even,
so the observed dispersions are σ² = ⟨v²⟩_even − ⟨v⟩². In projection, the rotation axis
lies at inclination i to the line of sight. That adds a mean v_los gradient along the
projected major axis, and a mean proper-motion rotation (⟨μ_T⟩ ≠ 0) for i ≠ 90°.

### 10.2 Direction-only vs L_z-scaled odd part

With R = R(L_z/L), as above, the odd part depends only on the orientation of the orbital
plane. Then T(r) stays finite as r → 0 (for an isotropic f_even, T(0) = (π/2)∫v³f dv), so
the mean rotation stays finite arbitrarily close to the centre: the rotation field is
discontinuous at r = 0. That is unphysical for a cored cluster, by the same argument as
§4.2, because it is a non-smooth velocity distribution at the centre. The default in
gcdf/rotation.py is therefore

  f = f_even(E, L) [1 + κ tanh(L_z / L₀)],                                          (T.21)

which switches off for |L_z| ≪ L₀, so ⟨v_φ⟩ rises linearly from the centre. The mean
streaming no longer separates, but it reduces to a 2-D integral:

  ρ⟨v_φ⟩(r, θ) = 2κ ∫ v³ dv ∫_0^{π/2} sin²η f_even G(r sin θ · v sin η / L₀) dη,
  G(a) = ∫_0^{2π} sin ψ R(a sin ψ) dψ   (tabulated once).

Both forms are verified against brute-force 3-D velocity integrals (validation F9).
Parameters: κ (amplitude, |κ| ≤ 1), L₀ (which sets the radius where rotation peaks), and
the inclination of the axis.

### 10.3 Why "even + odd" is not enough: rotation that carries its own tangential energy

**The observation (2026-12-04).** In 47 Tuc the PM dispersions are measured about the
annulus-mean rotation, and σ_T/σ_R ≈ 0.90 there (confirmed with EDR3). But if the mean
rotation is put back into the tangential second moment, √(σ_T² + ⟨v_T⟩²)/σ_R ≈ 1.10–1.20.
The stars carry *more* tangential than radial motion in total, and the "radial anisotropy"
exists only about the rotating mean. NGC 6752, which barely rotates, keeps σ_T/σ_R ≈ 0.94.

**Why that is hard for f_even[1 + κR].** The odd part changes no second moment. For an
isotropic f_even the total ratio is exactly 1 in projection whatever κ is, and the
about-the-mean ratio is then √(1 − v̄_T²/σ²) < 1. Reaching a total ratio of 1.15 needs a
strongly tangential even part, and then near-maximal κ to make the about-mean ratio < 1.
In this family the anisotropy and the rotation are two unrelated knobs.

**Rigid rotator (spherical approximation).** A lowered isothermal in a frame rotating at
angular velocity ω (Wilson 1975; Varri & Bertin 2012):

  f(E, L, L_z) = f_King(ε + ωL_z) Θ(ε),   f_King(x) = A(eˣ − 1)₊.                       (T.25)

ε + ωL_z = −(E − ωL_z) is the binding energy in the rotating frame (the Jacobi integral). In
the untruncated limit the velocity distribution at each point is an isotropic Maxwellian
about the mean ⟨v⟩ = Ω × r, so the rotation is *added on top of* isotropic random motion.
That is exactly the "total tangential > radial, about-mean ≈ isotropic" pattern. Truncation
(ε > 0, and no stars with ε + ωL_z < 0) makes the rotation curve peak and then fall in the
outskirts, and makes the about-mean dispersions mildly anisotropic there.

The true model is flattened at O(ω²). We keep its spherical part: density, potential and
all even moments come from the orientation average over L_z = Lμ with μ uniform on [−1, 1],
which has a closed form (a = ωL, μ_m = max(−1, −ε/a)):

  f_even(E, L) = (A/2) [ e^{ε+aμ_m} (e^{a(1−μ_m)} − 1)/a − (1 − μ_m) ].              (T.26)

As L → 0 this tends to the King f (central isotropy). It grows with L, so the even part is
tangentially biased, by an amount set by ω, i.e. tied to the rotation. The streaming uses
the full f through H(E, L, s) = ∫ sinψ f(E, L, L s sinψ) dψ (numerical, 48 points).
Checks (tests/validate_observe.py): T.26 matches the numerical orientation average to 3e-6;
the streaming matches a brute-force 3-D velocity integral to 5e-5; and ⟨v_φ⟩ → ωR at the
centre to 1e-4, the exact Maxwellian-in-a-rotating-frame result.
Rigid rotation can be combined with any anisotropy factor: f = f_King(ε + ωL_z) h(E, L).

### 10.4 Differential rotation and the monopole approximation

**Differential rotator** (Varri & Bertin 2012, c = 1). The rigid rotator's shift ωL_z grows
without limit, so its rotation rises linearly and becomes too slow near r_h, or, if ω is
large, it dominates the whole cluster. Instead use

  f = f_King(ε + u(L_z)) Θ(ε),   u(L_z) = ω L_z / (1 + (L_z/L₁)²),                      (T.28)

which is rigid for |L_z| ≪ L₁, peaks at |L_z| = L₁ with u_max = ωL₁/2, and → 0 for large
|L_z|, so loosely bound outer stars hardly rotate. We parameterise it by u_max (the peak
energy shift in units of σ²; u_max ~ 1 is needed for v/σ ~ 0.7 near r_h) and by
L₁ = λ r_h σ. The orientation average f_even(E, L) has no closed form here, so h = f_even/f_King
is tabulated on (ln ε, ln L) with 64-point Gauss–Legendre in μ = L_z/L. That table matches
T.26 to 0.5% in the rigid limit (validation O6).

**Monopole approximation (T.29).** For the rigid and differential rotators the part of f
that is even in L_z depends on L_z², i.e. on the polar angle θ: these models are flattened.
The potential is the spherical one from f_even, while density and all velocity moments are
computed from the full f(E, L, L_z) at each (r, θ) (`gcdf/axisym.py`). Jeans' theorem holds
exactly, because f depends only on integrals of the spherical potential. What is neglected
is the quadrupole and higher terms of the flattened density in Poisson's equation, an
O(flattening) error in Φ whose effect on the kinematics is second order. The moment tensor
in (e_r, e_θ, e_φ) is diagonal plus ρ⟨v_φ⟩, because f is even in v_r and v_θ. It is tabulated
on (ln r, sin θ), rotated to Cartesian components, integrated along each line of sight, and
combined over position angle with Σ(R, PA) weights. The annulus is no longer uniform: the
model is flattened, and its isophotal ellipticity is a prediction we can check against the
observed shapes.
* Using the spherical even-part second moments with the full model's mean streaming is
  *wrong* for these families. It gave negative "about-the-mean" dispersions for strong
  rotation, which is how the issue was found.
* Checks (validation O7, O8): the axisymmetric moments match a brute-force 3-D velocity
  integral to 4×10⁻⁵. For the κ-tanh family, where the even part is spherical and both
  methods are exact, the axisymmetric and spherical projections agree to ≤0.5% inside
  0.5 r_t and the model is round.

## 10b. Families as implemented (Mode II, tidally truncated)

All families share the lowered-isothermal energy part (Gieles & Zocchi 2015)

  f₁(ε) = A e^ε P(g, ε)  (g = 1: King, A(e^ε − 1); g = 0: Woolley; g = 2: Wilson),    (T.22)

with ε = ψ − v²/2 measured from the tidal energy. Velocities are in units of σ, lengths
in King radii r₀ = √(9σ²/(4πGρ₀)) (A is rescaled so r₀ = 1). The anisotropy factors are:

| family | h(ε, L) | parameters |
|---|---|---|
| King | 1 | W₀, g |
| Michie | exp(−L²/(2r_a²)) | r_a |
| β(E)-Cuddeford–Louis | [1 + L²/(2r_a²ε)]^{−α(ε)}, α(ε) = α_out + (α_in − α_out) x/(1+x), x = (ε/ε_s)^p | r_a, α_in, α_out, ε_s, (p) |
| circularity | 1 + A(ε) sin(2πc)/c · T_r(E,L_c)/T_r(E,cL_c), A = A₀(1 − ε/W₀)^p | A₀, (p) |
| + rotation | × [1 + κ tanh(L_z/L₀)] (T.21) | κ, L₀, inclination |
| rigid rotator | f_King(ε + ωL_z), even part T.26 (any h may multiply it) | ω, inclination |
| differential rotator | f_King(ε + ωL_z/(1+(L_z/L₁)²)) (T.28), axisym kinematics (T.29) | u_max = ωL₁/2, L₁, inclination |
| + central BH | ψ → ψ_* + GM_•/r (T.23); f₁ → Bahcall–Wolf ε^{1/4} for ε > W₀ (T.24) | μ = M_•/M_*, (p) |

Notes:
* For truncated models the Cuddeford–Louis variable is k = L²/(2r_a²ε), with ε measured
  from the *tidal* energy rather than from E = 0. Then k → ∞ for the loosely bound stars
  near r_t, so their anisotropy is set by α_out. This is the natural place to let tidal
  stripping act: α_out < 0 gives tangentially biased outskirts, as expected if radial
  orbits are removed by the tide.
* α_in ≠ 0 is allowed, but with α_in > 0 the anisotropy at intermediate radii is radial,
  while central isotropy is still guaranteed by the L ≪ L_a limit.
* The circularity family needs L_c(E) and T_r(E, L) of the self-consistent potential, so
  it is iterated (Binney p. 139). It converges in 3–4 iterations to |Δr_t/r_t| < 1e-4.
* A dark-matter density ρ_DM(r) can be added to Poisson's equation in any family.
* The naive L^{−2β(E)} model is kept only as a tracer-in-fixed-potential diagnostic
  (it cannot be normalised at r₀ because f diverges at L = 0).
* Radial-orbit-instability indicator: ξ = 2K_r/K_t, flagged above 1.7.
* Equilibrium check: every family satisfies the spherical Jeans equation
  d(ρσ_r²)/dr + 2βρσ_r²/r = −ρ GM/r² with median relative residual ≲ 5e-4 (validation F12).
  This is independent of Binney's figures.
* Resolved (2026-12-04): Michie models near the critical r_a, where the radial halo stops
  truncating. We find the critical value at r_a = 4.780 r₀ = 4.045b for W₀ = 7 (15.87 r₀ for
  W₀ = 9), whereas Binney's Fig 3.10 implies about 5.2b. LIMEPY (Gieles & Zocchi 2015),
  run with the same DF and units, gives the same critical r_a to 4 significant figures and the
  same r_t, ρ(r) and β(r) (validation F13). So our Michie models are right, and the mismatch
  lies in how Fig 3.10 was drawn or labelled (most likely its r_a unit or W₀), not in the
  physics.

## 11. Dark matter (and black holes): stars as a tracer

Write Φ = Φ_* + Φ_DM (+ Φ_BH = −GM_BH/r). The stellar DF must reproduce ρ_* in the total Φ:
* Mode I: ρ_*(Φ) inverted in the total potential; Poisson includes ρ_DM. As the DM mass
  rises, the inverted f₁ eventually turns negative somewhere. The largest DM mass with a
  positive DF that also fits the kinematics gives an upper limit.
* Mode II: integrate (T.10) with dM/dr = 4πr²[ρ_*(Φ) + ρ_DM(r)].

Halo forms: NFW or cored (e.g. Plummer/Burkert) with mass and scale radius parameters;
for a GC sitting in the Milky Way the DM halo would itself be tidally truncated.
Observational leverage comes from the outskirts (r ≳ r_h up to the tidal radius), where
a halo raises σ and flattens its decline. Radial anisotropy *lowers* the outer σ_los
(Fig 3.7) but leaves its mark in σ_pm,T/σ_pm,R. That is why the anisotropy modelling and
proper motions are what make a DM limit robust. The same reasoning applies to an IMBH
in the core (HST + MUSE data dominate there).

Tidal boundary caveat: King-type truncation (ρ → 0 where Φ = Φ_t) is an approximation.
Real clusters have "potential escapers" beyond the Jacobi radius
(r_J ≈ (GM/(2Ω²))^{1/3} for a flat rotation curve), which mimic a kinematically hot
outer halo. They are a known confusion for DM searches and must be modelled or cut.

### 11.3 Central (intermediate-mass) black hole

**Why the dispersion profile is flat in the data.** A BH of mass M_• dominates the stellar
motions only inside its sphere of influence, roughly r_infl ≈ GM_•/σ². Equivalently (the
definition we use in the code, Merritt 2004), r_infl is the radius where the stellar
mass enclosed equals 2M_•. For 47 Tuc (σ₀ ≈ 12.7 km/s, d = 4.5 kpc) a 2300 M☉ BH gives
r_infl ≈ 0.06 pc ≈ 3″. For NGC 6752 (σ₀ ≈ 8 km/s) a 1000 M☉ BH gives ≈ 3″. Outside r_infl
the core is close to isothermal and σ is flat. Inside it the intrinsic σ² → GM_•/((1+γ)r)
for an isotropic ρ ∝ r^−γ cusp, but the projected σ_los only rises appreciably at
R ≲ r_infl, because every line of sight also passes through the whole core. "Relativistic"
stars are irrelevant: v = √(GM_•/r) is only ~90 km/s at 200 AU from a 2000 M☉ BH, and the
expected number of stars within 0.01 pc is below one.

**Model.** The BH is an exact Kepler term in the relative potential:

  ψ(r) = ψ_*(r) + GM_•/r,   ψ_*(0) = W₀,                                          (T.23)

and Poisson's equation (T.10) is integrated for ψ_* only. So W₀ remains the depth of the
cluster's own potential, and M_• → 0 recovers the BH-free model continuously. The tidal
radius is where the total ψ = 0.

**Energy part.** The lowered isothermal f₁ ∝ e^ε cannot be used inside the BH's well: in
ψ = GM/r it gives ρ ∝ exp(GM/(rσ²)), an infinite mass. Stars more bound than the bottom
of the cluster's own potential (ε > W₀) are bound to the BH, so there we use a power law:

  f₁(ε) = f_LI(ε)  for ε ≤ ε_b,    f₁(ε) = f_LI(ε_b) (ε/ε_b)^p  for ε > ε_b,   ε_b = W₀.   (T.24)

In a Kepler potential an isotropic f ∝ ε^p gives ρ ∝ r^−(3/2+p). p = 1/4 is the
Bahcall–Wolf (1976) cusp, ρ ∝ r^−7/4, which is the steady state of two-body relaxation
around a BH. It is appropriate for GC cores, whose relaxation times are much shorter than
their ages. p = 0 (ρ ∝ r^−3/2) is kept as an option. This follows the approach of Miocchi
(2007) for King models with a central BH. The anisotropy factors need no change: the
β(E)-CL factor → 1 as ε → ∞, and the h(c) amplitude A(ε) vanishes for ε ≥ W₀, so stars
bound to the BH are isotropic in every family.

**Numerics.**
* The integration starts at r ≈ 10⁻⁶ GM_•/W₀, far inside r_infl, with the asymptotic
  cusp mass M_*(r) = 4πρr³/(3 − γ).
* f₁ has a kink at ε_b, which sits at speed v_b = √(2(ψ − ε_b)) inside the velocity
  integral. A single Gauss rule straddling the kink gave Jeans errors of ~10%, so every
  velocity integral is split at v_b (`gcdf/quad.v_rule`).
* The h(c) period-ratio table is uniform in ln ε, so that it covers both the deep BH
  well and the cluster.
* `solve_mode2_bh` fixes the mass ratio μ = M_•/M_* by a secant iteration (3–5 solves).
* **Attainable μ at fixed W₀ is bounded.** Because W₀ is the depth of ψ_* alone, the BH's
  GM_•/r raises ψ at every radius and so raises the King density e^ψ everywhere: M_* grows
  with M_•. μ saturates at about 6% (W₀=5), 2.5% (W₀=7) and 1.1% (W₀=9). Near the ceiling
  the cluster bloats (r_h → 10³ r₀), and beyond it the only solution is a tiny clump bound
  to the BH. Real GCs have μ ≲ 0.5%, so this is a parameterisation limit, not a physical
  one. The fitting grids must stay inside it, or W₀ must be redefined (e.g. as ψ at r_infl).
* **Comparisons at fixed W₀ mix two effects:** the BH cusp, and a change of the cluster's
  overall structure (r_h is 25% larger at μ = 1%, W₀ = 7). Physical comparisons should be at
  fixed observables (r_h, M_*, σ), which is what fitting does.
* Validation F14 checks the slope (7/4), σ_r² r/M_• → 4/11, the Jeans equation with the
  BH included, central isotropy and positivity in all families, the R^−½ rise of σ_los
  inside r_infl, and the sampler.

**Observational leverage.** It comes almost entirely from R ≲ a few r_infl, i.e. the
innermost HST/MUSE bins. Gaia has nothing there. With r_infl of a few arcsec and the
innermost bins at 6–8″, the realistic outcome is an upper limit on M_•. That limit is
degenerate with the central anisotropy, with mass segregation (heavy remnants also
concentrate centrally and raise σ), and with the treatment of the innermost HST errors.

---

## 12. Fitting the data

Per-star likelihood, for star i at projected position R_i with measured velocity vector
u_i (any subset of v_los, μ_R, μ_T), error covariance C_i:

  𝓛_i = η(R_i) · [p_model(u | R_i) ⊛ N(0, C_i + C_sys)](u_i)
        + (1 − η(R_i)) · p_field(u_i).                                        (T.21)

* p_model: first pass a Gaussian with the projected dispersions (T.5–T.7) (plus rotation
  mean); final pass the full model velocity distribution from the DF (T.8), which uses
  the LOSVD shape.
* C_sys: per-dataset systematic floor (Gaia PM spatially correlated systematics at the
  ~0.01–0.03 mas/yr level; HST relative-PM zero point; MUSE velocity zero point).
* η(R): membership fraction (mixture model), p_field from a Galactic model or
  empirically from the cluster outskirts.
* The positional part of the likelihood is taken from a separate fit to the surface-
  density profile Σ(R), because spectroscopic/astrometric selection is non-uniform.
* Parameters: structural (mass, scale, concentration/W₀), anisotropy (r_a, β_out, A, ...),
  distance D (prior from literature), systemic velocity/PM, rotation (κ, inclination),
  DM (mass, scale), nuisance (systematic floors). Sampler: emcee/dynesty.
* Every fit is first tested on mock catalogues drawn from the models with the real error
  and selection properties, to check that anisotropy parameters are recoverable.

### 12.1 Predicting exactly what the data pipeline measures (`gcdf/observe.py`)

The binned profiles are not "σ_R(R) and σ_T(R)" in the abstract. Each is a particular
moment of the stars in an annulus:
* Gaia PMs: one mean (μ_R, μ_T) per annulus is fitted, and σ_R, σ_T are about that mean.
* HST PMs: relative PMs, with solid-body rotation removed by the plate transformations and
  the annulus mean also subtracted, so they too are dispersions about the local mean.
* LOS profile: dispersion about the annulus mean only, so it includes the PA-dependent
  rotation pattern. LOS rotation: separate fits v = v₀ + A sin(PA − PA₀).

Since the odd part of f adds nothing to second moments, with the even part's projected
moments S_RR, S_TT, S_zz (T.5–T.7) and the projected mean streaming v̄(R, PA):

  σ_T,obs² = S_TT(R) − ⟨v̄_T⟩²_ann,   σ_R,obs² = S_RR(R) − ⟨v̄_R⟩²_ann (= S_RR),
  σ_los,prof² = S_zz(R) − ⟨v̄_los⟩²_ann (= S_zz),   A(R) = 2|⟨v̄_los e^{i PA}⟩_ann|.         (T.27)

These are exact moment identities for thin annuli. The PA variation of v̄ correctly stays in
the measured dispersion, as it does in the data. Checked against a 4×10⁵-particle Monte
Carlo of a rotating model viewed at 35° (validation O4: σ to ≤ 1.4%, means to ≤ 0.01σ).

**Scaling.** Shape models are in units r₀ = σ = 1. Physical observables are R[′] = R·r₀[′],
v[km/s] = v·v₀ and μ[mas/yr] = v[km/s]/(4.7405 d[kpc]). Mass is M = M_model v₀² r₀/G. The
three scales (r₀, v₀, d) are fitted per shape model (`fit_scales`, distance prior from
Baumgardt). This is cheap, because the projected curves of a shape model are computed once
and rescaled. d is constrained by PM vs LOS (the kinematic distance), and v₀ and r₀ fix the
mass. Validation O5 recovers (r₀, v₀, d) from a noiseless mock to ≤ 4×10⁻⁴.

**Binned χ² first.** χ² over all binned datasets, with a fractional systematic floor
(default 2%). Mean v_T is compared in absolute value because the sense of rotation is a free
sign. Bins beyond 0.5 r_t (escapers, tides) are dropped. The per-star likelihood (T.21)
replaces this once a family is chosen.

### 12.2 The per-star likelihood as implemented (`gcdf/vdf.py`, `gcdf/likelihood.py`)

**Why switch from binned χ².** A binned σ profile keeps only the second moment of the
velocities in each ring. The star-level Gaia analysis (docs/GAIA_QUALITATIVE.md) showed that
the *shape* of the velocity distributions (how flat-topped or peaked, how lopsided) carries
independent information about anisotropy, and it is exactly what separates anisotropy from
the distance and from mis-estimated measurement errors. A likelihood built star by star uses
all of it, needs no binning choices, handles each star's own errors and membership, and lets
the error scale of each dataset be fitted rather than assumed.

**Step 1: what the model predicts at one projected radius.** At projected radius R the model
predicts a full distribution of the three observable velocity components: (v_R, v_T) in the
plane of the sky (radial and tangential relative to the cluster centre) and v_z along the line
of sight. It is the DF integrated along the line of sight:

  P(v_R, v_T, v_z | R) = (1/Σ(R)) ∫ dz f(E, L),
  E = |v|²/2 + Φ(√(R² + z²)),   L² = (R² + z²) v_T² + (z v_R − R v_z)²,           (T.35)

(for a star at sky position (R, 0) and depth z; L follows from L = r × v). We tabulate it on a
regular 3D velocity grid (50 cells per axis, spanning ± the local escape speed) at 120 radii.
Summing over v_z gives the proper-motion distribution, summing over (v_R, v_T) gives the
line-of-sight distribution, and the normalisation Σ(R) is the projected density. Check: the
second moments of the tables reproduce the existing projection code (`gcdf/project.py`) to
≤7×10⁻⁴ for King, Michie and tangential Cuddeford–Louis models (checked on 36-radius tables).

**Step 2: one star.** A star at R_i with measured velocity u_i (mas/yr or km/s) and error
covariance C_i is either a cluster member or a field star:

  L_i = η · p_cl(u_i | R_i) + (1 − η) · p_field(u_i),                                   (T.36)
  p_cl(u | R) = ∫ P(v | R/r₀) N(u − v/k; s² C_i + f² I) dv.

* k converts model velocities to the data's units: k = 4.7405 d / v₀ for PMs, 1/v₀ for LOS.
  The scales are r₀ (arcmin per model length), v₀ (km/s per model velocity) and the distance d.
* s and f are the dataset's error scale and floor (s is fitted: Gaia errors may be
  underestimated). The full 2D covariance, including the correlation between the R and T
  errors (median |ρ| ≈ 0.3 in Gaia), is used: each grid cell acts as a small Gaussian of the
  cell's own variance (width²/12), so the convolution stays exact to second order even when
  the measurement errors are smaller than a cell.
* p_field: for Gaia, the field-star PM mixture from the membership step (docs/DATA.md §4),
  convolved with the star's (scaled) errors. **Field components that sit on the cluster's own
  PM with dispersions < 0.5 mas/yr are removed**: in NGC 288 the membership fit had put a
  narrow "field" Gaussian right on the cluster (σ = 0.13–0.19 mas/yr), which would absorb the
  cluster's high-velocity wings — precisely the stars that test the DF. For HST, a broad
  Gaussian; for LOS, a 40 km/s Gaussian around the systemic velocity (catches binaries and
  interlopers beyond the escape speed).
* η, the cluster fraction, is *not* fixed by a prior membership cut. It is either maximised
  separately in each spatial cell at every evaluation (velocity-only mode), or replaced by
  the star counts (Step 3).

**Step 3: star counts (positions).** Kinematics alone constrain the cluster's size scale
r₀ only loosely (in mocks ±10%). The positions of the Gaia stars add the projected density.
Treating the stars as a Poisson process with intensity N Σ̂(R) c(R) (cluster) + n c(R)
(field), the extended likelihood is

  ln 𝓛 = Σ_i ln[ N Σ̂(R_i) p_cl,i + n p_field,i ] − N ∫ Σ̂ c dA − n ∫ c dA,               (T.37)

with Σ̂ the model's normalised surface density, N and n the cluster and field numbers (both
maximised exactly at each evaluation), and c(R) the astrometric completeness: the fraction of
all Gaia sources with G < 19 at radius R that pass the quality cuts. The parallax cut is not
part of c, because it removes foreground field stars, not members; that only rescales n. The
integrals cover only the area that was searched: they stop at the edge of the Gaia download (60′ for
M4) even if r_t is larger. When
the stars are split by mass (§14.4), each group has its own c(R | magnitude). Only
HST covers the centre.

**Step 4: fitting.** The model shape (W₀, anisotropy, …) fixes the tables. For each shape, the
scales and nuisances (r₀, v₀, d, the error scales, the LOS zero point) are optimised by
L-BFGS-B; the membership fractions or counts are maximised exactly inside every evaluation
(Newton's method on a concave function), so the profile likelihood is smooth. The distance has
the catalogue prior (σ at least 2%). Mock tests: catalogues drawn from a known model, with the
real stars' positions and errors (`mock_like`, `mock_positions`).

**Choices that the 2026-12-12 audit changed (code of 2026-12-13):**
* *Table size.* 120 radii × 50 velocity cells. With 36 × 34, lnL moved by up to 20 between King
  shapes when the table was refined, and lnL(r₀) had kinks wherever stars crossed a table radius.
* *Stars in both Gaia and HST.* Their Gaia entry is kept and the HST one dropped. Dropping the
  Gaia entry left a hole in the counts that c(R) does not contain (M4: 23% of the stars at
  2–2.5′ missing; NGC 288: 75% at 1–1.5′), which (T.37) read as a real dip in the density.
* *LOS cells.* The LOS cluster fraction η is fitted in six radial cells, the last holding the
  outer 1% of the stars. With one cell, a single star at 57.8′ acted as a hard lower limit on
  r_t (a step of ~10 in lnL).
* *Optimiser.* Three starting points, because the M4 fits have two families of optima
  (s_HST ≈ 0.4 and ≈ 2), analytic gradients (below), and
  bounds stop runaway scales. The lnL difference between the two best runs is saved as
  `start_spread`.

These change lnL, so fits made before 2026-12-13 (the M4 King grid, NGC 288) are provisional and
cannot be compared with new ones.

**Speed (`gcdf/fastlike.py`, 2026-12-13).** One evaluation used to take 6.7 s for M4 (46,000 stars ×
2 table radii × 2,500 cells), and a gradient by finite differences about 15 of them. Now the value
and the full gradient together take 0.02–0.08 s, with the same result (lnL equal to 10⁻⁹):
* *Local sums.* The Gaussian is written as N(δ_R; a) N(δ_T | δ_R), and only the cells within 10σ of the
  star are summed. Most field stars are far from the cluster's motion and need no sum at all.
* *Recurrence.* Along a table row the cells are equally spaced, so each exponential follows from the
  last by two multiplications.
* *Analytic gradient.* With w = M N(δ; S) the weight of a cell at μ = v/k, every derivative needs only
  Σw, Σwδ and Σwδδᵀ:

    ∂p/∂ln k = −Σ w μᵀS⁻¹δ − (Δ²/12k²) Σ w (|S⁻¹δ|² − tr S⁻¹),
    ∂p/∂ln s = Σ w (δᵀS⁻¹ s²C S⁻¹δ − tr S⁻¹s²C),                                           (T.44)

  with ∂/∂ln d = −∂/∂ln v₀ = ∂/∂ln k for proper motions, and ∂/∂ln r₀ from the interpolation in
  ln R. The membership fractions and counts are at their maximum, so they add nothing (envelope
  theorem).
* *Table symmetry.* Without rotation the velocity distribution is even in each component, so one
  octant is computed and mirrored (42 s → 5 s per table).
* *Tried and rejected:* describing each table by a few zero-centred Gaussians. It changed the lnL
  difference between two King shapes by 23–630 (3 to 34 Gaussians, weights of either sign),
  because a lowered distribution is flatter than a Gaussian and ends sharply at the escape speed.

The slow NumPy version is kept as the reference (`BACKEND = "numpy"`); `tests/validate_fastlike.py`
compares the two.

**Known limitations (to be lifted):**
* Spherical, non-rotating models only. An inclined rotator's distribution depends on position
  angle as well as R; tables over (R, PA) are the planned extension.
* One tracer mass per dataset in single-mass models. The multi-mass version (§14.4) uses each
  star's own mass from its magnitude.
* Stars beyond the model's tidal radius can only be field stars. Real escapers (THEORY §16,
  docs/GAIA_QUALITATIVE.md) will therefore pull r_t outwards until an escaper term is added;
  for now fits use R < 0.5 r_t (catalogue).
* LOS and PM measurements of the same star are treated as independent (product of the 1D and
  2D marginals rather than the 3D joint distribution).

---

## 13. Why combine Gaia, HST and MUSE

| | Gaia DR4 | HST | MUSE |
|---|---|---|---|
| Measures | absolute PMs (+ RVs for bright stars) | relative PMs | LOS velocities |
| Where | whole cluster, out to tidal radius; poor in crowded core | core (inner ~1–3′) | core / inner region |
| Strength | coverage, field-star rejection, absolute frame | precision over long baselines, crowded fields | thousands of RVs → LOSVD |

Together they give 3D kinematics from the centre to the tidal radius. That is needed to
separate β(r) from M(r), dark matter and an IMBH.

---

## 14. Multi-mass models: mass segregation and partial energy equipartition

**Why (survey, 2026-12-04).** In every cluster with HST data, faint (lower-mass) stars are
3–10% hotter than bright ones. In M15 the LOS dispersion (giants) is 5–15% below the PM
dispersion. In 47 Tuc, single-mass fits pull the kinematic distance to 4.07 kpc, against
4.52 ± 0.09. All three are signs that different tracers have different kinematics because
they have different masses. The anisotropy enters through the ratio of PM to LOS
dispersions, and so does the distance, so a single-mass model confuses mass segregation
with anisotropy. This has to be modelled before any anisotropy claim.

### 14.1 Model (`gcdf/multimass.py`), LIMEPY conventions (Gieles & Zocchi 2015)

Components j with stellar mass m_j and total mass M_j share one potential. Each has the same
form of DF in a scaled energy:

  f_j(E, L) = c_j f₁(E/s_j²) h_j(E, L),   s_j² = μ_j^{−2δ},   μ_j = m_j/m̄,   m̄ = ΣM_j/ΣN_j.   (T.30)

δ = ½ by default: heavier stars are colder, and the shared potential makes them more
concentrated. Their effective central depth is W₀/s_j² = W₀ μ_j. Michie anisotropy radii scale
as r_a,j = r_a μ_j^η (GZ15 eq. 25), with the factor exp(−L²/(2r_a,j² s_j²)). Any of our
anisotropy factors can be given per component.

The density is linear in f, so the model is the ordinary Mode II integration with the
composite DF f = Σ f_j. The amplitudes c_j fix the central density fractions α_j (Σα_j = 1,
total ρ(0) = 9/(4π), so r₀ = 1 for the mean-mass scale s = 1). The α_j are iterated as in
LIMEPY:

  α_j ← α_j (M_j,target / M_j,model)^{1/2},  renormalised,                                (T.31)

until the mean-square mass-fraction error is < 10⁻¹⁰. The first iterations use a coarse
integration step, and the last few use full resolution. Strongly segregated models, with
heavy remnants at W₀μ_j ≳ 20, are very sensitive to the fractions, hence the tight tolerance.

Each observed tracer uses the component (interpolated in ln m between the two nearest bins)
at its own mean stellar mass, moving in the *total* potential.

### 14.2 Mass function and tracer masses (`gcdf/massfunction.py`)

* Present-day MF: main sequence dN/dm ∝ m^{−a_low} (0.1–0.5) and m^{−a_high} (0.5–m_TO), in bins
  with edges 0.1, 0.3, 0.5, 0.65, 0.75, m_TO = 0.85, so that each tracer has its own bin.
  Remnants come from a Kroupa IMF (slope 2.3), matched to the MS at m_TO. White dwarfs use
  m_WD = 0.109 m_i + 0.394 (Kalirai et al. 2008). Neutron stars are 1.4 M☉ with retention
  f_NS (default 0.05); black holes have retention f_BH (default 0). The slopes and retention
  fractions are fit parameters, since the present-day MF of an evolved cluster is flattened
  by escapers. With the defaults, white dwarfs carry ≈ 36% of the mass. The lowest WD bin now
  starts at 0.45 M☉: it started at 0.5, which lost the WDs of 0.45–0.5 M☉ (3–4% of the mass).
* Tracer masses: the sample mean of m(M) = m_TO − 0.085(M − 4.0) below the turn-off, and m_TO
  above it. M is the absolute magnitude (F606W for HST, G for Gaia and LOS stars); extinction
  is neglected. For 47 Tuc: LOS giants 0.85, HST bright 0.78, Gaia 0.70, HST faint 0.63 M☉.
  This is a placeholder for isochrone-based masses.

### 14.3 Validation (`tests/validate_multimass.py`)

Against LIMEPY:
* one component reproduces the single-mass King model;
* two components agree to ≤ 5×10⁻⁴ in r_t, α_j, component densities and ⟨v²⟩_j;
* a strongly segregated five-component model agrees to ≤ 1% in density shapes, 0.2% in
  ⟨v²⟩_j and 0.2% in r_t;
* the Michie-anisotropic multi-mass model matches β_j(r).

Also checked: heavier components are colder and more concentrated.

### 14.4 Per-star multi-mass likelihood (implemented 2026-12-12; no fit run yet)

Before this, §14 was used only for moments (the 47 Tuc check). In the per-star likelihood (§12.2):
* **Mass per star.** Each star gets a mass from its apparent magnitude, corrected for distance
  and extinction (M4: A_V ≈ 1.2–1.3, A_G ≈ 1.1), using m = m_TO above the turn-off and the
  §14.2 linear relation below it. Gaia/HST tracers in M4 then span ≈ 0.6–0.85 M☉. This is a
  placeholder for isochrone masses with a binary prior (as in the NGC 3201 study below).
* **Mass groups.** The stars of each dataset are split by assigned mass into the tracer
  components (MS bins 0.5–0.65, 0.65–0.75, 0.75–m_TO). Each group is scored against the VDF
  table of its own component (`vdf_table(model.component(j))`), in the total potential.
  The Gaia star-count term (T.37) uses that component's Σ_j(R), its own count integrals and
  its own completeness, so the term conditions on magnitude: P(R | m) ∝ Σ_m(R) c(R | m).
  The completeness must depend on m: in M4 at 2–3′, 51% of the faintest group pass the quality
  cuts but 68% of the brightest. With one c(R) for all, that loss of faint stars in the core
  would look like mass segregation.
* **Comparing with single-mass models.** The single-mass fits must be split into the same
  groups (`--split-mass`), so that both have the same number of free counts and fractions.
* **Shape parameters.** W0, g, δ, and the MF slopes (a_low, a_high) and remnant retention.
  Anisotropy goes in per component through `h_for`, with a CL or Michie radius scaled as
  r_a,j = r_a μ_j^η.
* **Why before CL on real data.** A single-mass CL model has to explain hotter faint stars and
  a hot core through anisotropy alone. Segregation gives a physical cause for both. In the
  NGC 3201 study, single-mass CL results looked unphysical, which is Binney's reason for
  asking for this step.

Comparison: a colleague's NGC 3201 analysis (github.com/Birdy-74/ngc3201-dynamics, branch
multimass-selection) used four LIMEPY components (0.35, 0.65, 0.80, 0.95 M☉ remnants) and found
δ ≈ 0.4–0.65 preferred over δ = 0 by ~16–24 in lnL, consistent with Dickson et al. (δ ≈ 0.46).

---

## 15. Skewed rotation: which rotating DFs make the proper-motion distribution lopsided?

Code: `gcdf/rotframe.py` (new; the rotating-frame family and an exact sampler for any
f(E, L, L_z)), `scripts/rotation_skew_check.py` (`validate`, `run`, `figs`). Outputs are in
`figures/rotation_skew/`: `model_curves.csv` (all model curves), `summary.csv` (averages
over 1.5–8 R_h), `families_i35.png`, `families_i0.png`, `h3_kappa_plane.png`,
`data_rotators.png` and `validation.txt`.

### 15.1 What h₃ measures, and what the data say

In each ring the tangential proper motions v_T form a one-dimensional velocity distribution.
Its mean is the rotation and its width is σ_T. **h₃** is the coefficient of the third Hermite
term in a Gram–Charlier fit (docs/GAIA_QUALITATIVE.md §2). It measures *lopsidedness*: the
skewness is ≈ √6 h₃, so h₃ = −0.2 means a skewness of about −0.5. We always quote
h₃ · sign⟨v_T⟩. Negative values mean the distribution has a steep edge on the side of the
rotation and a long tail towards slow and counter-rotating stars.

In 47 Tuc, between 1.8 and 8 r_h, the Gaia DR4 rings give:
* h₃ · sign⟨v_T⟩ = −0.23 (rings range from −0.17 to −0.33, each ±0.015);
* ⟨v_T⟩/σ_R = 0.64, nearly flat (0.73 → 0.60 between 1.8 and 5.5 r_h);
* σ_T/σ_R = 0.92 about the mean, and √(σ_T² + ⟨v_T⟩²)/σ_R = 1.12;
* κ_T = +0.13, κ_R = −0.35, so κ_T − κ_R = +0.47 (κ is the generalized-Gaussian excess
  kurtosis).

ω Cen, M5 and M22 have h₃ ≈ −0.10 to −0.15 with κ_T − κ_R ≈ +0.3 to +0.45. The null test,
h₃(v_R), is ≈ 0 in both the data and every model.

### 15.2 Method (a capability check, not a fit)

* Every family is built at W₀ = 8.5 (King r_t/R_h ≈ 12.6). The rotation axis is inclined at
  i = 35° to the line of sight (47 Tuc's value from comparing LOS and PM rotation). Results are
  also given at 0° (face-on) and 90°.
* Each model has **one** amplitude parameter (κ, ω, u_max, Ω₀ or the cold component's κ). It
  is set by least squares so that ⟨v_T⟩/σ_R at 35° matches 47 Tuc's six rings between 1.8 and
  5.5 r_h. Everything else is a prediction. Radii are in units of the model's projected
  half-mass radius R_h.
* **Sampling** (`sample_full`). Draw (x, v) from the spherical orientation average f_even.
  Keep each star with probability ∝ f_sym/f_even, where f_sym is the part of f that is even in
  L_z. Then choose the sign of L_z with P(+) = f(+|L_z|)/[f(+|L_z|) + f(−|L_z|)], by reversing
  v_φ. This is exact for any f(E, L, L_z) in the monopole approximation.
  * The rejection step is needed for the rigid, differential and rotating-frame families. Their
    even part depends on L_z², so they are flattened, and assigning the sign alone would
    sample a different, rounder DF.
  * For κ-tanh the weight is identically 1.
* **Validation** (`validation.txt`):
  * ⟨v_φ⟩(r, θ) from the samples agrees with the exact axisymmetric moments (`gcdf.axisym`)
    within 2.2σ in narrow (r, θ) cells, for rigid, differential, sharp-tanh and Ω(ε) models.
  * The ratio of stars in equatorial and polar bands matches to ≈ 1%.
  * Projected ⟨v_T⟩/σ_R and σ_T/σ_R agree with ShapeCurves to ≤ 0.03.
  * The new orientation-average tabulator reproduces T.26 (median 5×10⁻⁶, max 4×10⁻³).
* **Measurement.** 10⁶ stars per model (2×10⁶ for rigid and the King + tanh models at
  L0 ≤ 1 R_h), in rings of width 1.31 in R. Within each ring the PMs are rescaled to the ring's
  median radius exactly as the data were. Then, with the same estimators as for the data
  (no errors): Gram–Charlier ML for h₃ (4×10⁴ stars per ring, statistical error ≈ 0.012) and
  generalized-Gaussian ML for κ. LOS amplitude A/s_rot, ellipticity and the total ratio come
  from the exact projected moments (ShapeCurves, axisym).

### 15.3 Results (i = 35°, averages over 1.5–8 R_h; `summary.csv`)

| family | ⟨v_T⟩/σ_R (shape) | σ_T/σ_R | total | h₃ | κ_T | κ_T−κ_R |
|---|---|---|---|---|---|---|
| **47 Tuc** | 0.64 (flat, slope −0.13) | 0.92 | 1.12 | **−0.23** | +0.13 | +0.47 |
| 1. King + κ tanh(L_z/L₀), L₀ = 0.01–0.3 R_hσ (κ ≈ 0.95) | 0.66 (flat) | 0.75 | 1.00 | −0.05 | −0.05…+0.06 | +0.43…+0.54 |
| 1. same, L₀ = 1 / 3 R_hσ (κ = 1, under-rotates) | 0.59 / 0.36 | 0.80 / 0.93 | 1.00 | −0.08 / −0.12 | −0.24 / −0.37 | +0.24 / +0.12 |
| 0. GAIA_QUALITATIVE reference (W₀=7, κ=0.9, L₀=0.5 r_half) | 0.59 | 0.80 | 1.00 | −0.11 | +0.02 | +0.50 |
| 2. rigid rotator f_K(ε+ωL_z) | 0.76 (rises 0.36 → 0.97) | 0.86 | 1.18 | −0.16 (to −0.30 at 6 R_h) | −0.52 | −0.01 |
| 3. differential, L₁ = 0.3 / 1 R_hσ | 0.67 / 0.70 (flat) | 0.64 / 0.70 | 0.93 / 0.99 | −0.02 / −0.06 | −0.04 / −0.24 | +0.54 / +0.35 |
| 4. rotating frame, Michie f(E_J, L), rigid Ω | 0.74 (rising) | 0.71 | 1.03 | −0.04 | −0.36 | +0.20 |
| 4. rotating frame, tangential CL(E_J), rigid Ω | 0.47 (rising; r_t/R_h = 5) | 1.03 | 1.15 | −0.20 | −0.84 | −0.21 |
| 4. rotating frame, Ω(L_z) differential × Michie | 0.66 (flat) | 0.63 | 0.92 | −0.01 | +0.01 | +0.59 |
| **4. rotating frame, Ω(ε) = Ω₀(ε/W₀)^p, King, p = 1** | 0.68 (flat) | 0.86 | 1.09 | −0.16 | −0.33 | +0.11 |
| **  p = 1.5** | 0.67 (flat) | 0.84 | 1.07 | −0.17 | −0.17 | +0.27 |
| **  p = 1.75** | 0.69 (falls 0.86 → 0.35) | 0.84 | 1.10 | −0.18 | −0.06 | +0.38 |
| **  p = 2** | 0.58 (falls 0.91 → 0.46) | 0.89 | 1.08 | −0.20 | −0.01 (+0.15…+0.37 inside 3 R_h) | +0.40 |
| 4. Ω(ε), p = 2, × Michie r_a = 20 | 0.62 (falls) | 0.72 | 0.96 | −0.09 | +0.12 | +0.41 |
| 5. hot King + cold all-prograde component, f = 0.2–0.4 | 0.05–0.21 (cannot reach 0.64) | 0.98 | 1.00 | −0.03…−0.13 | −0.4…−0.5 | 0.0…+0.13 |
| 5. hot King + cold rigid rotator, f = 0.2–0.4 | 0.57–0.66 (rising) | 1.05–1.19 | 1.25–1.33 | −0.34…−0.38 | −0.37…−0.79 | −0.3…+0.15 |

Face-on (i = 0°):
* κ-tanh with a sharp odd part has h₃ = **+0.17** (the opposite sign).
* The GAIA_QUALITATIVE reference has h₃ = −0.02 and κ_T = +0.45.
* The rigid and Ω(ε) models stay negative (−0.12 and −0.02 to −0.17).

Every model has h₃(v_R) within ±0.01 of zero.

Notes on the two-component rows:
* In the toys with a cold rigid component, the Gram–Charlier fit hits its |h₃| ≤ 0.6 bound in
  some rings.
* The cold component follows the multi-mass s_j² = T_c/T_h scaling, so it is more centrally
  concentrated. For the all-prograde version this leaves too few cold stars beyond 1.5 R_h to
  carry the observed rotation, even at κ = 1.

### 15.4 Why: where the skew comes from

Three separate mechanisms produce h₃ ≠ 0:

1. **Mixing along the line of sight and around the ring.** Stars at different depths, and at
   different position angles in the ring, have different mean v_T.
   * Face-on, a ring whose depth-mixed mean rotation is slower than at the midplane gives a
     mild tail towards slow motion (the GAIA_QUALITATIVE reference: −0.02 to −0.05).
   * At i = 35° the PM rotation also varies with position angle between ≈ V cos i and V. The
     ring then mixes a range of means, which gives h₃ ≈ −0.05 to −0.11 for the κ-tanh family
     (about −0.1 for the gentle tanh). This part is purely geometric, and it is about half of
     the observed value at most.
2. **The shape of the odd part, i.e. which stars rotate.** At a fixed point:
   * A gentle bias f_even[1 + κ x] only shifts a symmetric distribution: h₃ ≈ 0.
   * A step-like odd part (sign(L_z), small L₀) makes nearly *all* stars prograde. That is a
     half-distribution with a steep retrograde edge, and its skew is **positive**. This is why
     the sharp tanh is +0.17 face-on and only −0.06 at 35°.
   * So "steepening the odd function", suggested in GAIA_QUALITATIVE, goes the wrong way.
   * Negative skew needs the opposite: the **slow, bound core** of the velocity distribution
     carries the rotation, while the **fast wings do not rotate**. The wings then form a nearly
     symmetric pedestal centred on zero, which shows up as a tail towards slow and retrograde
     motion. The same structure peaks the distribution (κ_T ↑).
   * The Ω(ε) rotating-frame family does exactly this: bound stars (large ε) spin at Ω₀ and
     loosely bound ones at ≈ 0. A larger p means a sharper contrast, so h₃ becomes more
     negative and κ_T higher.
3. **The truncation of a rotating-frame DF.** For f(E_J) with E_J = E − ΩL_z, the
   rotating-frame energy cut is a sphere in velocity centred on the mean rotation, which on
   its own is symmetric. However, the model also requires E < E_max (bound in the inertial
   frame), and that sphere is centred on v = 0. Where the rotation speed is a sizeable fraction
   of the escape speed, this second cut trims the fast prograde side. The result is a steep
   prograde edge and a retrograde tail.
   * This gives the rigid rotator h₃ ≈ −0.15 to −0.30 beyond 3 R_h, even face-on. It grows
     with v/σ, so it rises outwards with the rigid rotation curve.
   * Because both sides are truncated, the distribution is flat-topped (κ_T ≈ −0.5).
   * The tangential CL(E_J) and the cold-rigid two-component toys are extreme versions:
     skewed, but very flat-topped or bimodal (κ_T −0.4 to −0.8).

A two-population mixture is not automatically peaked. If the rotating component is cold and
its mean is offset by more than its own dispersion, v_T becomes **bimodal** (κ < 0). This is
what the two-component toys with a cold rigid component show: h₃ is too strongly negative,
κ_T is too low, σ_T/σ_R > 1 and the rotation curve rises. Positive κ_T together with negative
h₃ needs a *continuous* gradient of rotation with binding energy, not two separate groups.

### 15.5 The rotating-frame family f(E_J, L) and its relation to f(E, L, L_z)

  f(E, L, L_z) = f₁(E_J) h₀(E_J, L) · Θ(E_max − E) Θ(E_max − E_J),   E_J = E − u(E, L, L_z),     (T.33)

with u = ΩL_z (rigid; for h₀ = 1 this is §10.3, T.25), u = ΩL_z/(1+(L_z/L₁)²) (T.28) or
u = Ω(ε) L_z (energy-dependent spin, Ω(ε) = Ω₀(ε/W₀)^p).

The idea: take a non-rotating anisotropic DF and view it from a frame rotating at Ω. Every
choice of u is a function of the integrals of the spherical potential, so (T.33) is simply a
physically motivated sub-family of f(E, L, L_z). It is not a new class of model. Its even part
is not spherical (it is flattened at O(u²)), so:
* the potential is solved from its orientation average (`orientation_average_h`, then
  `solve_rotframe`);
* the kinematics are computed from the full f (axisym, T.29).

What the frame adds physically:
1. Rotation comes with extra tangential *total* energy. The total ratio is 1.07–1.10, against
   1.00 for κ-tanh and 1.12 in the data. This is the §10.3 point.
2. The inertial cut produces a built-in prograde edge (mechanism 3).

Ω(ε) lets the rotation be carried mainly by the bound stars, which is mechanism 2.

The anisotropic versions do not help:
* Michie × rotating frame lowers σ_T/σ_R about the mean (0.71) below 47 Tuc's 0.92, and
  kills h₃.
* Tangential CL(E_J) truncates at r_t ≈ 5 R_h, too small, and is far too flat-topped.

### 15.6 Answer and recommendation

* **No family reproduces all of 47 Tuc at once.** The closest is the **rotating-frame DF with
  an energy-dependent spin, Ω(ε) = Ω₀(ε/W₀)^p with p ≈ 1.5–2**. It gets at the same time:
  * h₃ = −0.17 to −0.20 (observed −0.23; individual rings reach −0.23);
  * the flat rotation curve at p = 1.5;
  * σ_T/σ_R about the mean = 0.84–0.89 (0.92 observed);
  * total ratio 1.07–1.10 (1.12 observed);
  * κ_T − κ_R = +0.27 to +0.40 (+0.47 observed);
  * LOS A/s_rot ≈ 0.4–0.5 (47 Tuc 0.4–0.6).
* What is still missing:
  * κ_T itself is −0.17 to −0.01, against +0.13 observed. Part of this is a ≈ 0.1 baseline
    offset that also appears in κ_R (−0.43 in the model, −0.35 in the data).
  * Larger p, which gives higher κ_T and more negative h₃, makes the rotation curve fall too
    steeply.
  * Ellipticity is ≈ 0.025, too round compared with the observed ≈ 0.1.
* **The κ-tanh baseline (family 1) is ruled out as the explanation of the skew.**
  * At 35° it gives h₃ ≈ −0.05 whatever L₀ is, including the step limit (family 6).
  * σ_T/σ_R is too low (0.75) and the total ratio is fixed at 1.
* **Rigid rotator:** right sign and size of h₃, but the wrong rotation-curve shape and
  κ_T ≈ −0.5.
* **Differential rotator:** right rotation curve, but h₃ ≈ 0.
* **Two-component toys:** either they cannot carry the rotation (all-prograde cold component,
  because of mass segregation), or they become bimodal (cold rigid component).
* **Fairness of the GAIA_QUALITATIVE reference.**
  * Its face-on view is not the most favourable case. The same tanh model at 35° gives
    h₃ = −0.11, twice its face-on −0.02 to −0.05. For a sharp odd part face-on the sign even
    flips.
  * Its κ_T of +0.24 to +0.5 is a face-on value. Ring mixing contributed as well, since no
    within-ring rescaling was applied there. At 35° with rescaling the same model has
    κ_T ≈ 0.
  * The conclusion "κ-tanh underpredicts h₃" stands, but by a factor of ≈ 2 at the right
    inclination, not 3–10.
  * The interpretation "a fast-rotating subpopulation on a hot majority" should be replaced by
    **"rotation carried by the bound, slow-moving stars, with non-rotating fast wings"**.
* **Next steps.**
  * Adopt (T.33) with Ω(ε) as the rotating family for the per-star likelihood. Make Ω(ε)
    flexible (e.g. Ω₀ x^p/(1 + (x/x_s)^q), x = ε/W₀) so the falling-curve versus κ_T
    trade-off can be explored, and include h₃ and κ per ring as data.
  * Add a flattened even component for the ellipticity (SURVEY).
  * Check i as a free parameter. The size of h₃ depends on i through mechanism 1.

---

## 16. Design note (future): the frame co-rotating with the Galactic orbit (Hill approximation)

A second, different "rotating frame" is physically special. For a cluster on a circular orbit
of angular speed Ω_G, the frame that rotates with the orbit, centred on the cluster, makes
the tidal field **static**. In Hill's approximation (tidal tensor expanded to first order)
the Jacobi energy

  E_J = ½v² + Φ_cl(r) − ½ T_xx x² + ½ ν² z²   (point-mass galaxy: T_xx = 3Ω_G², ν² = Ω_G²),   (T.34)

is an exact integral of motion, with velocities v measured in the rotating frame, x towards
the Galactic centre and z normal to the orbit. (For a general galaxy, T_xx = 4Ω_G² − κ_G²,
with κ_G the epicyclic frequency.) Compared with §15:
* Ω is fixed by the orbit, Ω_G, not fitted.
* The axis is the normal to the orbit, not the cluster's internal rotation axis.
* Only E_J is conserved. L and L_z are not, and the potential is triaxial.

Consequences, as a model for the outskirts:
1. **Escape criterion.** The effective potential has saddle points at the Lagrange points L1
   and L2, at the Jacobi radius r_J = (GM/T_xx)^{1/3}. Stars with E_J < E_crit = Φ_eff(L1)
   are bound for ever. Stars with E_J > E_crit *can* escape, but only through the small necks
   at L1/L2. Many stay inside r_J for many orbits: these are the **potential escapers**
   (GAIA_QUALITATIVE §3, F1/F4/F9). A DF of the form f(E_J) with a soft cut-off above E_crit is
   the natural description.
2. **Coriolis asymmetry.** In the rotating frame, the Coriolis force −2Ω_G × v pushes
   prograde orbits (rotating with the Galactic orbit) outwards and retrograde ones inwards.
   * In Hill's problem, retrograde orbits stay stable to much larger distances than prograde
     ones: prograde only to ≈ 0.4 r_J, retrograde to much larger distances, even beyond r_J
     (Hénon 1970, A&A 9, 24).
   * Numerical (restricted three-body) orbit integrations of clusters in a tidal field
     likewise find retrograde-rotating clusters more stable than direct or non-rotating ones
     (Keenan & Innanen 1975, AJ 80, 290).
   * A tidally limited cluster therefore preferentially loses prograde stars. It develops a
     net retrograde rotation of its outer parts (with respect to the Galactic orbit), and
     tends towards a solid-body rotation of about half the orbital angular velocity
     (Tiongco, Vesperini & Varri 2016, MNRAS 461, 402).
   * The removal of radial orbits by the tide also changes the outer anisotropy. N-body
     surveys of tidally limited clusters (Tiongco, Vesperini & Varri 2016, MNRAS 455, 3693)
     find radial anisotropy in compact, underfilling clusters that later decays towards
     isotropy, and the outermost regions of tide-filling clusters can become tangentially
     biased.
   * This is a *physical* origin for an odd-in-L_z part and for anisotropy in the outskirts,
     with no free parameter beyond the orbit.
3. **Triaxial equilibria.** Self-consistent tidal King models in this frame are
   * Heggie & Ramamani (1995, MNRAS 272, 317): King's DF f(E_J), with the tidal potential
     included by a low-order spherical-harmonic expansion;
   * Bertin & Varri (2008, ApJ 689, 1005): triaxial, quasi-relaxed models, f_K(E_J), built as
     an asymptotic expansion in the tidal strength.
   Both are elongated towards the Galactic centre and compressed along z, with the edge at the
   critical Jacobi surface.

Implementation sketch (not built):
* f = f_K(E_J) [1 + escaper tail for E_J > E_crit], with the potential Φ_cl + Φ_tidal. Use a
  multipole Poisson solver (l ≤ 2), as in Heggie & Ramamani (1995).
* Sample orbits in the rotating frame and project with the cluster's known orbit and viewing
  direction. The PA of the tidal elongation and the sense of outer rotation are then
  *predictions* tied to the orbit (GAIA_QUALITATIVE §5 tests the PA alignment).
* Inside ≈ 0.3 r_J the tidal terms are ≲ 10% and the spherical families above are adequate.
  The Hill-frame model matters for the potential-escaper envelope and for κ_R near 0.3 r_t.
* It is distinct from (and complementary to) the internal rotating-frame f(E_J, L) of §15.

---

## 17. Fixed-density models: the brief's scheme for BH and DM limits (`gcdf/mode1.py`)

**The idea.** The star counts measure the stellar density ρ_*(r). The brief asks us to hold
ρ_* fixed and vary only the things the counts cannot see: the anisotropy, a central black
hole and a dark halo. For each choice we recover the distribution function by inversion, and
then ask whether the kinematics fit. Every model in a scan has the same ρ_* (outside the
black hole's sphere of influence), so any change in the likelihood comes from the velocities
alone. This differs from the self-consistent (Mode II) fits of §12.2, where changing the
anisotropy also changes the density.

**Potential and DF.**

  Φ = Φ[ρ_* + ρ_x + ρ_DM] − GM_•/r,    E_max = Φ(r_t),                                  (T.38)
  f(E, L) = g(E) [1 + k]^(−α),    k = L² / (2 r_a² (E_max − E))                           (T.39)

* (T.39) is the Cuddeford–Louis DF of Binney §3.2.5 (eq. 3.53–3.54), with |H| measured from
  the tidal energy. It is isotropic where k ≪ 1 (the centre) and tends to constant β = α where
  k ≫ 1. α > 0 is radial, α < 0 tangential.
* g(E) is found from ρ_* + ρ_x by solving the Volterra equation (Binney 3.61; our solver of
  §7.4). A model is physical only if g ≥ 0 everywhere. Positivity alone already excludes some
  (r_a, α, M_•, halo) combinations.
* The reference DF for the solver is an isotropic Eddington inversion done in ψ = E_max − Φ.
  Near r_t a King-type density behaves as ρ ∝ ψ^(5/2), which is smooth in ln ψ but not in ln r,
  so this matters. Done in ln r, the outer density came back wrong by factors of several.
* Validation (`tests/validate_mode1.py`, 46/46):
  - feeding in the density of a Mode II King or Cuddeford–Louis model (radial and
    tangential) returns its ρ, σ_r² and β to ≤ 0.3%, ≤ 0.1% and ≤ 4×10⁻⁴, out to 0.95 r_t;
  - VDF tables (§12.2) built from these models match their projected moments to 4×10⁻⁵.

**The black hole (Binney §8.2 and §3.1.7).** A star cluster around a black hole relaxes to the
Bahcall–Wolf cusp f ∝ |E|^(1/4), ρ ∝ r^(−7/4), with ⟨v²⟩ = 1.09 GM_•/r (Binney 8.38).

* *Book recipe ("nesting", §3.1.7).* Evaluate the cluster DF at E₂ instead of E. E₂ is the
  energy of the circular orbit in the cluster-only potential that has the same angular
  momentum as the circular orbit of energy E in the full potential. Add f_BW evaluated
  likewise at E₁ in the Kepler potential, tapered by exp(−L_c²/(GM_• r_cut)) (Binney 3.31).
  - Implemented as `bh_mode="nested"`.
  - It gives the right cusp (slope 1.749, ⟨v²⟩r/GM_• = 1.091).
  - But, as the book warns, it pulls the outer cluster inwards: for M_• = 1% (3%) of M_*,
    ρ at 0.9 r_t falls by 20% (52%). In a fit, this would mix the black hole up with the
    tidal edge.
* *Why some cusp is compulsory.* For an isotropic f ≥ 0 around a point mass, ρ must rise
  inwards at least as r^(−1/2) (Tremaine et al. 1994). A black hole in a flat core with ρ held
  fixed is therefore not an equilibrium, which is why our first "flat core + BH" models had
  f < 0. In a relaxed cluster the cusp is Bahcall–Wolf. M4's central relaxation time
  (~10⁸ yr) is far below its age, so a cusp should have formed.
* *Superseded (`bh_mode="fixed_rho"`).* ρ_* plus the nested model's excess, tapered by
  exp[−(r/5r_infl)²]. **This double-counts stars.** The nested model's inner excess consists
  of stars moved inwards: its outer density drops by the same mass. Keeping the outer ρ_*
  as well adds stellar mass of 14 M_• (μ = 0.2%) to 30 M_• (μ = 5%). In the first M4 mock
  study this made the "BH" models 3–155% heavier than the truth, so their Δ ln L measured the
  extra mass, not the black hole. Kept only for comparison.
* *Adopted 2026-12-14 (`bh_mode="bw"`, default).* As (T.40) below, but joining at r_join = k GM_•/σ₀² instead of r_infl, with exponent 2
  instead of 4: ρ = ρ_* [1 + (c (r/r_join)^(−7/4))²]^(1/2). k ≥ 1 is the smallest value (steps of 2^¼) for which the isotropic f ≥ 0.
  In a cored cluster M_*(<r) = 2M_• holds far outside GM_•/σ₀² (M4, 0.2–0.5%: 6–11 times), so the version below gave a cusp of ~3.4 M_• that
  LOWERED the central dispersion. The cusp now holds 0.03–1 M_•. Numbers in the bullets below refer to the old version.
* *Superseded (`bh_mode="bw_2m"`).* The fixed density with a Bahcall–Wolf cusp, applied as
  a factor on ρ_*:

  ρ(r) = ρ_*(r) [1 + (c (r/r_infl)^(−7/4))⁴]^(1/4),   M_*(<r_infl) = 2M_•.          (T.40)

  - Inside r_infl, where ρ_* ≈ ρ_c, this is c ρ_c (r/r_infl)^(−7/4): Binney 8.38b with the
    8.40 normalisation ρ₀ = ρ_c at r₀ = r_infl when c = 1.
  - Outside, the excess falls as ρ_* (r/r_infl)^(−7): ρ = ρ_* to 0.2% at 2 r_infl and exactly
    at 5 r_infl. The star counts, which reach in only to ≳ 50″ in M4 (r_infl ≈ 1–10″), see ρ_*.
  - The added stellar mass is a few M_•: 3.4–4.8 M_• for c = 1, 1–12 M_• for c = 0.5–2.
    Stars are not conserved exactly, but the excess is set by theory, not fitted.
  - Inverting in the full potential (T.38) gives f ≥ 0, slope 7/4, ⟨v²⟩r/GM_• = 1.091 and
    β → 0 inside r_infl, also with Cuddeford–Louis anisotropy (r_a = 3r_h, α = ±0.5)
    outside (tests/validate_mode1.py, 47/47).
  - c is not fitted. The BH limits are repeated with c = 0.5 and 2: if they hardly move, the
    cusp details do not matter; if they do, the limit depends on cusp physics the data
    cannot see, and must be quoted that way.

**Dark matter.** ρ_DM enters only Φ (T.38).
* A cored (Plummer) halo with M_DM(<r_t) = 0.2–0.35 M_* leaves ρ_* unchanged by construction,
  keeps g ≥ 0, and raises σ_r at 0.9 r_t by 10–20%.
* What competes with the halo in the outskirts:
  - potential escapers, which also keep σ flat there (NGC 288, §12.2);
  - radial anisotropy, which lowers σ_los but changes σ_T/σ_R.
* So DM limits are quoted after escapers are modelled, with the anisotropy marginalised.

**Caveat: the fixed density must be the mass density, not the star counts.** Equation (T.38) takes
ρ_* as both the tracer and the mass. In a segregated cluster they differ: white dwarfs and
neutron stars sink, low-mass stars move out. In our multi-mass models (W₀ = 4, g = 1.5) the
fraction of the mass inside 0.25 r_h differs from the fraction of the visible tracers inside it
by 0.3% (δ = 0.2) to 0.9% (δ = 0.5) of M_*, and by up to 5% inside r_h. Mass errors of that size
are as large as the BH masses we want to exclude (0.2–1%). Binney makes the same warning for real
clusters (Ch. 9, pp. 395–396: missing faint core stars, dark remnants). So BH and DM limits from a
single-mass ρ_* are only indicative; the quoted limits need ρ_* and Φ from a multi-mass base.

**Caveat on the first mock sensitivities.** They held the distance and all error scales at their
true values and used one noise realisation, so they are too optimistic.
`scripts/mock_wrong_f.py` now refits those nuisances by default.

**Still to do.**
* The cluster centre as free parameters (the brief's main worry for the black hole): in the
  likelihood (`--centre`), not yet used in a limit.
* Rerun the mocks at DR4 quality (a first study is done for M4) with free nuisances and several
  noise realisations, to map which signatures reveal a wrong (r_a, α, M_•, M_DM).
* Escapers in fixed-density form: an E > E_max tail like SPES.

---

## 18. Confidence intervals and classes of acceptable models (`gcdf/confidence.py`)

Binney's request: find the *classes* of models that are most likely, with confidence intervals
on their parameters, not just the single best fit. There are two kinds of parameter.

### 18.1 Continuous parameters: sandwich covariance

θ = (r0, v0, d, error scales, dv_los, centre dx, dy, …) at a fixed model shape. With per-star
log-likelihoods ℓ_i(θ) and total ℓ = Σ ℓ_i:

  H = −∂²ℓ/∂θ∂θᵀ,   J = Σ_i g_i g_iᵀ  with  g_i = ∂ℓ_i/∂θ,   Cov(θ̂) = H⁻¹ J H⁻¹.      (T.41)

* If the model were exactly true, H = J in expectation and (T.41) reduces to the Fisher
  ellipsoid H⁻¹. This is the colleague's "local ellipsoid" (built from J), with
  Δχ² = 15.51 for 95% in 8 dimensions.
* Our residuals (§12.2, PLAN 2026-12-10) show the model is not exactly true. Then J ≠ H, and only
  the sandwich form stays a valid large-N covariance (Huber 1967; White 1982).
* Per-star scores for the positional term: the global −N G − n H term (T.37) has no per-star
  split. It is shared equally among the stars of that set when forming g_i. It cancels from
  H, which is computed from the total.
* Steps: finite differences of the per-star ℓ_i at the optimum, using the `per_star` output of
  `loglike`; profile-likelihood checks along the principal axes to test whether the surface
  really is quadratic.
* **Priors.** A Gaussian prior is an outside measurement with its own scatter. It therefore adds
  1/sd² to J as well as to H (in the coordinate used). Leaving it out of J gave s_HST an
  error of 0.02–0.04 when the prior itself had sd 0.1 and the data alone allowed 0.2–0.5.
* **Quoted error.** In nine M4-like mocks (36–120 table radii) H⁻¹ was too small for r₀ by a
  factor 2–4, because lnL(r₀) is not exactly quadratic, while J⁻¹ came within a factor 2. Until
  mocks show that a smaller error is safe, the code quotes the largest of the three
  (`se` = max of H⁻¹, sandwich, J⁻¹). In 12 further mocks (`scripts/check_fit_errors.py`,
  2026-12-13) the pulls (fit − truth)/se had sd 1.0–1.25 for r₀, v₀, d, s_LOS and the LOS zero point, each
  known to ±21%: consistent with 1, perhaps up to 25% too small. H⁻¹ alone gave r₀ ± 0.17 against a
  scatter of 0.29.

### 18.2 Discrete model shapes: paired per-star comparison

Shapes (W0, g, δ, anisotropy, M_•, M_DM, …) are compared at their own best θ. For models A and B:

  d_i = ℓ_i(A) − ℓ_i(B),   ΔlnL = Σ d_i,   SE(ΔlnL) = √(N var(d_i))                       (T.42)

(the Vuong 1989 test for non-nested, possibly misspecified models).
* With N ~ 5×10⁴ stars, a naive Wilks cut (Δ2lnL < 3.84) rejects almost every alternative,
  including differences caused purely by model imperfections that would change sign in
  another sample. (T.42) measures how much ΔlnL would scatter between samples.
* **From SE to σ.** Let Δ be the offset of a shape parameter from its best value. Near the best,
  ΔlnL = ½HΔ² and SE = √J Δ, while the sandwich error of the parameter is √J/H. So the offset in
  units of its own error is

    n_σ = Δ H/√J = 2 ΔlnL / SE(ΔlnL).                                                        (T.43)

  A shape 2σ away has ΔlnL = 1 SE, not 2 SE. (If the model is exact, H = J and this is the usual
  ΔlnL = n_σ²/2.)
* **Class of most likely models:** every shape with 2ΔlnL/SE below the chosen level. For one
  shape parameter at 2σ this means ΔlnL < 1 SE. For a joint region in n_shape parameters the
  level is the square root of the χ² quantile (2.49, 2.83, 3.12 for 2, 3, 4 parameters at 95.45%).
  With several parameters (T.43) can only understate the distance (Cauchy–Schwarz), so the
  class errs on the large side. The rule first written here, ΔlnL < 2 SE, was a 4σ class. In a
  one-parameter test it covered the truth 100% of the time; ΔlnL < 1 SE covered it 95.4%.
* Report the parameter range spanned by the class, for example the range of W0, δ and r_a, and
  the largest M_• in the class as the BH upper limit. The grid must be finer than the class,
  because the deficit is measured from the best grid point.
* **Unrelated families** (for example SPES against multi-mass): (T.43) does not apply, because one
  shape is not a small step from the other. There ΔlnL/SE is Vuong's z, and z < 1.645 only says
  that the data do not prefer one significantly. No parameter range follows from it.
* **Limits at a boundary** (M_• ≥ 0). The one-sided 95% limit is 1.645σ, that is ΔlnL = 0.82 SE,
  which becomes the usual Δ2lnL = 2.71 when H = J. We report both and calibrate them on mocks.

### 18.3 Calibration

Coverage is checked on mock catalogues drawn from the best model with the real positions,
errors and selection (as in `scripts/mock_wrong_f.py`): for each mock, refit and see whether
the class contains the truth. The colleague did this for NGC 3201 (about 96.5% coverage of a
nominal 95% set over 7,200 tests). It is expensive, so it comes after the shape grids.

## 19. Free-form f(E, L) at fixed potential (`gcdf/freeform.py`)

  f(E, L) = f₀(E) Σ_jk w_jk B_j(ln r_c(E)) C_k(L/L_c(E)),   w_jk > 0.                 (T.44)

* f₀ is the isotropic DF of the reference density in the chosen potential; B, C are linear hats (12 × 5). Equal weights give f₀.
* Penalties: second differences of ln w along E, first differences along L/L_c (towards isotropy), strengths from 5-fold cross-validation.
  Star counts fix the surface density beyond ~2′; inside, a 5% prior ties it to the reference (HST positions are not used).
* Φ, r₀, v₀, d and the error scales are fixed in a fit and scanned outside. The density of f is NOT forced to generate Φ.
* What it can decide: whether ANY f(E, L) in the given potential fits. What it cannot: which potential is right, unless Φ is scanned.
* Stars beyond the escape speed of Φ cannot be members whatever the weights.

## 20. Smooth transition from bound to unbound stars (`gcdf/escapers.py`)

With ε = Φ(r_crit) − E (σ = 1), P(g, ε) the regularised incomplete gamma function:

  f(ε) = A { e^ε P(g, ε) θ(ε) + q t(ε) },  t = 1 + ε/η² (ε > 0),  t = e^{ε/η²} (−E_cut < ε < 0).     (T.45)

* f and df/dε are continuous at ε = 0 for g > 1. g = 2, q = 1 − B is SPES (Claydon+2019); q = 0 is the King family (g = 1 King, g = 2 Wilson).
* f depends on E only, so it is an equilibrium by Jeans' theorem; no H-theorem is needed. The approximation is steadiness: unbound stars leave, and
  (T.45) assumes they are replaced at the same rate. Acceptable just above ε = 0 (slow escape), poor for fast stars and for tidal tails.
* E_cut = Φ(3 r_crit) − Φ(r_crit) keeps the mass finite. ρ depends on ψ only, so Poisson is an ODE with a tabulated ρ(ψ).
* In the free-form model (T.44) q t(ε) is one extra, isotropic, unsmoothed component; the tiles describe the bound stars.
* Fitted without the tail, a cluster that has escapers returns a low W0, a high g and an edge 2–3 times too far out (mocks, PLAN 2026-12-14).
* **Uneven background.** The field term of (T.37) becomes n h(x, y) p_f(u), ln h a polynomial in position fitted to stars that cannot be members
  (> 3 mas/yr from the cluster), normalised to ∫ c h dA = ∫ c dA, then held fixed. It assumes that field stars with cluster-like motions are
  distributed like the faster ones.

## 21. Central dark mass of any size, stellar density fixed (`gcdf/darkcore.py`)

  Φ(r) = Φ_*(r) − Σ_k μ_k M_* / √(r² + a_k²),      a = 0: black hole.                          (T.46)

* ρ of the bound stars is held fixed; the reference f₀ is its Eddington inversion in Φ. The tiles (T.44) and the escaper tail (T.45) act on top.
* A flat core around a compact mass needs f < 0. A black hole gets a Bahcall–Wolf cusp (joined at k GM/σ₀², its mass included). In every case f₀ is
  made non-decreasing in binding energy, which adds a weak cusp. This raises the reference density only inside a few GM/σ₀².
* v₀, d (prior) and the HST error scale (prior 1.1 ± 0.15) are profiled for every mass. If s_HST is held fixed, underestimated errors look like mass;
  if it is free, part of a real central mass is hidden in it. The fake clusters measure how much.
* ΔlnL against "no dark mass" has no χ² distribution here: μ ≥ 0 is a boundary and a is undefined at μ = 0. Use the fake-cluster distribution.

## 22. How results are stated (from 2026-12-14)

* **Test:** p = (1 + k)/(1 + n), with k of n fake clusters, drawn from the fitted null model and refitted in full, at or above the observed statistic.
  If k = 0 the statement is p < 1/(n + 1); no Gaussian sigma is inferred from it.
* **Estimate:** raw value corrected by the mean offset in mocks, error = mock scatter × √(1 + 1/n) × Student t. The curvature error alone is not quoted.
* **Goodness of fit:** compared with refitted mocks, not with χ² tables (fitted tiles absorb degrees of freedom; correct models give a count χ² of 5–23).
* **Limits:** with measured coverage. **Pass rates:** with the Clopper–Pearson limit (5 of 5 only shows > 55%).
* **Several tests:** Holm. **Pre-set or looked at afterwards** is always said. M4 suggested these models, so M4 cannot confirm them independently.
* All errors are conditional on the error model of the proper motions, a spherical non-rotating steady cluster and one stellar population.

## 23. Freedom where the black hole hides: central anisotropy, cusp slope, core density (2026-12-17)

**Why.** The BH limit of §17 was too tight: a fake cluster with a true 1% BH gave 0.83% (PLAN.md, 2026-12-16). The
model held fixed three things that the data do not fix and that trade off against a central mass:
* the core density (one best fit to the counts);
* the cusp (Bahcall–Wolf 7/4 at one size);
* the central anisotropy (Cuddeford–Louis is isotropic inside r_a, so radial orbits could never imitate a black hole).

Each is now free. The limit must be the largest M_• that SOME allowed combination still fits.
Code: `gcdf/clcore.py` (CLForm), `gcdf/df.py` (h_two_radius), `gcdf/darkcore.py`, `gcdf/mode1.py` (_bw_cusp),
`gcdf/flexcore.py`. Star counts: `scripts/fixed_rho.py` (Counts.shape and Counts.lnl take base and model).

**Central anisotropy.** A second Cuddeford–Louis factor, with x_a = L²/(2 r_a² ε'), x_in = L²/(2 r_in² ε'),
ε' = ε + E_cut:

  f(E, L) = g(ε) (1 + x_a)^(−(α − β_in)) (1 + x_in)^(−β_in)                                       (T.47)

* β ≈ 0 for r ≪ r_in, β ≈ β_in for r_in ≪ r ≪ r_a, and β → α for r ≫ r_a.
* r_in = ∞ is the old model; its tables are identical to 3e−13.
* A pure Cuddeford (1991) L^(−2β₀) centre is the limit r_in → 0. It cannot be used in a flat core, because
  f = L^(−2β) g(E) forces ρ ∝ r^(−2β) at the centre.

**Cusp.** Around the BH, ρ = ρ_* [1 + (r/r_join)^(−2γ)]^(1/2), with r_join = k G M_•/σ₀².
* The slope γ and the size k are free; the defaults are 7/4 and 1.
* With a mass spectrum, the light stars we observe form shallower cusps than 7/4, down to about 3/2 (Bahcall & Wolf 1977).
* The star counts now see the cusp (Counts.shape), so the HST counts constrain γ and k directly.

**Core density.** The bound density is multiplied by a smooth correction:

  ρ_b → ρ_b m(r),   ln m = c₀ P(x) + Σ_{k≥1} c_k B(x − x_k),   x = ln r                          (T.48)

* B are uniform cubic B-splines between r_lo = 0.1 r₀ and r_hi = 5 r₀, with K = 4 by default.
* m = e^(c₀) inside r_lo and m = 1 beyond r_hi; m is C² everywhere.
* The potential and mass follow from Poisson's equation. The unbound tail is re-evaluated in the new potential, as for a dark mass.
* The c_k are nuisance parameters, fixed jointly by the counts and the velocities.

**What positivity says (tests/validate_flexcore.py, 41/41).**
* **Isotropic cusp around a point mass.**
  - f ≥ 0 for every γ from 0.75 to 1.75.
  - The slope is recovered to 4e−5, and σ_r² r/(G M_•) = 1/(1 + γ) to 0.1% (4/11 for Bahcall–Wolf).
  - At the same r_join, a shallow cusp holds more stars: 1.8 M_• for γ = 0.75, against 0.6 M_• for 7/4.
* **Anisotropy inside the cusp: an f ≥ 0 exists only if β_in < γ − ½.**
  - Derivation: in a Kepler potential, f = L^(−2β) ε^p gives ρ ∝ r^(−(p + 3/2 + β)), and the energy integral converges only for p > −1.
  - The numerical boundary falls exactly there, over 6 slopes × 5 values of β_in.
  - So a strongly radial centre needs a steep cusp. Anisotropy and cusp cannot be varied independently, which is why both are free together.
* **Radial anisotropy just outside a flat core is forbidden.**
  - r_in = 0.3 r₀ with β_in = 0.3 needs f < 0 for the most bound stars: min/max of g = −3.2. This persists with 120 and 400 energies.
  - This happens even though γ(r) ≥ 2β(r) holds at every radius.
  - The radial orbits from outside plunge through the core and over-fill it, so the most bound stars would have to be removed.
  - With r_in = 1 r₀ the same β_in is allowed.
  - So in a cored cluster the counts themselves limit how much radial anisotropy can imitate a black hole.
* **Numerical limit.** For β_in > 0.5 the angle integral is nearly singular, and the inversion residual reaches 30–90% even where theory allows a model. Fits must keep β_in ≤ 0.5.
* **Velocity tables.** Against the projected intrinsic moments of the same f (two zones, 1% BH, γ = 1.5), they agree to ≤ 4e−4.
* **Core correction.**
  - c = 0 changes nothing (exactly).
  - Poisson's equation holds to 1e−5.
  - The projected excess agrees with a brute-force line-of-sight sum to 4e−6.
  - The full model (correction + BH + cusp + both zones) keeps the target surface density to 0.8%.
* **Direct moments need a split speed integral.** They must split the speed integral at the escape energy, where f has a kink.
  - Without the split, tangential models appeared to miss ρ by up to 9% at 20 r₀; with it they agree to 6e−4.
  - The fitting tables were never affected: they sample f in velocity cells.

**Not yet done.** No fit uses this freedom yet. Next comes the joint maximum, at each M_•, over (escaper q, c, γ, k, r_in, β_in, r_a, α, v₀, d), from several starts. It runs first on the three check clusters of 2026-12-16, then on M4.

## 24. Fast Jeans models for the mass question (2026-12-17; `gcdf/jeans.py`, `gcdf/jeanslike.py`)

Why. The distribution-function fit of §23 costs ~0.5 s per model; with ~14 free parameters a single maximisation took
2-35 min and the black-hole profile hours. Following Vitral et al. (2022, NGC 3201 / NGC 6397), the mass question is
asked with the spherical Jeans equation; the distribution-function models remain the check that f >= 0 exists.

Model (all radii in arcmin, so D enters only as c = 0.29089 D pc/arcmin and k = 4.7405 D km/s per mas/yr):

    nu(x) = nu_ref(x) exp(sum_k c_k B_k(ln x))                                   (T.49, tracer, c_k ~ N(0,1))
    beta(x) = (beta_0 + beta_inf (x/x_a)^n) / (1 + (x/x_a)^n)                   (T.50, Baes & van Hese 2007)
    m(x) = m_*(x) + mu + mu_d x^3/(x^2 + a_d^2)^(3/2)                            (T.51, mass/M*: stars, BH, dark)
    nu sigma_r^2 = (G M*/c) int_x^edge [f(s)/f(x)] nu m / s^2 ds,  ln f = int 2 beta / x dx      (T.52)

Projected sigma_R^2, sigma_T^2, sigma_los^2 by Binney & Mamon (1982), as fixed matrices on the radial grid (r = R cosh t).
Mass follows the tracer: one population, no mass segregation (as Vitral et al.).

Likelihood: the terms of §§17-23 (Gaia Poisson positions + proper motions, HST and LOS with per-cell member fractions,
HST counts), with Gaussian velocity distributions of the Jeans moments. The data see the model only through four
curves on the projected grid, V = (ln Sigma, ln s_R, ln s_T, ln s_los); dlnL/dV is exact (one pass over the stars),
and dlnL/dtheta = dlnL/dV . dV/dtheta with dV/dtheta from finite differences of the Jeans model (envelope theorem for
the profiled nuisance amounts). Physical condition: beta(r) <= gamma(r)/2 at 1e-3 to 30 arcmin (An & Evans 2006;
Ciotti & Morganti 2010), as a steep penalty.

Accuracy (tests/validate_jeans.py, 19/19): Plummer isotropic and Osipkov-Merritt to < 0.2%; against M4's
distribution-function model with a 1% black hole, cusp and two anisotropy zones, sigma_r^2 to 0.1% and the projected
dispersions of its velocity tables to 0.03%. Cost: model 0.4 ms, likelihood 6 ms, likelihood + gradient 23 ms (the
gradient agrees with brute-force differences to 1e-5), one maximisation 3-4 s, a full profile 4-5 min.

Main approximation: Gaussian velocity distributions. The fakes are drawn from distribution functions (non-Gaussian),
so they measure its cost.

### 24.1 Stellar cusp around the black hole, and which Jeans solutions have an f >= 0 (2026-12-17)

A flat stellar core around a point mass needs f < 0 (§23: in a Kepler potential f >= 0 needs gamma > beta + 1/2).
The Jeans model therefore carries the cusp of §23 on the tracer:

    nu -> nu [1 + (x/x_j)^(-2 gc)]^(1/2),   x_j = k mu / s0                          (T.53)

with s0 the central sigma_r^2 of the reference model (per G M*/c, fixed per cluster), so x_j = k G M_bh / sigma_0^2
grows smoothly from 0 with mu. Free: gc and ln k in [0.5, 8]. Tests (tests/validate_jeans.py J5, 24/24): the slope
inside x_j/100 equals gc to 2e-4; mu = 1e-7 changes sigma_los^2 by < 2e-5; the isotropic Kepler cusp gives
sigma_r^2 r / (G M_bh) = 1/(1 + gc) to 6e-5.

Conditions imposed in the fit: beta <= gamma/2 (1e-3 to 30') and, where the black hole holds more mass than the stars
inside r, gamma >= beta + 1/2. These are necessary, not sufficient. The exact check (scripts/jeans_df_check.py:
CLForm with the same density, cusp and black hole, two-radius anisotropy fitted to the Jeans beta inside 12') on M4's
best solution at mu = 1.25% (which had gc at its lower bound 0.55, k = 0.5):

| cusp slope gc | 0.55 | 0.75 | 1.0 | 1.25 | 1.5 | 1.75 |
|---|---|---|---|---|---|---|
| min f / max f (k = 0.5, 1, 2) | -0.10, -0.07, -0.04 | +4e-5 to +6e-5 | > 0 | > 0 | > 0 | ~0 (+-3e-4) |

so the family (T.53) on M4's core has f >= 0 only for gc >= 0.75 (isotropic or with the fitted anisotropy alike).
From then on gc is bounded below by 0.75. With gc in range the exact model reproduces the Jeans beta inside 12' to
0.03-0.06 and the shapes of the three projected dispersions to 2-3.5%.

Beyond ~12' the exact models' escapers are isotropic and pull beta to 0, while the Jeans beta stays at beta_inf: the
Jeans model is more free than any f of the escaper family out there. This matters for dark matter at large radius
(§24.2), not for the black hole.

With the bound gc >= 0.75 the black-hole profile of M4 changes little (best 1.25%, 95% limit 1.63%, gain 7.1 in
ln L; 1.64% with gc >= 0.55), but beyond mu ~ 1% the fit puts gc and k at their lower bounds: the data prefer the
weakest cusp that is still physical. The exact check on the new best fits gives min f / max f = +4e-5 at mu = 1.25%
and 1.5% (f >= 0), and -5e-4 at mu = 0 (gc = 1.75 there; the grid-noise level of the gc = 1.75 row above).

### 24.2 Dark matter at large radius: the tide, not a halo (2026-12-17)

Dark matter enters (T.51) as a Plummer sphere of mass mu_d M* and scale a_d. Profiles at fixed a_d = 10', 30', 100'
(scripts/jeans_fit.py profile real --which mu_d --ad a; the black hole held at 0):

| scale | all stars: best, 95% limit, gain in ln L | stars inside 15' only: best, 95% limit, gain |
|---|---|---|
| 10' | 0.20, 0.33, 5.7 | 0.10, 0.21, 0.5 |
| 30' | 0.80, 1.07, 18.9 | 0.80, 1.41, 2.9 |
| 100' | 1.5 (grid end), none, 9.0 | not run |

With all stars, M4 "prefers" a dark mass of ~80% of M* at 30', a gain almost entirely in the Gaia proper motions.
No fake without dark matter gains more than 1.2. It is not dark matter:

1. **Where.** Model-free dispersions in radial bins (scripts/jeans_outer_diag.py: per bin, the ML (sigma_R, sigma_T)
   of the Gaia stars given their positions, with the cluster/field amounts of the best fit) decline smoothly and
   flatten beyond ~15'. The no-dark-matter fit falls below them at 20-28'. A fake's bins follow its model at all R
   (r_updates/figures/jeans_outer_dispersion.png).
2. **Not the errors.** The stars with errors below and above the median (0.06 mas/yr) give the same dispersions in
   every bin, so under-estimated Gaia errors (which would inflate small dispersions most) are excluded.
3. **The tide.** M4's orbit has pericentre 0.62 kpc (Baumgardt orbits table). For a flat rotation curve of 220 km/s,
   r_J = (G M R^2 / 2 V^2)^(1/3) is ~12 pc ~ 22' at pericentre and ~55 pc ~ 100' at apocentre (Baumgardt's r_t =
   54 pc). The stars at 20-40' are outside the pericentric Jacobi radius: tidally heated, potential escapers or
   unbound. They keep sigma high at large R (Küpper et al. 2010; Claydon et al. 2017), which a steady spherical Jeans
   model can only imitate with extra mass. The same effect raised ln L by 81 when unbound stars were added to the DF
   fits (r_updates/UPDATE.md).
4. **The test.** Keeping only stars inside 15' (~0.7 r_J at pericentre, ~2 r_h; scripts/jeans_cut.py ends the Gaia
   footprint there and drops the 86 LOS stars outside) removes the signal: gains 0.5 (10') and 2.9 (30'). The black
   hole does not move (best 1.25%, limit 1.61%, gain 5.2).

What the data inside 15' constrain is the dark mass inside 15', M_d(<15') = mu_d 15^3/(15^2 + a^2)^(3/2): the two
scales give the same 95% limit, **0.12 M* (10') and 0.13 M* (30')**. Calibration on fakes cut the same way
(scripts/jeans_queue_r15.sh, scale 10'; panel c of r_updates/figures/jeans_dark_tests.png):

| truth mu_d (inside 15') | n | limit >= truth | best fits | 95% limits | gains in ln L |
|---|---|---|---|---|---|
| 0 | 11 | 11 | 0-0.15 | 0.07-0.31 | 0-2.0 |
| 0.20 (0.115 M*) | 5 | 5 | 0.2-0.3 | 0.32-0.42 | 2.4-5.6 |

M4 cut at 15' (gain 0.5, limit 0.21) looks like the fakes without dark matter. **Result: dark mass inside 15'
(7.8 pc, ~2 r_h) < 0.12 M* ~ 9e3 Msun at 95%**, calibrated by 16/16 fakes.

Also seen on fakes without the cut (scale 30'): the 11 fakes without dark matter give limits 0.08-0.42 M*, but of 5
fakes with 0.3 M* only 3 have limits above the truth (best fits 0-0.4). A halo whose mass lies mostly outside 15' is
degenerate with beta_inf (the Jeans model is freer there than the true f, §24.1), so no limit on such a halo is
claimed.

### 24.3 Can mass segregation fake the central mass? (2026-12-17)

The Jeans fit assumes mass follows the tracer stars (0.5-0.85 Msun, near the turn-off). In a segregated cluster the
excess mass inside r over that assumption,

    excess(r) = [M_tot(<r) - M_tot N_tr(<r)/N_tr] / M_tot,

is what the point mass mu can absorb. scripts/segregation_excess.py evaluates it in multimass King models
(gcdf.multimass, LIMEPY conventions, delta = 1/2; mass function gcdf.massfunction with white dwarfs and 5% of the
neutron stars retained), W0 = 5-8, with a fraction of the stellar-mass black holes retained:

| stellar BHs retained (of mass) | W0 | excess at 0.05 r_h | 0.1 r_h | 0.2 r_h | 0.5 r_h |
|---|---|---|---|---|---|
| none | 5 / 6 / 7 / 8 | -0.04 / -0.17 / -0.10 / +0.07% | -0.25 / -0.96 / -0.80 / -0.47% | -1.4 / -2.9 / -2.1 / -1.7% | -5.3 / -5.8 / -4.6 / -4.4% |
| 0.1% | 5-8 | +0.02 to +0.05% | -0.1 to -0.3% | -1.1 to -1.7% | -5.0 to -5.6% |
| 1% | 6, 7 | +0.22% | +0.41% | +0.65% | +0.1% |
| 2% | 6, 7 | +0.32% | +0.62% | +1.10% | +1.3% |

(r_h = 3D half-mass radius, 3.95 pc = 7.3' for M4; data/interim/segregation_excess.json,
r_updates/figures/segregation_excess.png.)

* Ordinary segregation (main-sequence stars, white dwarfs, neutron stars) gives no central excess: the turn-off
  tracers are among the heaviest luminous stars, more concentrated than the total mass, so mass-follows-light puts
  slightly too much mass at the centre. It works against a false black hole.
* Stellar black holes holding 1-2% of the mass give a positive excess, but spread over ~0.3 r_h (~2'): only
  0.2-0.3% inside 0.05 r_h (0.37'). M4's signal is point-like (1.25%; best extended alternative 2% at 0.24' =
  0.03 r_h). In these equilibrium models a BH population would have to be ~10x more concentrated to imitate it.
* Not excluded: a compact dark subsystem (stellar BHs or neutron stars decoupled from the stars, as in N-body
  models after the Spitzer instability), which the multimass King models do not describe. That is the "extended
  dark mass" alternative, which the data cannot tell from a black hole (§24.2 remnant fakes: 0.1' remnant
  clusters are fitted as 1-1.5% black holes).
