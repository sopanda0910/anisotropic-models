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

---

## 13. Why combine Gaia, HST and MUSE

| | Gaia DR4 | HST | MUSE |
|---|---|---|---|
| Measures | absolute PMs (+ RVs for bright stars) | relative PMs | LOS velocities |
| Where | whole cluster, out to tidal radius; poor in crowded core | core (inner ~1–3′) | core / inner region |
| Strength | coverage, field-star rejection, absolute frame | precision over long baselines, crowded fields | thousands of RVs → LOSVD |

Together they give 3D kinematics from the centre to the tidal radius. That is needed to
separate β(r) from M(r), dark matter and an IMBH.
