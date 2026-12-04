"""gcdf — distribution-function models of globular clusters.

Units: G = 1 throughout the dynamics code. Physical units are attached only when
comparing with data (see gcdf.units, to be added).

Modules
-------
potential   spherical potentials on a radial grid: Phi(r), M(r), r(Phi), L_c(E), T_r(E, L)
df          distribution functions f(E, L): ergodic part f1(E) times an anisotropy factor
moments     intrinsic moments rho, sigma_r^2, sigma_t^2, beta(r) of a DF, by quadrature
project     projected (on-sky) moments: Sigma, sigma_los, sigma_pmR, sigma_pmT  (THEORY T.4-T.7)
inversion   Eddington inversion and the general Volterra inversion for f1(E) (THEORY T.16)
"""
