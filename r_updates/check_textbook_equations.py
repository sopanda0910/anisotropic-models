"""Stand-alone numerical checks of three points in SDfP Section 3.2 (needs only numpy and scipy).

1. (3.43): Hernquist sphere, f = L f1(E). Integrate f over velocity and compare with the Hernquist density.
2. (3.61b): put the known ergodic DF of the Hernquist sphere into rho = int g K dE with alpha = 0.
3. Figure 3.11: beta(10 b) of Cuddeford-Louis Plummer spheres, against the quantity defined in the caption, beta' = beta / (2 - beta).
"""

import numpy as np
from scipy.integrate import quad

pi = np.pi
rho = lambda r: 1 / (2 * pi * r * (1 + r) ** 3)  # Hernquist, G = M = b = 1
psi = lambda r: 1 / (1 + r)  # -Phi


def f1(e, c):  # (3.43) with the coefficient of E^2 left free, e = -E
    return e**3 * (5 - 5 * e + c * e**2) / (pi**3 * (1 - e) ** 4)


def f_ergodic(e):  # Hernquist (1990)
    q = np.sqrt(e)
    return (3 * np.arcsin(q) + q * np.sqrt(1 - e) * (1 - 2 * e) * (8 * e * e - 8 * e - 3)) / (
        8 * np.sqrt(2) * pi**3 * (1 - e) ** 2.5
    )


print("1. density from f = L f1(E) divided by the Hernquist density")
for r in (0.1, 1.0, 10.0):
    p = psi(r)
    a = []
    for c in (3.0, 1.5):  # rho = 2 pi^2 r int (psi - e) f1 de
        a.append(2 * pi**2 * r * quad(lambda e: (p - e) * f1(e, c), 0, p, epsrel=1e-11)[0] / rho(r))
    print(f"   r = {r:4.1f} b:  3 E^2 (as printed) {a[0]:.6f}    (3/2) E^2 {a[1]:.6f}")

print("2. density from the ergodic DF, alpha = 0 (eta integral = 1), divided by the Hernquist density")
for r in (0.1, 1.0, 10.0):
    p = psi(r)
    I = quad(lambda t: f_ergodic(p * (1 - t * t)) * np.sqrt(p) * t * 2 * p * t, 0, 1, epsrel=1e-11)[0]
    print(
        f"   r = {r:4.1f} b:  prefactor 2^(3/2) pi (as printed) {2**1.5 * pi * I / rho(r):.6f}    2^(5/2) pi {2**2.5 * pi * I / rho(r):.6f}"
    )

print(
    "3. Figure 3.11 at r = 10 b (beta from the project's Cuddeford-Louis inversion, tests/validate_binney.py T8)"
)
for al, b, fig in ((1, 0.694, 0.53), (-1, -0.948, -0.32)):
    print(
        f"   alpha = {al:+d}: beta = {b:+.3f}, beta/(2 - beta) = {b / (2 - b):+.3f}, read off the figure {fig:+.2f}"
    )
