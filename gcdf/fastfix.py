"""Fast versions of two steps of the fixed-density test. They give the same results as the originals
(compared in PLAN.md, 2026-12-16).

FastEscaper  gcdf.escapers.Escaper with the Poisson equation integrated in numba (4th-order Runge-Kutta in ln r).
fit_one      Fit.fit_ref (gcdf.freeform) for a ONE-component model, by Newton steps. It uses the fact that the problem
             separates: (number of cluster stars, field density) depend on the Gaia stars only, and each HST or LOS
             cell has its own cluster fraction.

Units: G = sigma = r0 = 1 (model units). psi = Phi(r_crit) - Phi, so psi > 0 inside the critical radius.
"""

import numpy as np
from numba import njit

from . import likelihood as LK
from .escapers import Escaper


@njit(cache=True)
def _ode(p0, dp, rho, Ec, W0, h, nmax):
    """Integrate Poisson's equation for psi(r) and M(r) outward from the centre.

    rho[i] is the density tabulated at psi = p0 + i dp; W0 is the central psi; Ec = E_cut, the energy above escape at
    which the unbound stars are cut off; h is the step in ln r. Stops where psi = -Ec, the edge of the unbound stars.
    Returns ln r, psi and M at each step.
    """
    n = len(rho)
    lr, ps, ms = np.zeros(nmax), np.zeros(nmax), np.zeros(nmax)

    # right-hand side: dpsi/dln r = -M/r and dM/dln r = 4 pi r^3 rho(psi), at x = ln r, y = psi
    def d(x, y, m):
        r = np.exp(x)
        t = (y - p0) / dp
        if y <= -Ec:
            q = 0.0
        else:
            i = min(max(int(t), 0), n - 2)
            q = rho[i] + (t - i) * (rho[i + 1] - rho[i])
        return -m / r, 4 * np.pi * r**3 * q

    # start at r = 1e-3 with the series for a uniform core: psi = W0 - (2 pi/3) rho0 r^2, M = (4 pi/3) rho0 r^3,
    # where rho0 = 9/(4 pi) in these units
    x, y, m = np.log(1e-3), W0 - 1.5e-6, 3e-9
    lr[0], ps[0], ms[0] = x, y, m
    for k in range(1, nmax):
        # one Runge-Kutta step
        a1, b1 = d(x, y, m)
        a2, b2 = d(x + h / 2, y + h / 2 * a1, m + h / 2 * b1)
        a3, b3 = d(x + h / 2, y + h / 2 * a2, m + h / 2 * b2)
        a4, b4 = d(x + h, y + h * a3, m + h * b3)
        y += h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        m += h / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
        x += h
        lr[k], ps[k], ms[k] = x, y, m
        if y <= -Ec + 1e-9:
            return lr[: k + 1], ps[: k + 1], ms[: k + 1]
    return lr, ps, ms


class FastEscaper(Escaper):
    """Escaper with a faster Poisson solver; the model and its attributes are the same."""
    def _solve(self, Ec):
        """Solve the model for a trial E_cut = Ec. Returns r, psi, M and the critical radius (where psi = 0)."""
        from .escapers import _rho

        self.A, self.Ec = 1.0, Ec
        # normalise f so that the central density is 9/(4 pi), which makes r0 the King radius
        self.A = 9 / (4 * np.pi) / float(_rho(np.array(self.W0), self.f, Ec))
        # density as a function of psi: computed on a grid that is dense near psi = 0, then put on a uniform one
        p = np.sort(np.r_[np.linspace(-Ec, self.W0, 900), self.W0 * np.linspace(0, 0.1, 200) ** 2])
        u = np.linspace(-Ec, self.W0, 12000)
        x, psi, M = _ode(-Ec, u[1] - u[0], np.interp(u, p, _rho(p, self.f, Ec)), Ec, self.W0, 0.01, 1500)
        k = int(np.argmax(psi <= 0))
        if psi[k] > 0:
            raise ValueError("no edge")
        # critical radius: linear interpolation in ln r to psi = 0
        rc = float(np.exp(x[k - 1] + (x[k] - x[k - 1]) * psi[k - 1] / (psi[k - 1] - psi[k])))
        return np.exp(x), psi, M, rc


def fit_one(F):
    """Best normalisation, field density and cluster fractions of a one-component model F (gcdf.freeform.Fit).

    Returns the same dictionary as F.fit_ref(): x = (ln N, ln field density, logit of each cell's cluster fraction),
    w = N, lnL = log-likelihood, obj = lnL including the weak prior on the fractions.
    """
    x, ps = [], 0.0
    # 1. Gaia stars: a, b = probability density of each star under the cluster and under the field
    g = F.D["gaia"]
    a, b = g["A"][:, 0], g["b"]
    m = b.max()
    _, N, nf, _ = LK._profile_counts(a / m, b / m, g["G"][0], g["H"])
    N, nf = max(N, 1e-300), max(nf, 1e-300)
    L = N * a + nf * b + 1e-300
    tot = np.log(L).sum() - N * g["G"][0] - nf * g["H"]
    x = [np.log(N), np.log(nf)]
    # 2. HST and LOS stars: one cluster fraction e = 1/(1 + exp(-t)) per cell, with the prior t ~ N(4, 3^2)
    for key in F.cells:
        d = F.D[key]
        # cluster probability density of each star given its position, with an outlier part fo
        pc = (1 - d["fo"]) * d["A"][:, 0] / (d["S"][:, 0] + 1e-300) + (d["fo"] * d["po"] if d["fo"] else 0.0)
        b, c, nc = d["b"], d["cell"], d["nc"]
        t = np.full(nc, 4.0)

        # log-likelihood of every cell (c = cell of each star)
        def val(t):
            e = 1 / (1 + np.exp(-t))
            return np.bincount(c, np.log(e[c] * pc + (1 - e[c]) * b + 1e-300), nc) - 0.5 * (t - 4) ** 2 / 9

        v = val(t)
        for _ in range(60):
            e = 1 / (1 + np.exp(-t))
            s = e * (1 - e)
            z = (pc - b) / (e[c] * pc + (1 - e[c]) * b + 1e-300)
            # first derivative g1 and minus the second derivative h of val with respect to t
            g1 = np.bincount(c, z, nc) * s - (t - 4) / 9
            h = np.bincount(c, z * z, nc) * s * s - np.bincount(c, z, nc) * s * (1 - 2 * e) + 1 / 9
            st = np.where(h > 0, g1 / np.where(h > 0, h, 1), np.sign(g1))
            st = np.clip(st, -2, 2)
            new = val(t + st)
            # halve the step in any cell where ln L went down
            while np.any(new < v - 1e-12) and np.abs(st).max() > 1e-9:
                st = np.where(new < v - 1e-12, st / 2, st)
                new = val(t + st)
            t, v = t + st, new
            if np.abs(st).max() < 1e-6:
                break
        tot += v.sum()
        ps += 0.5 * ((t - 4) ** 2 / 9).sum()
        x += t.tolist()
    return dict(x=np.array(x), w=np.array([N]), lnL=tot + ps, obj=tot, nit=0, ok=True)
