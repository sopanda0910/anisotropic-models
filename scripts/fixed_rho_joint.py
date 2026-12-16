"""Black-hole profile with rho(r) free within what the counts allow.

Joint ln L(q, mu) = HST count ln L(q) + velocity-fit ln L(q, mu). The second term already holds the Gaia positions, so
nothing is counted twice. For each black-hole mass mu:
  1. q moves to the maximum of [count ln L(q) + parabola in q for the rest]; the parabola comes from central
     differences at three masses, interpolated in mass;
  2. the exact joint ln L is computed at that q. "predicted" against "exact" in the output tests step 1.
This is a single step from the counts-only fit, so it can miss a second solution further away.
-> data/interim/NGC6121_fixed_rho_joint.json
"""

import json, time
import numpy as np
from scipy.optimize import minimize
import fixed_rho as X, fixed_rho_mocks as M
from fixed_rho_errors import MU, show

# black-hole masses at which the derivatives with respect to q are measured
KN = (0.0, 0.0075, 0.015)
I5 = np.eye(5)
inside = lambda q: np.clip(q, M.LO, M.HI)


def hst(C, q):
    """ln L of the HST counts alone at density q."""
    return C.lnl(q, full=True)[1]


def joint(S, C, d, q, mu, al, y, fixed=False):
    """exact joint ln L at density q: alpha, v0 and d maximised (alpha kept if fixed). Returns value, alpha, y"""
    base = M.mkbase(q)
    r0 = float(np.exp(q[2]))
    b = dict(S.best, r0=r0)
    if fixed:
        b.update(v0=float(np.exp(y[0])), d=float(np.exp(y[1])))
        v, _, _, y, _ = X.profile(M.form(base, r0, M.RA, al, mu), d, b, S.P)
    else:
        v, al, y, _ = M.best_alpha(S, d, base, M.CLForm(base), r0, M.RA, mu, al, y, b)
        assert y is not None
    return v + hst(C, q), al, y


def run(S, d, Rh, q0):
    """Profiles over black-hole mass: (rho fixed at q0, rho moved, the q used, predicted gain), one entry per mass in MU."""
    C = M.counts(S, d, Rh)
    c0 = C.lnl(q0)
    al, y, at = M.AL, None, {}
    # profile with the density fixed
    for mu in MU:
        v, al, y = joint(S, C, d, q0, mu, al, y)
        at[mu] = (v, al, y)
    G, K = [], []
    # gradient G and curvature K of the velocity part with respect to each density parameter
    for mu in KN:
        v, al, y = at[mu]
        D = []
        for e in I5:
            D.append(
                [
                    joint(S, C, d, z, mu, al, y, True)[0] - C.lnl(z)
                    for z in (inside(q0 + M.SCALE * e), inside(q0 - M.SCALE * e))
                ]
            )
        D = np.array(D) - (v - c0)
        G.append((D[:, 0] - D[:, 1]) / 2)
        K.append(np.minimum(D.sum(1), 0))
    new, qs, pred, z0 = [], [], [], np.zeros(5)
    for mu in MU:
        # Lagrange interpolation of G and K in black-hole mass
        W = [np.prod([(mu - b) / (a - b) for b in KN if b != a]) for a in KN]
        g, k = np.dot(W, G), np.minimum(np.dot(W, K), 0)

        def fun(z):
            q = q0 + M.SCALE * z
            over = np.sum(np.maximum(M.LO - q, 0) + np.maximum(q - M.HI, 0))
            try:
                return -(C.lnl(inside(q)) - c0 + g @ z + 0.5 * k @ z**2) + 1e3 * over
            except (ValueError, IndexError, FloatingPointError):
                return 1e6

        jac = lambda z: np.array([(fun(z + 0.15 * e) - fun(z - 0.15 * e)) / 0.3 for e in I5])
        s = minimize(fun, z0, jac=jac, method="BFGS", options=dict(gtol=0.1, maxiter=15))
        z0 = s.x
        q = inside(q0 + M.SCALE * z0)
        v, al, y = at[mu]
        w = joint(S, C, d, q, mu, al, y)[0]
        pred.append(-s.fun)
        new.append(max(w, v))
        qs.append(q.tolist())
        print(
            f"    BH {100 * mu:.2f}%: moving rho gains {w - v:.2f} (predicted {-s.fun:.2f}), counts alone {C.lnl(q) - c0:.2f}, q {np.round(q, 2)}",
            flush=True,
        )
    return [at[m][0] for m in MU], new, qs, pred


if __name__ == "__main__":
    S = M.Setup()
    res = {}
    for bh, seed in ((0.01, 20003), (0.0, 20001), (0.005, 20002), (None, 0)):
        t = time.time()
        if bh is None:
            d, Rh, q = S.data, S.Rh, np.array(json.load(open(X.OUT.replace(".json", "_real.json")))["q"])
            print("M4")
        else:
            d, Rh, sh = S.draw(bh, seed)
            q = np.array(json.load(open(X.OUT.replace(".json", f"_check_{bh}_{seed}.json")))["q"])
            print(f"fake BH {100 * bh}% seed {seed}")
        a, b, qs, pr = run(S, d, Rh, q)
        res[str(seed)] = dict(
            bh=bh,
            fixed=show("rho fixed at the counts-only fit", a),
            joint=show("rho free within the counts    ", b),
            q=qs,
            predicted=pr,
        )
        json.dump(res, open(X.OUT.replace(".json", "_joint.json"), "w"))
        print(f"  {time.time() - t:.0f} s", flush=True)
