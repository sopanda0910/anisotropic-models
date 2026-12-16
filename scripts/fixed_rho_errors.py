"""What makes the fixed-rho black-hole limit wrong?

The three check clusters of fixed_rho_mocks.py (and M4) again, at ra = 3 r_h with alpha, v0 and d free:
  A  fitted rho, s_hst free with its measured prior 1.057 +- 0.058 (three values, parabola in s_hst)
  B  fitted rho, s_hst fixed (as before)
  C  true rho,   s_hst fixed
  D  fitted rho, true s_hst
  E  true rho,   true s_hst
(s_hst: scale of the quoted HST errors.) If the limit is right in C but not in B, the error of rho is the cause.
-> data/interim/NGC6121_fixed_rho_errors.json
"""

import json, time
import numpy as np
import fixed_rho as X, fixed_rho_mocks as M
from darkcore_run import limit

# MU: black-hole mass / stellar mass;  Z: offsets of s_hst in units of its uncertainty
MU = (0.0, 0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015)
Z = np.array([-1.5, 0.0, 1.5])


def curve(S, d, q, s):
    """ln L against black-hole mass at density q and HST error scale s, with alpha, v0 and d maximised for each mass."""
    base = M.mkbase(q)
    iso = M.CLForm(base)
    r0 = float(np.exp(q[2]))
    b = dict(S.best, r0=r0, s_hst=float(s))
    al, y, out = M.AL, None, []
    for mu in MU:
        v, al, y, _ = M.best_alpha(S, d, base, iso, r0, M.RA, mu, al, y, b)
        assert y is not None, (mu, s)
        out.append(v)
    return np.array(out)


def peak(v):
    """maximum over s_hst (in units of its sd, prior included) of the parabola through three points; also where"""
    v = v - 0.5 * Z**2
    c = np.polyfit(Z, v, 2)
    assert c[0] < 0
    z = -c[1] / (2 * c[0])
    return (float(np.polyval(c, z)), float(z))


def show(nm, v, extra=""):
    """Print a profile relative to zero mass, with its 95% limit, and return both."""
    v = np.array(v) - v[0]
    lim = limit([[m, x] for m, x in zip(MU, v)])
    print(
        f"  {nm}: {np.round(v, 1)} max {v.max():.1f} at {100 * MU[int(v.argmax())]:.2f}%, limit {100 * lim:.2f}% {extra}",
        flush=True,
    )
    return dict(prof=v.tolist(), limit=lim)


if __name__ == "__main__":
    S = M.Setup()
    res = {}
    for bh, seed in ((0.01, 20003), (0.0, 20001), (0.005, 20002), (None, 0)):
        t = time.time()
        r = {}
        if bh is None:
            d, q, sh = S.data, np.array(json.load(open(X.OUT.replace(".json", "_real.json")))["q"]), None
            print("M4")
        else:
            d, _, sh = S.draw(bh, seed)
            q = np.array(json.load(open(X.OUT.replace(".json", f"_check_{bh}_{seed}.json")))["q"])
            print(f"fake BH {100 * bh}% seed {seed}, true s_hst {sh:.3f}")
        c = np.array([curve(S, d, q, X.S_HST + z * M.SD_HST) for z in Z])
        pk = [peak(c[:, i]) for i in range(len(MU))]
        r["B"] = show("B fitted rho, s_hst fixed ", c[1])
        r["A"] = show(
            "A fitted rho, s_hst free  ",
            [p[0] for p in pk],
            f"s_hst at each mass {np.round([X.S_HST + p[1] * M.SD_HST for p in pk], 3)}",
        )
        if bh is not None:
            r["C"] = show("C true rho, s_hst fixed   ", curve(S, d, S.q, X.S_HST))
            r["D"] = show("D fitted rho, true s_hst  ", curve(S, d, q, sh))
            r["E"] = show("E true rho, true s_hst    ", curve(S, d, S.q, sh))
        res[str(seed)] = dict(bh=bh, s_true=sh, **r)
        json.dump(res, open(X.OUT.replace(".json", "_errors.json"), "w"))
        print(f"  {time.time() - t:.0f} s", flush=True)
