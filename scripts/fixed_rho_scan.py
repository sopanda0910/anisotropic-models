"""Anisotropy at fixed rho(r), then dark masses on top, scored star by star (PLAN.md 2026-12-16).

Run after `scripts/fixed_rho.py density`; notation as there. Steps: (1) a grid of (ra, alpha) without dark mass,
(2) black holes and extended dark masses for the old density, the new density, and its best anisotropy,
(3) dependence on the HST error scale, (4) finer tables as a numerical check.
-> data/interim/NGC6121_fixed_rho_ext.json
"""

import sys, json, numpy as np

sys.path[:0] = ['.', 'scripts']
import fixed_rho as X
from gcdf.clcore import CLForm, BoundBase
from gcdf.darkcore import Base
from freeform_run import rings_TR
from escaper_run import model_at, per_star

d, best, p, _ = X.setup()
J = json.load(open(X.OUT))
P = d.params
# B: cached density models (old / new);  out: one dictionary per model, saved at the end
B = {}
out = []


def run(ra, al, parts=(), s=X.S_HST, old=False, tab={}):
    """Fit one model and store it in `out`; None if it cannot keep the fixed density to 2%.

    ra [r_h], al: anisotropy; parts: ((mass fraction, Plummer scale [arcmin]), ...); s: HST error scale; old: use the
    old density; tab: table sizes. Returns (ln L, model, Fit, solution, (ln v0, ln d), errors, ln L of each star by set).
    """
    z = np.array(J['old' if old else 'q'])
    r0 = np.exp(z[2])
    if old not in B:
        b = BoundBase(model_at(np.r_[z[:3], 0, 0, z[3:]]))
        B[old] = b, CLForm(b)
    ff = CLForm(B[old][0], [(m, a / r0) for m, a in parts], ra * 4.645 / r0, al, **tab)
    dev = X.keeps_rho(ff, B[old][1], r0)
    if dev > 0.02:
        return None
    v, F, f, y, se = X.profile(ff, d, dict(best, r0=r0, s_hst=s), P)
    ps = per_star(F, f['x'])
    n = 0
    by = {}
    for k, q in d.sets.items():
        by[k] = ps[n : n + len(q['R'])]
        n += len(q['R'])
    out.append(
        dict(
            ra=ra,
            al=al,
            parts=parts,
            s=s,
            old=old,
            fine=bool(tab),
            lnL=v,
            y=y.tolist(),
            g_neg=ff.g_neg,
            dev=dev,
            by={k: float(q.sum()) for k, q in by.items()},
            TR=rings_TR(ff.table(np.ones(1)), F.best, d).tolist(),
        )
    )
    return v, ff, F, f, y, se, by


# (1) anisotropy grid
keep = None
print('ANISOTROPY at the new density, no mass')
iso = run(np.inf, 0.0)[0]
print('isotropic', round(iso, 1))
for ra in (0.5, 1, 2, 3, 5):
    for al in (0.25, -0.25, -0.5, -1, -2, -3):
        r = run(ra, al)
        if r is None:
            print('ra', ra, 'al', al, 'does not keep rho')
            continue
        print(
            f'ra {ra} al {al}: gain over isotropic {r[0]-iso:.1f} T/R', np.round(out[-1]['TR'], 3), flush=True
        )
        if keep is None or r[0] > keep[0]:
            keep = (r[0], ra, al)
v, ra, al = keep
print('best', keep)
# (2) dark masses, with the gain in ln L and its star-to-star standard error
for old, r, a in ((True, np.inf, 0.0), (False, np.inf, 0.0), (False, ra, al)):
    q = run(r, a, old=old)
    v0, b0 = q[0], q[-1]
    print('OLD' if old else 'NEW', 'density ra', r, 'al', a, 'lnL', round(v0, 1))
    for parts in (
        ((0.0025, 0),),
        ((0.005, 0),),
        ((0.0075, 0),),
        ((0.01, 0),),
        ((0.015, 0),),
        ((0.0025, 0.25),),
        ((0.005, 0.25),),
        ((0.01, 0.25),),
        ((0.02, 0.25),),
        ((0.005, 1.0),),
        ((0.01, 1.0),),
        ((0.02, 1.0),),
    ):
        w = run(r, a, parts, old=old)
        if w is None:
            print('   ', parts[0], 'does not keep rho')
            continue
        dd = np.concatenate([w[-1][k] - b0[k] for k in b0])
        print(
            '   ',
            parts[0],
            'gain %.1f' % (w[0] - v0),
            'SE %.1f' % (dd.std() * len(dd) ** 0.5),
            {k: round(float((w[-1][k] - b0[k]).sum()), 1) for k in b0},
            'v0 %.2f g_neg %.0e' % (np.exp(w[4][0]), w[1].g_neg),
            flush=True,
        )
# (3) dependence on the HST error scale
print('HST error scale, best anisotropy')
for s in (0.95, 1.15, 1.3):
    v0 = run(ra, al, s=s)[0]
    print(
        ' ',
        s,
        'no mass',
        round(v0, 1),
        [(m, round(q[0] - v0, 1)) for m in (0.0025, 0.005, 0.01) for q in [run(ra, al, ((m, 0),), s=s)] if q],
        flush=True,
    )
# (4) finer tables: the gains must not change
f = dict(n=60, nR=100, nz=70)
a = run(ra, al)
b = run(ra, al, tab=f)
c = run(ra, al, ((0.005, 0),))
e = run(ra, al, ((0.005, 0),), tab=f)
print(
    'finer tables: lnL change %.2f, gain of 0.5%% BH %.2f -> %.2f' % (b[0] - a[0], c[0] - a[0], e[0] - b[0])
)
json.dump(out, open('data/interim/NGC6121_fixed_rho_ext.json', 'w'))
