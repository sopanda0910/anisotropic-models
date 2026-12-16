"""Is the true density of each fake cluster a good solution that the one-step joint fit misses?

For the three check clusters: joint ln L at the true density, at the fitted one, and on the straight line between
them. A dip along the line means two separate solutions. Run after fixed_rho_joint.py; prints only.
"""

import sys, json, numpy as np

sys.path[:0] = ['.', 'scripts']
import fixed_rho as X, fixed_rho_mocks as M, fixed_rho_joint as J
from fixed_rho_errors import MU

# alpha = -2.05 and (v0 [km/s], d [kpc]) = (4.8, 1.83) are starting values close to the truth
S = M.Setup()
r = json.load(open(X.OUT.replace('.json', '_joint.json')))
for bh, seed in ((0.01, 20003), (0.0, 20001), (0.005, 20002)):
    d, Rh, sh = S.draw(bh, seed)
    C = M.counts(S, d, Rh)
    R = r[str(seed)]
    q0 = np.array(json.load(open(X.OUT.replace('.json', f'_check_{bh}_{seed}.json')))['q'])
    print(seed, 'counts lnL: fit %.2f truth %.2f' % (C.lnl(q0), C.lnl(S.q)), flush=True)
    i = MU.index(bh)
    Q = np.array(R['q'][i])
    vf = J.joint(S, C, d, Q, bh, -2.05, np.log([4.8, 1.83]))[0]
    vt = J.joint(S, C, d, S.q, bh, -2.05, np.log([4.8, 1.83]))[0]
    print('  at true BH: joint lnL at true density minus at fitted density %.2f' % (vt - vf), flush=True)
    al, y, o = -2.05, np.log([4.8, 1.83]), []
    for f in (0, 0.25, 0.5, 0.75, 1):
        o.append(J.joint(S, C, d, Q + f * (S.q - Q), bh, -2.05, np.log([4.8, 1.83]))[0] - vf)
    print('  along the line fitted -> true:', np.round(o, 2), flush=True)
    b = []
    for mu in MU:
        v, al, y = J.joint(S, C, d, S.q, mu, al, y)
        b.append(v - vf)
    print(
        '  true density, all masses, same zero:',
        np.round(b, 2),
        '\n  fitted densities, same zero:         ',
        np.round(np.array(R['joint']['prof']) - R['joint']['prof'][i], 2),
        flush=True,
    )
