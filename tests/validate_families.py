"""Phase 2 validation: model families, rotation, sampling.

Run:  .venv/Scripts/python tests/validate_families.py
Figures -> figures/families/, results -> figures/families/results.txt.
Units: G = 1, sigma = 1 (lowered isothermal), lengths in King radii r0 unless stated.
Binney's Figs 3.9/3.10 use b = sigma/sqrt(G rho0) = sqrt(4 pi/9) r0 = 1.1816 r0.
"""

import os
import sys
import time
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from gcdf.potential import SphericalPotential, plummer
from gcdf.df import (
    DF,
    DF_OM,
    f1_lowered_isothermal,
    h_isotropic,
    h_michie,
    h_beta_of_E,
    h_cuddeford_louis,
    alpha_step,
    h_circularity,
    amplitude_profile,
)
from gcdf.moments import moments
from gcdf.project import project
from gcdf import inversion
from gcdf.selfconsistent import solve_mode2, solve_mode2_bh, anisotropy_diagnostics
from gcdf.rotation import RotatingDF, R_tanh, mean_vphi, streaming_table, project_rotation
from gcdf.sample import sample

FIG = os.path.join(ROOT, "figures", "families")
os.makedirs(FIG, exist_ok=True)
RESULTS = []
B_OVER_R0 = np.sqrt(4 * np.pi / 9)


def check(name, err, tol):
    """Record one test and print PASS or FAIL: it passes if err is finite and within tol."""
    ok = bool(np.isfinite(err) and err < tol)
    RESULTS.append((name, err, tol, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name:66s} err = {err:.2e} (tol {tol:.0e})", flush=True)


def info(msg):
    RESULTS.append((msg, np.nan, np.nan, None))
    print("INFO  " + msg, flush=True)


f1K = f1_lowered_isothermal(1)

# ---------------------------------------------------------------- F0 radial periods (isochrone, analytic)
phiI = lambda r: -1 / (1 + np.sqrt(1 + r * r))
mI = lambda r: r**3 / (np.sqrt(1 + r * r) * (1 + np.sqrt(1 + r * r)) ** 2)
potI = SphericalPotential.from_functions(phiI, mI, 1e-6, 1e6, 6000)
EI = np.linspace(-0.45, -0.02, 12)
cI = np.array([0.01, 0.3, 0.7, 0.99])
TT = potI.Tr_vec(EI[:, None], cI[None, :] * potI.Lc_of_E(EI)[:, None])
check(
    "F0 isochrone: T_r(E,L) = 2 pi/(-2E)^1.5 (vectorised)",
    float(np.max(np.abs(TT / (2 * np.pi / (-2 * EI[:, None]) ** 1.5) - 1))),
    1e-6,
)


def jeans_residual(m, n=300):
    """Spherical Jeans equation d(rho s_r^2)/dln r + 2 beta rho s_r^2 = -rho M / r: relative residual."""
    r = np.geomspace(m.r0 * 0.05, m.r_t * 0.9, n)
    mo = m.moments(r)
    P = mo["rho_sr2"]
    lhs = np.gradient(P, np.log(r)) + 2 * mo["beta"] * P
    res = np.abs(lhs / (-mo["rho"] * m.pot.mass(r) / r) - 1)[5:-5]
    return float(res.max()), float(np.median(res))


# ---------------------------------------------------------------- F1 King concentrations
for W0, c_ref in [(3, 0.67), (5, 1.03), (7, 1.53), (9, 2.12)]:
    m = solve_mode2(f1K, h_isotropic(), W0)
    check(
        f"F1 King W0={W0}: c = log10(rt/r0) vs King (1966) {c_ref}",
        abs(np.log10(m.r_t / m.r0) / c_ref - 1),
        1.5e-2,
    )

# ---------------------------------------------------------------- F2/F3 Michie (Binney Figs 3.9, 3.10)
fig, ax = plt.subplots(2, 1, figsize=(6, 6), sharex=True)
for W0, ra_b, rt_ref, B_ref in [(3, 3, 4.2, 0.07), (5, 5, 10, 0.14), (7, 11, 35, 0.20), (9, 21, 350, 0.80)]:
    m = solve_mode2(f1K, h_michie(ra_b * B_OVER_R0), W0)
    rt_b = m.r_t / B_OVER_R0
    d = anisotropy_diagnostics(m)
    r = d["moments"]["r"] / B_OVER_R0
    ax[0].semilogx(r, d["moments"]["beta"], label=rf"$W_0={W0}$, $r_a={ra_b}\,b$")
    ax[1].semilogx(r, np.log10(d["moments"]["rho"] / m.rho0))
    if W0 < 9:
        check(
            f"F2 Michie W0={W0}, ra={ra_b}b: r_t/b vs Fig 3.9 read-off {rt_ref}", abs(rt_b / rt_ref - 1), 0.15
        )
        check(
            f"F2 Michie W0={W0}, ra={ra_b}b: max B vs Fig 3.9 read-off {B_ref}",
            abs(d["beta_max"] / B_ref - 1),
            0.25,
        )
    else:
        # near-critical model: r_t is extremely sensitive to ra here (see F3, F13)
        info(
            f"F2 Michie W0=9, ra=21b: r_t/b = {rt_b:.4g} (Fig 3.9 ~{rt_ref}), max B = {d['beta_max']:.2f} (Fig ~{B_ref}) -- near-critical; see F13 (matches LIMEPY)"
        )
ax[0].set_ylabel(r"anisotropy $\beta(r)$  (> 0 radial)")
ax[0].legend(fontsize=8)
ax[1].set_ylabel(r"density $\log_{10}\,\rho/\rho_0$")
ax[1].set_xlabel("radius in space $r/b$ ($b=\\sigma/\\sqrt{G\\rho_0}$)")
ax[1].set_ylim(-12, 0.3)
ax[0].set_title("Michie models (cf. Binney Fig. 3.9)")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "michie_fig3.9.png"), dpi=130)
plt.close(fig)

for ra_b, expect in [
    (15, "truncated ~30b"),
    (5.5, "truncated ~1200b"),
    (5, "untruncated"),
    (4.1, "-"),
    (4.0, "-"),
]:
    m = solve_mode2(f1K, h_michie(ra_b * B_OVER_R0), 7, x_max=11.0)
    info(
        f"F3 Michie W0=7, ra={ra_b}b: truncated={m.truncated}, r_t/b = {m.r_t / B_OVER_R0:.4g} (Fig 3.10: {expect})"
    )

# ---------------------------------------------------------------- F4 Osipkov-Merritt
rhoP, phiP, mP = plummer()
potP = SphericalPotential.from_functions(phiP, mP, rmin=1e-6, rmax=1e6, n=6000)
r = np.geomspace(0.05, 20, 20)
for ra in [0.75, 2.0]:
    mo = moments(DF_OM(inversion.eddington_om(rhoP, potP, ra), ra), potP, r)
    check(
        f"F4 Osipkov-Merritt Plummer ra={ra}: beta = r^2/(r^2+ra^2)",
        float(np.max(np.abs(mo["beta"] - r**2 / (r**2 + ra**2)))),
        2e-3,
    )
    check(
        f"F4 Osipkov-Merritt Plummer ra={ra}: rho recovered",
        float(np.max(np.abs(mo["rho"] / rhoP(r) - 1))),
        5e-3,
    )

# ---------------------------------------------------------------- F5 naive beta(E): the cusp
fiso = inversion.eddington(rhoP, potP)
r_small = np.geomspace(1e-6, 1.0, 40)
fig, ax = plt.subplots(figsize=(5.5, 4))
for bout in [0.1, 0.25, 0.4]:
    # beta = bout for loosely bound stars (eps -> 0), -> 0 for the most bound (eps -> 1)
    bfn = lambda eps, b=bout: b * np.clip(1 - eps, 0, 1) ** 2
    mo = moments(DF(fiso, h_beta_of_E(bfn)), potP, r_small, neta=128)
    slope = np.gradient(np.log(mo["rho"]), np.log(r_small))
    ax.semilogx(r_small, slope, label=fr"$\beta_{{\rm out}}={bout}$: limit for $r\to 0$ is ${-2*bout:.1f}$")
    info(
        f"F5 naive beta(E), beta_out={bout}: dln rho/dln r at r=1e-6 = {slope[0]:+.3f}, at 1e-3 = {slope[np.argmin(abs(r_small-1e-3))]:+.3f} (theory -> {-2*bout:+.2f}); beta(1e-3) = {mo['beta'][np.argmin(abs(r_small-1e-3))]:.3f}"
    )
    # The asymptotic slope -2 beta_max is approached only logarithmically slowly (beta_max is
    # reached at weakly populated energies), so test the qualitative failure instead:
    # no flat core (slope keeps steepening inward) and non-zero central anisotropy.
    i3 = np.argmin(abs(r_small - 1e-3))
    check(
        f"F5 naive beta(E) beta_out={bout}: cusp (slope(1e-6) < slope(1e-3) < 0)",
        float(max(slope[0] - slope[i3], slope[i3]) + 1e-3 > 0),
        0.5,
    )
    check(
        f"F5 naive beta(E) beta_out={bout}: beta(r=1e-3) > 0 (no central isotropy)",
        float(mo['beta'][i3] <= 0.005),
        0.5,
    )
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel(r"radius $r/b$ ($b$: Plummer scale radius)")
ax.set_ylabel(r"density slope $d\ln\rho/d\ln r$")
ax.set_title(r"$f=L^{-2\beta(E)}f_1(E)$ has no flat core (slope 0)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "naive_betaE_cusp.png"), dpi=130)
plt.close(fig)

# ---------------------------------------------------------------- F6 beta(E)-Cuddeford-Louis, Mode I
for ain, aout, es in [(0.0, 0.6, 0.2), (0.0, -0.6, 0.2), (0.3, -0.3, 0.2)]:
    h = h_cuddeford_louis(1.0, alpha_step(ain, aout, es))
    f1 = inversion.volterra(rhoP, potP, h)
    mo = moments(DF(f1, h), potP, r)
    neg = float(np.min(f1.values[f1.eps > 1e-4]))
    check(
        f"F6 beta(E)-CL Mode I Plummer a_in={ain},a_out={aout}: rho recovered",
        float(np.max(np.abs(mo["rho"] / rhoP(r) - 1))),
        1e-2,
    )
    info(
        f"F6   beta(r=0.05,1,20) = {mo['beta'][0]:+.3f}, {np.interp(0, np.log(r), mo['beta']):+.3f}, {mo['beta'][-1]:+.3f}; min f1 (eps>1e-4) = {neg:.2e}"
    )

# ---------------------------------------------------------------- F7 gallery of Mode II families at W0 = 7
W0 = 7
families = {
    "King (isotropic)": dict(h=h_isotropic()),
    "Michie ra=15 r0": dict(h=h_michie(15.0)),
    "b(E)-CL radial": dict(h=h_cuddeford_louis(3.0, alpha_step(0.0, 0.6, 1.0))),
    "b(E)-CL radial->tangential": dict(h=h_cuddeford_louis(3.0, alpha_step(0.6, -0.6, 0.3, p=2))),
    "b(E)-CL tangential": dict(h=h_cuddeford_louis(3.0, alpha_step(0.0, -0.5, 1.0))),
    "h(c) A0=+0.3": dict(h_builder=lambda pot: h_circularity(amplitude_profile(0.3, W0, 1.0), pot)),
    "h(c) A0=-0.12": dict(h_builder=lambda pot: h_circularity(amplitude_profile(-0.12, W0, 1.0), pot)),
}
legend_names = {  # the dictionary keys above are kept, because the test names in results.txt use them
    "King (isotropic)": "King (isotropic)",
    "Michie ra=15 r0": r"Michie, $r_a = 15\,r_0$ (radial)",
    "b(E)-CL radial": r"Cuddeford–Louis $\alpha(E)$, radial outside",
    "b(E)-CL radial->tangential": r"Cuddeford–Louis $\alpha(E)$, radial then tangential",
    "b(E)-CL tangential": r"Cuddeford–Louis $\alpha(E)$, tangential outside",
    "h(c) A0=+0.3": r"circularity $1+h(c)$, radial",
    "h(c) A0=-0.12": r"circularity $1+h(c)$, tangential",
}
fig, ax = plt.subplots(2, 2, figsize=(10, 7.8))
summary = []
models = {}
for name, kw in families.items():
    t = time.time()
    m = solve_mode2(f1K, kw.get("h"), W0, h_builder=kw.get("h_builder"))
    d = anisotropy_diagnostics(m)
    models[name] = m
    mo = d["moments"]
    rr = mo["r"]
    R = np.geomspace(0.05, m.r_t * 0.9, 50)
    p = project(rr, mo["rho"], mo["rho_sr2"], mo["beta"], R)
    rh = m.r_half
    ax[0, 0].loglog(rr / rh, mo["rho"] / m.rho0, label=legend_names[name])
    ax[0, 1].semilogx(rr / rh, mo["beta"])
    ax[1, 0].semilogx(R / rh, p["sig_los"] / p["sig_los"][0])
    ax[1, 1].semilogx(R / rh, p["sig_pmT"] / p["sig_pmR"])
    summary.append(
        (
            name,
            m.r_t,
            rh,
            d["beta_centre"],
            d["beta_rh"],
            d["beta_max"],
            d["beta_min"],
            d["xi_2Kr_over_Kt"],
            d["f_min"],
            time.time() - t,
        )
    )
    check(f"F7 {name}: central isotropy |beta(r->0)|", abs(d["beta_centre"]), 1e-2)
    check(f"F7 {name}: positivity (min f >= 0)", max(-d["f_min"], 0.0) + 1e-16, 1e-12)
    jmax, jmed = jeans_residual(m)
    check(f"F12 {name}: Jeans equation, median rel. residual", jmed, 3e-3)
    check(f"F12 {name}: Jeans equation, max rel. residual", jmax, 3e-2)
ax[0, 0].set(ylabel=r"density $\rho/\rho(0)$", ylim=(1e-8, 2), title="Density")
ax[0, 0].legend(fontsize=7)
ax[0, 1].set(ylabel=r"$\beta(r)$   (> 0 radial, < 0 tangential)", title="Anisotropy in space")
ax[0, 1].axhline(0, color="k", lw=0.5)
ax[1, 0].set(ylabel=r"$\sigma_{\rm los}(R)/\sigma_{\rm los}(0)$", title="Line-of-sight dispersion")
ax[1, 1].set(ylabel=r"$\sigma_T/\sigma_R$ of proper motions   (> 1 tangential)", title="Anisotropy on the sky")
ax[1, 1].axhline(1, color="k", lw=0.5)
for a in ax[0]:
    a.set_xlabel(r"radius in space $r/r_h$")
for a in ax[1]:
    a.set_xlabel(r"projected radius $R/r_h$")
fig.suptitle(r"Non-rotating model families with the King energy function, $W_0=7$")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "gallery_W0_7.png"), dpi=130)
plt.close(fig)
with open(os.path.join(FIG, "gallery_summary.txt"), "w") as fh:
    fh.write("family\tr_t/r0\tr_h/r0\tbeta_c\tbeta_rh\tbeta_max\tbeta_min\txi=2Kr/Kt\tf_min\ttime_s\n")
    for row in summary:
        fh.write("\t".join([row[0]] + [f"{v:.4g}" for v in row[1:]]) + "\n")
for row in summary:
    info(
        f"F7 {row[0]:28s} r_t={row[1]:.3g} r_h={row[2]:.3g} beta(rh)={row[4]:+.2f} beta in [{row[6]:+.2f},{row[5]:+.2f}] xi={row[7]:.2f} ({row[9]:.0f}s)"
    )

hc = models["h(c) A0=+0.3"]
info(f"F8 h(c) A0=+0.3: potential iterations r_t = {np.round(hc.iterations, 4).tolist()}")
check(
    "F8 h(c): structure nearly unchanged vs isotropic King (r_t)",
    abs(hc.r_t / models['King (isotropic)'].r_t - 1),
    0.05,
)

# ---------------------------------------------------------------- F9 rotation
fe = DF(fiso, h_isotropic())
for mode, kappa, R, L0 in [
    ("direction", 0.6, R_tanh(0.3), 1.0),
    ("direction", 1.0, R_tanh(np.inf), 1.0),
    ("Lz", 0.8, np.tanh, 0.3),
    ("Lz", 1.0, np.tanh, 0.05),
]:
    rdf = RotatingDF(fe, kappa, R, mode=mode, L0=L0)
    ri, th = 0.8, 1.0
    mv = mean_vphi(rdf, potP, np.array([ri]), np.array([th]))[0]
    phi = float(potP.phi(ri))
    vmax = np.sqrt(-2 * phi)
    v = np.linspace(0, vmax, 300)[1:]
    eta = np.linspace(0, np.pi, 200)
    ps = np.linspace(0, 2 * np.pi, 200, endpoint=False)
    V, ET, PS = np.meshgrid(v, eta, ps, indexing="ij")
    E = 0.5 * V**2 + phi
    L = ri * V * np.sin(ET)
    vph = V * np.sin(ET) * np.sin(PS)
    f = rdf(E, L, ri * np.sin(th) * vph)
    w = V**2 * np.sin(ET)
    num = np.trapezoid(np.trapezoid(np.sum(w * f * vph, 2), eta, axis=1), v)
    den = np.trapezoid(np.trapezoid(np.sum(w * f, 2), eta, axis=1), v)
    check(
        f"F9 rotation mode={mode}, kappa={kappa}: <v_phi> vs brute-force 3D", abs(mv / (num / den) - 1), 2e-3
    )

# rotation figure: King W0=7, both modes, edge-on / 45 deg / face-on
mK = models["King (isotropic)"]
rg = np.geomspace(mK.r[1], mK.r_t * 0.999, 200)
mo = mK.moments(rg)
xs = np.linspace(-mK.r_t * 0.6, mK.r_t * 0.6, 81)
fig, ax = plt.subplots(2, 2, figsize=(10, 7))
for row, (mode, R, L0, lab) in enumerate(
    [
        ("Lz", np.tanh, 1.0, r"$\tanh(L_z/L_0)$, $L_0=\sigma r_0$"),
        ("direction", R_tanh(0.3), 1.0, r"$\tanh(L_z/0.3L)$ (direction)"),
    ]
):
    rdf = RotatingDF(mK.df, 0.5, R, mode=mode, L0=L0)
    tab = streaming_table(rdf, mK.pot, rg)
    for inc in [90, 45, 0]:
        S, vx, vy, vlos = project_rotation(tab, rg, mo["rho"], xs, np.zeros_like(xs), np.radians(inc))
        ax[row, 0].plot(xs / mK.r_half, vlos, label=f"i = {inc} deg")
        S, vx, vy, vlos = project_rotation(tab, rg, mo["rho"], np.zeros_like(xs), xs, np.radians(inc))
        ax[row, 1].plot(xs / mK.r_half, vx, label=f"i = {inc} deg")
    ax[row, 0].set_ylabel(r"line of sight $\langle v_{\rm los}\rangle/\sigma$" + "\n" + lab)
    ax[row, 1].set_ylabel(r"plane of the sky $\langle v_x\rangle/\sigma$")
for a in ax.ravel():
    a.legend(fontsize=8)
    a.axhline(0, color="k", lw=0.5)
ax[1, 0].set_xlabel("position along the major axis $x/r_h$")
ax[1, 1].set_xlabel("position along the rotation axis on the sky $y/r_h$")
fig.suptitle(
    r"Mean rotation of a King model ($W_0=7$, $\kappa=0.5$, inclination $i$): rotation set by $L_z$ (top) or"
    "\n" r"only by the direction of $L$ (bottom; jumps at the centre)"
)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "rotation_king.png"), dpi=130)
plt.close(fig)

# ---------------------------------------------------------------- F10 sampler vs moments (mass-weighted bins)
mM = models["b(E)-CL radial"]
N = 300000
smp = sample(mM.df, mM.pot, N, mM.r_t * 0.999, seed=2)
rr = np.sqrt(smp["x"] ** 2 + smp["y"] ** 2 + smp["z"] ** 2)
vr = (smp["x"] * smp["vx"] + smp["y"] * smp["vy"] + smp["z"] * smp["vz"]) / rr
v2 = smp["vx"] ** 2 + smp["vy"] ** 2 + smp["vz"] ** 2
edges = np.quantile(rr, np.linspace(0, 1, 11))
rg = np.geomspace(edges[0], edges[-1], 400)
mo = mM.moments(rg)
worst_s, worst_b = 0, 0
for i in range(10):
    k = (rr >= edges[i]) & (rr < edges[i + 1])
    sel = (rg >= edges[i]) & (rg < edges[i + 1])
    wgt = rg[sel] ** 3 * mo["rho"][sel]
    s_mod = np.sum(wgt * mo["sigma_r2"][sel]) / np.sum(wgt)
    t_mod = np.sum(wgt * mo["sigma_t2"][sel]) / np.sum(wgt)
    s_smp = np.mean(vr[k] ** 2)
    t_smp = np.mean(v2[k] - vr[k] ** 2)
    worst_s = max(worst_s, abs(s_smp / s_mod - 1))
    worst_b = max(worst_b, abs((1 - t_smp / (2 * s_smp)) - (1 - t_mod / (2 * s_mod))))
check("F10 sampler: sigma_r^2 per mass-weighted radial decile vs moments", worst_s, 0.03)
check("F10 sampler: beta per radial decile vs moments (abs)", worst_b, 0.03)

# LOSVD figure from samples: radial vs tangential families at three projected radii
fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
for name in ["King (isotropic)", "b(E)-CL radial", "b(E)-CL tangential"]:
    m = models[name]
    s = sample(m.df, m.pot, 300000, m.r_t * 0.999, seed=3)
    R = np.hypot(s["x"], s["y"]) / m.r_half
    for j, (lo, hi) in enumerate([(0, 0.5), (1, 2), (3, 6)]):
        k = (R >= lo) & (R < hi)
        vz = s["vz"][k] / np.std(s["vz"][k])
        kurt = np.mean(vz**4) - 3
        ax[j].hist(
            vz, bins=np.linspace(-4, 4, 61), density=True, histtype="step", label=f"{name} (excess kurtosis {kurt:+.2f})"
        )
        ax[j].set_title(f"${lo} < R/r_h < {hi}$")
for a in ax:
    a.set_yscale("log")
    a.set_ylim(1e-4, 1)
    a.set_xlabel(r"line-of-sight velocity $v_{\rm los}/\sigma_{\rm los}$")
    a.legend(fontsize=6)
fig.suptitle(r"Line-of-sight velocity distributions of models with different anisotropy ($W_0=7$), same width")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "losvd_shapes.png"), dpi=130)
plt.close(fig)

# ---------------------------------------------------------------- F11 dark matter in Mode II
Mdm, adm = 20.0, 30.0  # Plummer halo, mass comparable to the cluster, scale ~ r_t
rho_dm = lambda r: 3 * Mdm / (4 * np.pi * adm**3) * (1 + (r / adm) ** 2) ** -2.5
mDM = solve_mode2(f1K, h_isotropic(), 7, rho_extra=rho_dm)
mdm_end = Mdm * mDM.r[-1] ** 3 / (mDM.r[-1] ** 2 + adm**2) ** 1.5
check(
    "F11 DM: total mass at grid end = M_* + M_DM(<r)",
    abs(mDM.mass[-1] / (mDM.mass_star[-1] + mdm_end) - 1),
    1e-2,
)
info(
    f"F11 King W0=7 + Plummer DM halo (M={Mdm}, a={adm}): r_t {models['King (isotropic)'].r_t:.3g} -> {mDM.r_t:.3g}, M* {models['King (isotropic)'].mass_star[-1]:.3g} -> {mDM.mass_star[-1]:.3g}"
)

# ---------------------------------------------------------------- F13 Michie/King vs LIMEPY
# External cross-check (Gieles & Zocchi 2015, github.com/mgieles/limepy, via gcdf.compat).
# Same units: r0 = sqrt(9 sigma^2/(4 pi G rho0)) = 1, r_a in r0.
try:
    from gcdf.compat import limepy_model
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for W0, ra in [(7, 1e8), (7, 10.0), (7, 5.5), (9, 25.0)]:
            lp = limepy_model(W0, 1, ra=ra)
            ours = solve_mode2(f1K, h_isotropic() if ra > 1e7 else h_michie(ra), W0, x_max=14.0)
            check(
                f"F13 W0={W0}, ra={ra:g} r0: r_t ours vs LIMEPY ({float(lp.rt):.4g})",
                abs(ours.r_t / float(lp.rt) - 1),
                1e-3,
            )
            # compare at LIMEPY's own grid nodes (its grid is coarse, ~100 points)
            sel = (lp.r > 0.05) & (lp.r < 0.5 * float(lp.rt))
            r = lp.r[sel]
            mo = ours.moments(r)
            rho_lp = lp.rho[sel] / lp.rho[0]
            check(
                f"F13 W0={W0}, ra={ra:g} r0: rho/rho0 ours vs LIMEPY",
                float(np.max(np.abs(mo["rho"] / ours.rho0 / rho_lp - 1))),
                1e-3,
            )
            if ra < 1e7:
                b_lp = lp.beta[sel]
                check(
                    f"F13 W0={W0}, ra={ra:g} r0: beta(r) ours vs LIMEPY",
                    float(np.max(np.abs(mo["beta"] - b_lp))),
                    1e-2,
                )

        def _bisect(trunc, W0, lo, hi, n=12):
            """Critical anisotropy radius between lo and hi: trunc(W0, ra) is True where the model is truncated."""
            for _ in range(n):
                mid = np.sqrt(lo * hi)
                lo, hi = (lo, mid) if trunc(W0, mid) else (mid, hi)
            return np.sqrt(lo * hi)

        rc_lp = _bisect(lambda W, a: float(limepy_model(W, 1, ra=a).rt) < 1e8, 7, 3.0, 8.0)
        rc_us = _bisect(
            lambda W, a: bool(solve_mode2(f1K, h_michie(a), W, x_max=14.0).truncated), 7, 3.0, 8.0
        )
        check(
            f"F13 W0=7 critical r_a: ours {rc_us:.4f} vs LIMEPY {rc_lp:.4f} r0 (= {rc_lp / B_OVER_R0:.3f} b)",
            abs(rc_us / rc_lp - 1),
            2e-3,
        )
except ImportError:
    info("F13 skipped: limepy not installed (pip install git+https://github.com/mgieles/limepy)")


# ---------------------------------------------------------------- F14 central black hole
# psi = psi_* + M_bh/r, f1 -> Bahcall-Wolf eps^(1/4) for eps > W0 (THEORY §11.3).
def jeans_bh(m, r_lo, n=400):
    """Relative residual of the Jeans equation in a model with a black hole: (maximum, median) from r_lo
    to 0.9 r_t, leaving out 5 points at each end where the derivative is less accurate.
    """
    r = np.geomspace(r_lo, m.r_t * 0.9, n)
    mo = m.moments(r)
    P = mo["rho_sr2"]
    lhs = np.gradient(P, np.log(r)) + 2 * mo["beta"] * P
    res = np.abs(lhs / (-mo["rho"] * m.pot.mass(r) / r) - 1)[5:-5]
    return float(res.max()), float(np.median(res))


kingW7 = solve_mode2(f1K, h_isotropic(), 7)
m_tiny = solve_mode2_bh(f1K, h_isotropic(), 7, 1e-6)
check("F14 BH: mu=1e-6 -> King limit (r_t)", abs(m_tiny.r_t / kingW7.r_t - 1), 1e-3)
bh_models = {0.0: kingW7}
for mu in [0.001, 0.003, 0.01]:
    t = time.time()
    m = solve_mode2_bh(f1K, h_isotropic(), 7, mu)
    bh_models[mu] = m
    check(f"F14 BH mu={mu}: fixed point M_bh/M_* = mu", abs(m.mu_bh / mu - 1), 1e-3)
    info(
        f"F14 BH mu={mu}: M_bh={m.M_bh:.4g}, r_infl={m.r_infl:.3g} r0, r_t={m.r_t:.4g} (King {kingW7.r_t:.4g}), r_h={m.r_half:.3g} ({time.time() - t:.0f}s)"
    )
m = bh_models[0.01]
ri = m.r_infl
r_in = np.geomspace(ri * 1e-5, ri * 1e-4, 5)
mo = m.moments(r_in)
gam = -np.gradient(np.log(mo["rho"]), np.log(r_in))
check(
    "F14 BH mu=0.01: Bahcall-Wolf slope -dln rho/dln r -> 7/4 at r ~ 1e-4.5 r_infl", abs(gam[2] - 1.75), 0.05
)
kep = mo["sigma_r2"][2] * r_in[2] / m.M_bh
check(
    "F14 BH mu=0.01: sigma_r^2 r/M_bh -> 1/(1+gamma) = 4/11 (isotropic Kepler cusp)",
    abs(kep / (4 / 11) - 1),
    0.05,
)
jmax, jmed = jeans_bh(m, ri * 1e-3)
check("F14 BH mu=0.01: Jeans equation incl. BH, median rel. residual", jmed, 3e-3)
check("F14 BH mu=0.01: Jeans equation incl. BH, max rel. residual", jmax, 3e-2)
# projected dispersion: rise inside r_infl, unchanged outside
R = np.geomspace(ri * 1e-3, 3 * ri, 30)
p_bh, p_0 = m.project(R), kingW7.project(R)
# The projected rise is strongly diluted by the core stars along the line of sight; we
# check that the boost grows monotonically inward and report its size.
boost = p_bh["sig_los"] / p_0["sig_los"]
# (inside 0.3 r_infl only: at fixed W0 the BH model is also slightly less concentrated outside,
# so the ratio dips just below 1 near r_infl; that is a structural, not a projection, effect)
inner = R < 0.3 * ri
check(
    "F14 BH mu=0.01: sigma_los boost grows monotonically inward (R < 0.3 r_infl)",
    max(0.0, float(np.max(np.diff(boost[inner])))) + 1e-16,
    1e-12,
)
for frac in [0.01, 0.1, 0.3, 1.0]:
    info(
        f"F14 BH mu=0.01: sigma_los(R={frac} r_infl) / no-BH = {np.interp(np.log(frac * ri), np.log(R), boost):.3f}"
    )
check(
    "F14 BH mu=0.01: sigma_los(3 r_infl) within 5% of no BH",
    abs(p_bh["sig_los"][-1] / p_0["sig_los"][-1] - 1),
    0.05,
)
sl = np.gradient(np.log(p_bh["sig_los"]), np.log(R))[2]
check("F14 BH mu=0.01: projected sigma_los ~ R^-1/2 deep inside r_infl", abs(sl + 0.5), 0.1)
# at fixed W0 the attainable mu is bounded (the BH's GM/r deepens the whole well; THEORY §11.3)
mus_hi = [solve_mode2(f1K, h_isotropic(), 9, M_bh=M) for M in (0.6, 0.8, 1.0)]
info(
    "F14 BH W0=9: mu at M_bh=0.6,0.8,1.0 = "
    + ", ".join(f"{mm.M_bh / mm.mass_star[-1]:.4f}" for mm in mus_hi)
    + " (saturates ~1.1%; W0=7: ~2.5%; W0=5: ~6%)"
)
# anisotropic families with a BH
for name in ["Michie ra=15 r0", "b(E)-CL radial->tangential", "h(c) A0=+0.3"]:
    kw = families[name]
    mb = solve_mode2_bh(f1K, kw.get("h"), 7, 0.01, h_builder=kw.get("h_builder"))
    d = anisotropy_diagnostics(mb)
    rb = np.geomspace(mb.r_infl * 1e-3, mb.r_infl * 1e-2, 3)
    check(
        f"F14 BH mu=0.01 + {name}: isotropic inside r_infl |beta|",
        float(np.max(np.abs(mb.moments(rb)["beta"]))),
        1e-2,
    )
    check(f"F14 BH mu=0.01 + {name}: positivity (min f >= 0)", max(-d["f_min"], 0.0) + 1e-16, 1e-12)
    jmax, jmed = jeans_bh(mb, mb.r_infl * 1e-3)
    check(f"F14 BH mu=0.01 + {name}: Jeans median rel. residual", jmed, 3e-3)
    info(
        f"F14 BH mu=0.01 + {name}: beta(rh)={d['beta_rh']:+.3f} (no BH {anisotropy_diagnostics(models[name])['beta_rh']:+.3f}), xi={d['xi_2Kr_over_Kt']:.2f}, Jeans max {jmax:.1e}"
    )
# sampler: stars inside r_infl = 2 M_bh by definition of r_infl
smp = sample(m.df, m.pot, 40000, r_max=m.r_t * 0.999, r_min=ri * 1e-4, seed=3)
rs = np.sqrt(smp["x"] ** 2 + smp["y"] ** 2 + smp["z"] ** 2)
n_in = np.sum(rs < ri)
n_exp = 40000 * 2 * m.M_bh / m.mass_star[-1]
check(
    f"F14 BH sampler: N(<r_infl) = {n_in} vs expected {n_exp:.0f} (Poisson-normalised error)",
    abs(n_in - n_exp) / np.sqrt(n_exp) / 4,
    1.0,
)
# figure
fig, ax = plt.subplots(2, 2, figsize=(10, 7.5))
for mu, mm in bh_models.items():
    rr = np.geomspace(1e-4, mm.r_t * 0.9, 200)
    mo = mm.moments(rr)
    RR = np.geomspace(1e-4, mm.r_t * 0.9, 60)
    pr = mm.project(RR)
    lab = "no BH" if mu == 0 else rf"$M_\bullet/M_*$ = {mu}"
    (l,) = ax[0, 0].loglog(rr, mo["rho"] / kingW7.rho0, label=lab)
    ax[0, 1].loglog(rr, np.sqrt(mo["sigma_r2"]), color=l.get_color())
    ax[1, 0].semilogx(RR, pr["sig_los"], color=l.get_color())
    ax[1, 1].loglog(RR, pr["Sigma"], color=l.get_color())
    if mu > 0:
        for a in ax.ravel():
            a.axvline(mm.r_infl, color=l.get_color(), ls=":", lw=0.8)
ax[0, 0].set(ylabel=r"density $\rho/\rho_0$ ($\rho_0$: centre without BH)", ylim=(1e-6, 1e5), title="Density in space")
ax[0, 0].legend(fontsize=8)
ax[0, 1].set(ylabel=r"$\sigma_r(r)/\sigma$", title="Radial dispersion in space")
ax[1, 0].set(ylabel=r"$\sigma_{\rm los}(R)/\sigma$", yscale="log", title="Line-of-sight dispersion (observable)")
ax[1, 1].set(ylabel=r"surface density $\Sigma(R)$ [$\sigma^2/(G r_0)$]", title="Projected density (observable)")
for a in ax[0]:
    a.set_xlabel(r"radius in space $r/r_0$")
for a in ax[1]:
    a.set_xlabel(r"projected radius $R/r_0$")
fig.suptitle(
    r"King model ($W_0=7$) with a central black hole and Bahcall–Wolf cusp."
    "\n"
    r"Dotted: influence radius, $M_*(<r)=2M_\bullet$. $\sigma$, $r_0$: King velocity scale and core radius",
    fontsize=11,
)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "black_hole.png"), dpi=130)
plt.close(fig)

with open(os.path.join(FIG, "results.txt"), "w", encoding="utf-8") as fh:
    for name, err, tol, ok in RESULTS:
        tag = "INFO" if ok is None else ("PASS" if ok else "FAIL")
        fh.write(f"{tag}\t{name}\t{err:.3e}\t{tol}\n")
print(f"\n{sum(1 for *_, ok in RESULTS if ok)} passed, {sum(1 for *_, ok in RESULTS if ok is False)} failed")
