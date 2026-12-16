"""Compatibility shims for external reference codes.

LIMEPY (Gieles & Zocchi 2015; github.com/mgieles/limepy) calls
scipy.integrate.ode.set_integrator(..., nsteps=1e6, ...). Recent SciPy requires an integer
nsteps, so LIMEPY fails with "'float' object cannot be interpreted as an integer".
With SciPy 1.18, the dopri5 runner also passes an extra trailing argument to the solout hook.
`limepy_model` applies minimal runtime patches for both (nsteps cast to int, extra solout
argument dropped) instead of editing the installed package.
"""
import scipy.integrate as _si

_PATCHED = False


def _patch():
    """Apply both SciPy fixes once (see the module docstring)."""
    global _PATCHED
    if _PATCHED:
        return
    orig = _si.ode.set_integrator

    def set_integrator(self, name, **params):
        if "nsteps" in params:
            params["nsteps"] = int(params["nsteps"])
        return orig(self, name, **params)

    _si.ode.set_integrator = set_integrator

    # SciPy >= 1.18: the dopri5/dop853 runner calls _solout(x, y, flag) with an extra trailing
    # bool, but the Python-side wrapper still has the old (x, y) signature. Accept and drop it.
    from scipy.integrate import _ode
    for cls in (_ode.dopri5, _ode.dop853):
        orig_solout = cls.__dict__.get("_solout", _ode.dopri5._solout)

        def _solout(self, x, y, *extra, _orig=orig_solout):
            return _orig(self, x, y)

        cls._solout = _solout
    _PATCHED = True


def limepy_model(*args, **kwargs):
    """limepy.limepy(*args, **kwargs) with the SciPy compatibility patch applied."""
    _patch()
    from limepy import limepy
    return limepy(*args, **kwargs)
