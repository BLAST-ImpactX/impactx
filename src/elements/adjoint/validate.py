#!/usr/bin/env python3
"""Numerical validation of the symbolic VJPs.

Cross-checks each element's symbolic vector-Jacobian product against a central
finite-difference of the same symbolic forward map, on a handful of random
states and random output-cotangents. This catches algebra mistakes in the
hand-derived ``forward_maps.py`` derivative logic before any C++ is generated.

(A second, complementary check — the symbolic forward map vs. the *compiled* C++
``operator()`` — lives in the Python test suite, where the built extension is
importable; it catches drift between the C++ pusher and this symbolic mirror.)
"""

from __future__ import annotations

import numpy as np
import sympy as sp
from forward_maps import NSLICE, PHASE, ElementMap


# numpy implementations of the focusing special functions, for lambdify
def _ncosc(z):
    return np.cos(np.sqrt(z)) if z >= 0 else np.cosh(np.sqrt(-z))


def _nsinc(z):
    if z >= 0:
        w = np.sqrt(z)
        return 1.0 if w == 0.0 else np.sin(w) / w
    w = np.sqrt(-z)
    return np.sinh(w) / w


def _ndsinc(z):
    if abs(z) < 1e-6:
        return -1.0 / 6.0 + z / 60.0
    return (_ncosc(z) - _nsinc(z)) / (2.0 * z)


_LAMBDIFY_MODULES = [
    {"quad_cosc": _ncosc, "quad_sinc": _nsinc, "quad_dsinc": _ndsinc},
    "numpy",
]


# representative numeric values for the constant/param symbols (self-consistent so
# that radicands like ExactDrift's pz stay positive for small phase-space values)
_BETA = 0.99
_GAMMA = 7.0888
_DEFAULTS = {
    "betgam2": (_BETA * _GAMMA) ** 2,
    "beta": _BETA,
    "gamma": _GAMMA,
    "const1": 1.0 / (2.0 * _BETA**3 * _GAMMA**2),
    "ibeta": 1.0 / _BETA,
    "ibet": 1.0 / _BETA,
    "ibetagam2": 1.0 / (_BETA * _GAMMA) ** 2,
    "ds": 0.25,
    "k": 1.7,
    "rc": 2.0,
    # ConstF focusing frequencies: kx > 0 (focus), ky < 0 (defocus), kt >= 0
    # exercise both the cos/sin and cosh/sinh branches of the entire functions
    "kx": 0.7,
    "ky": -0.5,
    "kt": 0.4,
    # ChrQuad unit conversion d(g)/d(k): 1 for the native 1/m^2 convention (m_unit == 0)
    "dgdk": 1.0,
}


def _const_value(name: str) -> float:
    if name in _DEFAULTS:
        return _DEFAULTS[name]
    raise KeyError(f"validate.py: no default numeric value for symbol '{name}'")


def validate_element(
    el: ElementMap,
    *,
    n_trials: int = 8,
    eps: float = 1e-6,
    rtol: float = 1e-6,
    seed: int = 20260621,
) -> float:
    """Return the max relative error of the symbolic VJP vs. finite differences."""
    rng = np.random.default_rng(seed)
    fwd = el.forward()
    out_order = ["x", "y", "t", "px", "py", "pt"]
    out_exprs = [fwd[k] for k in out_order]

    g_out = sp.symbols("gx_out gy_out gt_out gpx_out gpy_out gpt_out", real=True)
    param_syms = [s for _, s in el.params]

    # symbolic VJPs
    g_in = [
        sum(g_out[j] * sp.diff(out_exprs[j], PHASE[i]) for j in range(6))
        for i in range(6)
    ]
    g_par = [
        sum(g_out[j] * sp.diff(out_exprs[j], p) for j in range(6)) for p in param_syms
    ]

    # numeric substitution context
    const_subs = {s: _const_value(s.name) for s in el.const_syms}
    const_subs[NSLICE] = 1
    param_vals = {s: _const_value(name) for name, s in el.params}

    all_syms = list(PHASE) + list(g_out) + param_syms + el.const_syms + [NSLICE]
    fwd_fns = [sp.lambdify(all_syms, e, modules=_LAMBDIFY_MODULES) for e in out_exprs]
    gin_fns = [sp.lambdify(all_syms, e, modules=_LAMBDIFY_MODULES) for e in g_in]
    gpar_fns = [sp.lambdify(all_syms, e, modules=_LAMBDIFY_MODULES) for e in g_par]

    fixed = {**const_subs, **param_vals}

    def args(state: dict, gvec, params: dict):
        out = []
        for s in all_syms:
            if s in PHASE:
                out.append(state[s])
            elif s in g_out:
                out.append(gvec[g_out.index(s)])
            elif s in params:
                out.append(params[s])
            else:
                out.append(float(fixed[s]))
        return tuple(out)

    max_err = 0.0
    for _ in range(n_trials):
        state = {PHASE[i]: rng.normal(0, 1e-3 if i < 3 else 1e-4) for i in range(6)}
        gvec = rng.normal(size=6)

        a = args(state, gvec, param_vals)
        gin_sym = np.array([f(*a) for f in gin_fns], dtype=float)
        gpar_sym = np.array([f(*a) for f in gpar_fns], dtype=float)

        # finite-difference VJP w.r.t. inputs
        gin_fd = np.zeros(6)
        for i in range(6):
            sp_p = dict(state)
            sp_p[PHASE[i]] = state[PHASE[i]] + eps
            sp_m = dict(state)
            sp_m[PHASE[i]] = state[PHASE[i]] - eps
            for j in range(6):
                d = (
                    fwd_fns[j](*args(sp_p, gvec, param_vals))
                    - fwd_fns[j](*args(sp_m, gvec, param_vals))
                ) / (2 * eps)
                gin_fd[i] += gvec[j] * d

        # finite-difference VJP w.r.t. params
        gpar_fd = np.zeros(len(param_syms))
        for ip, p in enumerate(param_syms):
            pv_p = dict(param_vals)
            pv_p[p] = param_vals[p] + eps
            pv_m = dict(param_vals)
            pv_m[p] = param_vals[p] - eps
            for j in range(6):
                d = (
                    fwd_fns[j](*args(state, gvec, pv_p))
                    - fwd_fns[j](*args(state, gvec, pv_m))
                ) / (2 * eps)
                gpar_fd[ip] += gvec[j] * d

        def relerr(a_, b_):
            return np.max(np.abs(a_ - b_) / (np.abs(b_) + 1e-9)) if len(b_) else 0.0

        max_err = max(max_err, relerr(gin_sym, gin_fd), relerr(gpar_sym, gpar_fd))

    return max_err


def validate_identities(families, *, rtol: float = 1e-12) -> bool:
    """Check each function-family identity numerically, both sides at many arguments.

    The arguments cover focusing (z > 0), defocusing (z < 0) and the series region
    around z = 0 of the numpy implementations above.
    """
    z = sp.Symbol("z", real=True)
    args = [-30.0, -2.5, -0.3, -1e-4, -1e-9, 0.0, 1e-9, 1e-4, 0.3, 2.5, 30.0]
    ok = True
    for family in families:
        at_z = {f: f(z) for f in family.members}
        for identity in family.identities:
            for f, rewrite in identity.rewrite.items():
                lhs = sp.lambdify([z], f(identity.scale * z), modules=_LAMBDIFY_MODULES)
                rhs = sp.lambdify([z], rewrite(at_z), modules=_LAMBDIFY_MODULES)
                err = max(abs(lhs(v) - rhs(v)) / max(abs(lhs(v)), 1.0) for v in args)
                good = err < rtol
                ok = ok and good
                status = "OK " if good else "FAIL"
                print(
                    f"  [{status}] {f.__name__}({identity.scale}z) identity: "
                    f"max rel error {err:.3e}"
                )
    return ok


def validate_all(elements, *, rtol: float = 1e-5) -> bool:
    from forward_maps import FUNCTION_FAMILIES

    ok = validate_identities(FUNCTION_FAMILIES)
    for el in elements:
        err = validate_element(el)
        status = "OK " if err < rtol else "FAIL"
        print(f"  [{status}] {el.name:14s} max rel VJP error vs finite-diff: {err:.3e}")
        ok = ok and (err < rtol)
    return ok


if __name__ == "__main__":
    import sys

    from forward_maps import ALL_ELEMENTS

    sys.exit(0 if validate_all(ALL_ELEMENTS) else 1)
