#!/usr/bin/env python3
"""Numerical validation of the symbolic VJPs.

Cross-checks each element's symbolic vector-Jacobian product against a central
finite-difference of the same symbolic forward map, on a handful of random
states and random output-cotangents. This catches errors in the symbolic
differentiation (e.g. a derivative of a helper function in ``forward_maps.py``)
before any C++ is generated.

It does not compare the symbolic map with the *compiled* C++ push:
``test_forward_map_parity`` in ``tests/python/test_adjoint_generator.py`` does, and
the ``gradcheck`` tests in ``tests/python/test_adjoint.py`` compare the generated
VJPs with finite differences of the compiled push (see ``forward_maps.py``).
"""

from __future__ import annotations

import numpy as np
import sympy as sp
from forward_maps import (
    NAMED_CONSTANTS,
    NSLICE,
    PHASE,
    REFERENCE_ENERGY,
    REFERENCE_ENERGY_SLOT,
    TAU,
    ZEVAL,
    ElementMap,
    integrator_steps,
)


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
    {
        "quad_cosc": _ncosc,
        "quad_sinc": _nsinc,
        "quad_dsinc": _ndsinc,
        "Re": np.real,
        "Im": np.imag,
    },
    "numpy",
]


# representative values: a reference particle (ImpactX convention pt = -gamma), the
# differentiable parameters, and the other members the maps read. Its mass and charge
# give it the rigidity of the table, mass * beta * gamma * c / charge.
_GAMMA = 7.0888
_BETA = (1.0 - 1.0 / _GAMMA**2) ** 0.5
_RIGIDITY = 3.3
_CHARGE = 1.602176634e-19
_REFERENCE = {
    "refpart_pt": -_GAMMA,
    "refpart_beta": _BETA,
    "refpart_gamma": _GAMMA,
    "refpart_beta_gamma": _BETA * _GAMMA,
    "refpart_rigidity_Tm": _RIGIDITY,
    "refpart_gyromagnetic_anomaly": 0.00116,
    "refpart_charge": _CHARGE,
    "refpart_mass": _RIGIDITY * _CHARGE / (_BETA * _GAMMA * 299792458.0),
}
_PARAMETERS = {
    "ds": 0.25,
    "k": 1.7,
    # ConstF focusing frequencies: kx > 0 (focus), ky < 0 (defocus), kt >= 0
    # exercise both the cos/sin and cosh/sinh branches of the entire functions
    "kx": 0.7,
    "ky": -0.5,
    "kt": 0.4,
    "curvature": 0.5,
    # DipEdge: pole-face angle, bend radius, gap, fringe-field integral
    "psi": 0.1,
    "rc": 3.0,
    "g": 0.05,
    "K2": 0.5,
    # NonlinearLens: strength and singularity distance (x, y ~ 1e-3: |zeta| ~ 0.1)
    "knll": 2.0e-3,
    "cnll": 1.0e-2,
    # ShortRF: RF frequency in Hz, with a phase k t ~ 1 at t ~ 1e-3 m; normalized
    # voltage and synchronous phase in degrees, off the crest and off the zero crossing
    "freq": 4.0e10,
    "V": 1.0e-3,
    "phase": -60.0,
    # the reference energy, a parameter of ElementMap.energy_view
    REFERENCE_ENERGY_SLOT: -_GAMMA,
}


def _coupled_symplectic_map() -> np.ndarray:
    """A fixed, fully coupled symplectic 6x6 map in (x, px, y, py, t, pt) order.

    A thin lens, a drift with a longitudinal slip, a roll coupling x and y, and a
    dispersive shear (x += eta pt, t += eta px).
    """
    lens = np.diag([1.0] * 6)
    lens[1, 0], lens[3, 2] = -0.7, 0.4
    drift = np.diag([1.0] * 6)
    drift[0, 1], drift[2, 3], drift[4, 5] = 1.3, 1.3, 0.2
    c, s = np.cos(0.3), np.sin(0.3)
    roll = np.diag([1.0] * 6)
    roll[np.ix_([0, 2], [0, 2])] = roll[np.ix_([1, 3], [1, 3])] = [[c, s], [-s, c]]
    shear = np.diag([1.0] * 6)
    shear[0, 5], shear[4, 1] = 0.25, 0.25
    R = shear @ roll @ drift @ lens
    omega = np.kron(np.eye(3), [[0.0, 1.0], [-1.0, 0.0]])
    assert np.allclose(R.T @ omega @ R, omega), "not symplectic"
    return R


# LinearMap: the entries of its transport map R, a coupled symplectic map
_PARAMETERS.update(
    {
        f"R({i + 1},{j + 1})": v
        for (i, j), v in np.ndenumerate(_coupled_symplectic_map())
    }
)

# the values of the named constants (e.g. pi), by the name of their symbol
_CONSTANTS = dict(NAMED_CONSTANTS.values())

_MEMBERS = {
    "m_unit": 0,  # ChrQuad: quadrupole strength in 1/m^2 (MAD-X convention)
}


def _constant_values(el: ElementMap, settings: dict) -> dict:
    """Values of the map's constants; cached members from their definitions, and
    settings (enum and bool members) from ``settings``."""
    values = {}
    for sym in el.const_syms:
        if sym.name in _REFERENCE:
            values[sym] = _REFERENCE[sym.name]
        elif sym.name in _CONSTANTS:
            values[sym] = _CONSTANTS[sym.name]
        elif sym.name in _MEMBERS:
            values[sym] = _MEMBERS[sym.name]
        elif sym.name in settings:
            values[sym] = settings[sym.name]
    # cached members, from their definitions; a definition can read other cached
    # members (e.g. m_ibetgam2 = 1/m_betgam2)
    given = {**_REFERENCE, **_CONSTANTS, **_MEMBERS}
    known = {}
    for sym in el.definitions:
        for s in el.definitions[sym].free_symbols:
            if s.name in given:
                known[s] = given[s.name]
    pending = dict(el.definitions)
    while pending:
        ready = {sym: d for sym, d in pending.items() if d.free_symbols <= set(known)}
        if not ready:
            sym, definition = next(iter(pending.items()))
            raise KeyError(
                f"validate.py: no value for a symbol of {sym} = {definition}"
            )
        for sym, definition in ready.items():
            known[sym] = values[sym] = float(definition.xreplace(known))
            del pending[sym]
    missing = [s.name for s in el.const_syms if s not in values]
    if missing:
        raise KeyError(
            f"validate.py: no value for the constants {missing} of {el.name}"
        )
    return values


def validate_element(
    el: ElementMap,
    *,
    n_trials: int = 8,
    eps: float = 1e-6,
    rtol: float = 1e-6,
    seed: int = 20260621,
) -> float:
    """Return the max relative error of the symbolic VJP vs. finite differences, over
    the covered values of the settings the map reads (e.g. the models)."""
    if el.integration is not None:
        return max(
            _validate_integrated(el, settings, n_trials=n_trials, eps=eps, seed=seed)
            for settings in el.settings_cases
        )
    return max(
        _validate_settings(
            el, settings, n_trials=n_trials, eps=eps, rtol=rtol, seed=seed
        )
        for settings in el.settings_cases
    )


#: relative finite-difference steps of parameters that need a larger one than eps: the
#: chromatic maps cancel terms of order ds in their t update, and the gradient by the
#: reference energy is small (~1e-8 here), so that rounding dominates a step of 1e-6
_RELATIVE_STEPS = {REFERENCE_ENERGY_SLOT: 1.0e-4}


def _parameter_steps(names, values, eps) -> np.ndarray:
    """The finite-difference step of each parameter: its relative step (eps, or that
    of _RELATIVE_STEPS) times its scale (_parameter_scales)."""
    relative = np.array([_RELATIVE_STEPS.get(n, eps) for n in names])
    return relative * _parameter_scales(values)


def _parameter_scales(values) -> np.ndarray:
    """The magnitude of each parameter value, at least 1: finite differences step a
    parameter by eps times it and compare its gradient times it, so that a parameter
    like an RF frequency in Hz (~1e10) is checked on its own scale."""
    return np.maximum(1.0, np.abs(np.asarray(values, dtype=float)))


def _validate_settings(el, settings, *, n_trials, eps, rtol, seed) -> float:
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
    const_subs = _constant_values(el, settings)
    const_subs[NSLICE] = 1
    param_vals = {s: _PARAMETERS[name] for name, s in el.params}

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
        # real values: the map takes the real and imaginary parts of complex ones
        gin_sym = np.array([np.real_if_close(f(*a)) for f in gin_fns], dtype=float)
        gpar_sym = np.array([np.real_if_close(f(*a)) for f in gpar_fns], dtype=float)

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

        # finite-difference VJP w.r.t. params, each on its scale
        values = [param_vals[p] for p in param_syms]
        scales = _parameter_scales(values)
        steps = _parameter_steps([n for n, _ in el.params], values, eps)
        gpar_fd = np.zeros(len(param_syms))
        for ip, p in enumerate(param_syms):
            h = steps[ip]
            pv_p = dict(param_vals)
            pv_p[p] = param_vals[p] + h
            pv_m = dict(param_vals)
            pv_m[p] = param_vals[p] - h
            for j in range(6):
                d = (
                    fwd_fns[j](*args(state, gvec, pv_p))
                    - fwd_fns[j](*args(state, gvec, pv_m))
                ) / (2 * h)
                gpar_fd[ip] += gvec[j] * d

        def relerr(a_, b_):
            return np.max(np.abs(a_ - b_) / (np.abs(b_) + 1e-9)) if len(b_) else 0.0

        max_err = max(
            max_err,
            relerr(gin_sym, gin_fd),
            relerr(scales * gpar_sym, scales * gpar_fd),
        )

    return max_err


class _IntegratedMaps:
    """The maps of an element's integrator and their VJPs, as numerical functions, and
    a Python integration and adjoint integration with them, as in Integrators.H and
    IntegratorsAdjoint.H."""

    def __init__(self, el: ElementMap, settings: dict):
        integ = el.integration
        self.integ = integ
        entries = integ.entry_symbols
        self.params = [s for _, s in el.params]
        fixed = _constant_values(el, settings)
        fixed[NSLICE] = 1
        consts = list(fixed)
        self.fixed = [float(fixed[c]) for c in consts]
        g = sp.symbols("g_0:6", real=True)
        gz = sp.Symbol("g_z", real=True)
        args = [*entries, TAU, ZEVAL, *g, gz, *self.params, *consts]
        self.maps = {}
        for name, outputs in integ.maps.items():
            outs = [*outputs["particle"], outputs["zeval"]]
            cots = [*g, gz]

            def vjp(var, outs=outs, cots=cots):
                return sum(c * sp.diff(o, var) for c, o in zip(cots, outs))

            exprs = [
                *(vjp(sym) for sym in entries),
                vjp(ZEVAL),
                vjp(TAU),
                *(vjp(p) for p in self.params),
            ]
            self.maps[int(name.removeprefix("map"))] = (
                sp.lambdify(args, outs, modules=_LAMBDIFY_MODULES),
                sp.lambdify(args, exprs, modules=_LAMBDIFY_MODULES),
            )
        bound_args = [*self.params, *consts]
        self.zin = sp.lambdify(bound_args, integ.zin, modules=_LAMBDIFY_MODULES)
        self.zout = sp.lambdify(bound_args, integ.zout, modules=_LAMBDIFY_MODULES)
        self.dzin = sp.lambdify(
            bound_args, [sp.diff(integ.zin, p) for p in self.params], "numpy"
        )
        self.dzout = sp.lambdify(
            bound_args, [sp.diff(integ.zout, p) for p in self.params], "numpy"
        )

    def _call(self, fn, v, tau, zeval, cot, gz, pvals):
        return fn(*v, tau, zeval, *cot, gz, *pvals, *self.fixed)

    def _bounds(self, pvals, nsteps):
        zin = float(self.zin(*pvals, *self.fixed))
        zout = float(self.zout(*pvals, *self.fixed))
        return zin, zout, (zout - zin) / nsteps

    def forward(self, v, pvals, order, nsteps):
        zin, _, dz = self._bounds(pvals, nsteps)
        zeval = zin
        for _ in range(nsteps):
            for m, c in integrator_steps(order):
                out = self._call(
                    self.maps[m][0], v, float(c) * dz, zeval, [0.0] * 6, 0.0, pvals
                )
                v, zeval = np.array(out[:6], dtype=float), float(out[6])
        return v

    def adjoint(self, v, cot, pvals, order, nsteps):
        """(recovered input, input cotangent, parameter gradients) from the output."""
        zin, zout, dz = self._bounds(pvals, nsteps)
        zeval, g_zeval, g_dz = zout, 0.0, 0.0
        grads = np.zeros(len(self.params))
        for _ in range(nsteps):
            for m, c in reversed(integrator_steps(order)):
                tau = float(c) * dz
                out = self._call(self.maps[m][0], v, -tau, zeval, cot, g_zeval, pvals)
                v, zeval = np.array(out[:6], dtype=float), float(out[6])
                res = np.real_if_close(
                    self._call(self.maps[m][1], v, tau, zeval, cot, g_zeval, pvals)
                ).astype(float)
                cot, g_zeval, g_tau = res[:6], res[6], res[7]
                grads += res[8:]
                g_dz += float(c) * g_tau
        g_zout = g_dz / nsteps
        g_zin = g_zeval - g_zout
        grads += g_zin * np.asarray(self.dzin(*pvals, *self.fixed), dtype=float)
        grads += g_zout * np.asarray(self.dzout(*pvals, *self.fixed), dtype=float)
        return v, cot, grads


def _validate_integrated(el, settings, *, n_trials, eps, seed) -> float:
    """The max relative error of the adjoint integration with the VJPs of the maps vs.
    finite differences of the integration, and of the recovered input of the
    integration (the inverse contract of the maps)."""
    rng = np.random.default_rng(seed)
    maps = _IntegratedMaps(el, settings)
    pvals0 = np.array([_PARAMETERS[name] for name, _ in el.params], dtype=float)

    def relerr(a_, b_):
        return np.max(np.abs(a_ - b_) / (np.abs(b_) + 1e-9)) if len(b_) else 0.0

    max_err = 0.0
    for order in el.integration.orders:
        for nsteps in (1, 3):
            for _ in range(max(1, n_trials // 4)):
                v0 = np.array(
                    [
                        rng.normal(0, 1e-3 if n in ("x", "y", "t") else 1e-4)
                        for n in el.integration.entries
                    ]
                )
                gvec = rng.normal(size=6)
                v1 = maps.forward(v0, pvals0, order, nsteps)
                v_rec, g_in, g_par = maps.adjoint(v1, gvec, pvals0, order, nsteps)
                # the inverse contract: the adjoint recovers the input
                max_err = max(max_err, np.max(np.abs(v_rec - v0)) / 1e-3)

                g_fd = np.zeros(6)
                for i in range(6):
                    dv = np.zeros(6)
                    dv[i] = eps
                    g_fd[i] = (
                        gvec
                        @ (
                            maps.forward(v0 + dv, pvals0, order, nsteps)
                            - maps.forward(v0 - dv, pvals0, order, nsteps)
                        )
                        / (2 * eps)
                    )
                # each parameter on its scale
                scales = _parameter_scales(pvals0)
                steps = _parameter_steps([n for n, _ in el.params], pvals0, eps)
                gp_fd = np.zeros(len(pvals0))
                for ip in range(len(pvals0)):
                    dp = np.zeros(len(pvals0))
                    dp[ip] = steps[ip]
                    gp_fd[ip] = (
                        gvec
                        @ (
                            maps.forward(v0, pvals0 + dp, order, nsteps)
                            - maps.forward(v0, pvals0 - dp, order, nsteps)
                        )
                        / (2 * dp[ip])
                    )
                max_err = max(
                    max_err,
                    relerr(g_in, g_fd),
                    relerr(scales * g_par, scales * gp_fd),
                )
    return max_err


def validate_reference_energy(el: ElementMap, *, eps: float = 1e-6) -> float:
    """The max relative error of the derivatives of the reference energy after the
    push of the reference particle (by the energy before it and by the parameters) vs.
    finite differences, each variable on its scale."""
    pt_out = el.reference_energy
    names = [n for n, _ in el.params] + [REFERENCE_ENERGY_SLOT]
    syms = [s for _, s in el.params] + [REFERENCE_ENERGY]
    values = np.array([_PARAMETERS[n] for n in names], dtype=float)
    consts = sorted(pt_out.free_symbols - set(syms), key=str)
    given = {**_REFERENCE, **_CONSTANTS, **_MEMBERS}
    fixed = [given[c.name] for c in consts]
    f = sp.lambdify([*syms, *consts], pt_out, modules=_LAMBDIFY_MODULES)
    grads = [
        sp.lambdify([*syms, *consts], sp.diff(pt_out, s), modules=_LAMBDIFY_MODULES)
        for s in syms
    ]
    scales = _parameter_scales(values)
    steps = _parameter_steps(names, values, eps)
    err = 0.0
    for i in range(len(syms)):
        up, down = values.copy(), values.copy()
        up[i] += steps[i]
        down[i] -= steps[i]
        fd = (f(*up, *fixed) - f(*down, *fixed)) / (2 * steps[i])
        exact = grads[i](*values, *fixed)
        err = max(err, abs(scales[i] * (exact - fd)) / (abs(scales[i] * fd) + 1e-9))
    return err


def validate_all(elements, *, rtol: float = 1e-5) -> bool:
    """Validate the VJP of each element; for an element whose map depends on the
    reference energy, its VJP with the reference energy as one more parameter; and for
    an element whose push of the reference particle changes its energy, the VJP of
    that push."""
    ok = True
    for el in elements:
        checks = [(el.name, lambda el=el: validate_element(el))]
        energy = el.energy_view()
        if energy is not None:
            checks.append((f"{el.name}(E)", lambda v=energy: validate_element(v)))
        if el.reference_energy is not None:
            checks.append(
                (f"{el.name}(ref)", lambda el=el: validate_reference_energy(el))
            )
        for name, check in checks:
            err = check()
            status = "OK " if err < rtol else "FAIL"
            print(
                f"  [{status}] {name:14s} max rel VJP error vs finite-diff: {err:.3e}"
            )
            ok = ok and (err < rtol)
    return ok


if __name__ == "__main__":
    import sys

    from generate_adjoints import main

    sys.exit(main(["--validate", *sys.argv[1:]]))
