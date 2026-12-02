#!/usr/bin/env python3
"""Symbolic forward maps for ImpactX lattice elements.

Each entry restates an element's per-particle phase-space map symbolically,
**mirroring** the hand-written ``operator()`` in ``src/elements/<Name>.H``.
The adjoint generator (``generate_adjoints.py``) differentiates these to produce
the per-element VJP kernels in ``src/elements/<Name>_adjoint.H``.

IMPORTANT: these maps are a hand-maintained mirror of the C++ pushers. Three checks
cover them: (1) ``validate.py`` compares the symbolic VJP with central finite
differences of the symbolic forward map, which checks the differentiation but not
the map itself; (2) ``test_forward_map_parity`` in ``tests/python/test_adjoint.py``
compares the values of each map (40 digits) and of the compiled C++ push on the same
particles, within a few eps; (3) the ``gradcheck`` tests there compare the generated
VJPs with finite differences of the compiled C++ push, at the sampled beam states and
parameters. A new element needs a case in (2). The comment above every map names the
``<Name>.H`` code it mirrors.

Conventions
-----------
* Phase-space order is ``[x, y, t, px, py, pt]`` (matches ``RealSoA``).
* Maps are written in terms of the element's *stored* float members (e.g. ``ds``,
  ``k``) so that parameter gradients map 1:1 to the element's ``def_property``.
* Reference-particle-derived quantities the element caches in
  ``compute_constants`` (e.g. ``betgam2``) are constant symbols here, bound to the
  cached C++ members via ``cxx_bindings``.
* Only the forward map is needed: the backward pass recovers the primal with the
  element's own C++ inverse push (``reverse()`` + ``push``), so the maps here only
  have to agree with the C++ forward, which checks (2) and (3) above verify.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import sympy as sp

# ---------------------------------------------------------------------------
# canonical symbols
# ---------------------------------------------------------------------------

# phase-space input (the element's operator() input state)
X, Y, T, PX, PY, PT = sp.symbols("x y t px py pt", real=True)
PHASE = (X, Y, T, PX, PY, PT)

# integer number of slices (constant per element instance)
NSLICE = sp.Symbol("nslice", positive=True)


@dataclass
class ElementMap:
    """Symbolic description of one element's phase-space forward map."""

    #: element type name, e.g. "Drift"
    name: str
    #: stored differentiable float members, ordered: (member_name, symbol).
    #: The order defines the order of the grad_* accumulator arguments and must
    #: match the element's ``adjoint_param_names`` table.
    params: list[tuple[str, sp.Symbol]]
    #: refpart-derived / cached constant symbols used by the map (not differentiated)
    const_syms: list[sp.Symbol]
    #: map from every non-phase-space symbol name to its C++ expression inside the
    #: generated member function (cached members / accessors)
    cxx_bindings: dict[str, str]
    #: forward map: returns dict {"x":expr, ... ,"pt":expr} in terms of PHASE + syms
    forward: Callable[[], dict[str, sp.Expr]]
    #: spin behaviour: "identity" emits a trivial spin forwarder; None = no spin adjoint yet
    spin: str | None = "identity"
    #: extra ImpactX headers the generated VJP needs (e.g. the focusing-function
    #: helpers in mixin/quad_functions.H), emitted as #include inside ImpactX_ADJOINT
    extra_includes: list[str] = field(default_factory=list)
    #: human note for the generated-file header
    mirrors: str = ""

    @property
    def gpu_class(self) -> str:
        """The element's GPU type, e.g. "DriftGPU", which holds the kernel members."""
        return f"{self.name}GPU"


# ---------------------------------------------------------------------------
# Drift  (mirrors src/elements/Drift.H operator(), lines ~119-157)
# ---------------------------------------------------------------------------


def _drift_forward() -> dict[str, sp.Expr]:
    ds = _DS
    betgam2 = _BETGAM2
    slice_ds = ds / NSLICE
    slice_bg = slice_ds / betgam2
    return {
        "x": X + slice_ds * PX,
        "y": Y + slice_ds * PY,
        "t": T + slice_bg * PT,
        "px": PX,
        "py": PY,
        "pt": PT,
    }


_DS = sp.Symbol("ds", real=True)
_BETGAM2 = sp.Symbol("betgam2", positive=True)

DRIFT = ElementMap(
    name="Drift",
    params=[("ds", _DS)],
    const_syms=[_BETGAM2],
    cxx_bindings={"ds": "m_ds", "betgam2": "m_betgam2", "nslice": "nslice()"},
    forward=_drift_forward,
    spin="identity",
    mirrors="src/elements/Drift.H operator() (drift; momenta unchanged)",
)


# ---------------------------------------------------------------------------
# ChrDrift  (mirrors src/elements/ChrDrift.H operator(), lines ~120-169)
# ---------------------------------------------------------------------------

_BETA = sp.Symbol("beta", positive=True)
_GAMMA = sp.Symbol("gamma", positive=True)
_CONST1 = sp.Symbol("const1", real=True)


def _chrdrift_forward() -> dict[str, sp.Expr]:
    slice_ds = _DS / NSLICE
    idelta1 = 1 / sp.sqrt(1 - 2 * PT / _BETA + PT**2)

    term = 2 * PT**2 + PX**2 + PY**2
    term = 2 - 4 * _BETA * PT + _BETA**2 * term
    term = -2 + _GAMMA**2 * term
    term = (-1 + _BETA * PT) * term
    term = term * _CONST1
    return {
        "x": X + slice_ds * PX * idelta1,
        "y": Y + slice_ds * PY * idelta1,
        "t": T - slice_ds * (1 / _BETA + term * idelta1**3),
        "px": PX,
        "py": PY,
        "pt": PT,
    }


CHRDRIFT = ElementMap(
    name="ChrDrift",
    params=[("ds", _DS)],
    const_syms=[_BETA, _GAMMA, _CONST1],
    cxx_bindings={
        "ds": "m_ds",
        "beta": "m_beta",
        "gamma": "refpart.gamma()",
        "const1": "m_const1",
        "nslice": "nslice()",
    },
    forward=_chrdrift_forward,
    spin="identity",
    mirrors="src/elements/ChrDrift.H operator() (chromatic drift; momenta unchanged)",
)


# ---------------------------------------------------------------------------
# ExactDrift  (mirrors src/elements/ExactDrift.H operator(), lines ~118-165)
# ---------------------------------------------------------------------------

_IBETA = sp.Symbol("ibeta", positive=True)
_IBETAGAM2 = sp.Symbol("ibetagam2", positive=True)


def _exactdrift_forward() -> dict[str, sp.Expr]:
    slice_ds = _DS / NSLICE
    inv_pzden = 1 / sp.sqrt((PT - _IBETA) ** 2 - _IBETAGAM2 - PX**2 - PY**2)
    return {
        "x": X + slice_ds * PX * inv_pzden,
        "y": Y + slice_ds * PY * inv_pzden,
        "t": T - slice_ds * (_IBETA + (PT - _IBETA) * inv_pzden),
        "px": PX,
        "py": PY,
        "pt": PT,
    }


EXACTDRIFT = ElementMap(
    name="ExactDrift",
    params=[("ds", _DS)],
    const_syms=[_IBETA, _IBETAGAM2],
    cxx_bindings={
        "ds": "m_ds",
        "ibeta": "m_ibeta",
        "ibetagam2": "m_ibetagam2",
        "nslice": "nslice()",
    },
    forward=_exactdrift_forward,
    spin="identity",
    mirrors="src/elements/ExactDrift.H operator() (exact drift; momenta unchanged)",
)


# ---------------------------------------------------------------------------
# Focusing functions (mirror src/elements/mixin/quad_functions.H)
# ---------------------------------------------------------------------------
#
# Entire "focusing functions" of z = K*s^2 (K>0 focus, K<0 defocus, K=0 drift):
#   quad_cosc(z) = cos(sqrt z) / cosh(sqrt -z),  with  d/dz = -quad_sinc(z)/2
#   quad_sinc(z) = sin(sqrt z)/sqrt z / ...,      with  d/dz =  quad_dsinc(z)
# The C++ pushers of Quad, ConstF and ChrQuad evaluate them with quad_functions(z),
# whose fields C, S, dS are these three functions; the generated VJP calls the same
# helper.


class quad_cosc(sp.Function):  # noqa: N801  (matches the C++ helper name)
    nargs = 1

    def fdiff(self, argindex=1):
        (z,) = self.args
        return -quad_sinc(z) / 2


class quad_sinc(sp.Function):  # noqa: N801
    nargs = 1

    def fdiff(self, argindex=1):
        (z,) = self.args
        return quad_dsinc(z)


class quad_dsinc(sp.Function):  # noqa: N801
    nargs = 1
    # first-order VJP never differentiates dsinc again; fdiff intentionally omitted


@dataclass(frozen=True)
class FunctionFamily:
    """Special functions that are cheapest to evaluate together, per argument.

    The generator replaces all member applications with one argument by one call of
    the C++ helper ``cxx``, which returns a struct with a field per member.
    """

    #: SymPy function class -> C++ field name in the helper's result
    members: dict
    #: C++ helper evaluating all members of one argument
    cxx: str


# C, S and S' share one sqrt(|z|) and one (hyperbolic) sine/cosine pair.
QUAD_FUNCTIONS = FunctionFamily(
    members={quad_cosc: "C", quad_sinc: "S", quad_dsinc: "dS"},
    cxx="quad_functions",
)

#: all function families the generator groups and rewrites
FUNCTION_FAMILIES: list[FunctionFamily] = [QUAD_FUNCTIONS]


# ---------------------------------------------------------------------------
# Sbend  (mirrors src/elements/Sbend.H compute_constants() and operator())
# ---------------------------------------------------------------------------
#
# Ideal sector bend: a linear map whose matrix elements compute_constants() caches.
# The element stores the signed curvature h = 1/rc (0: straight), so the bend angle
# theta = h*s and all matrix elements are entire functions of h, written with the
# focusing functions of the half angle, (theta/2)^2 = z/4. Energy (pt) is unchanged.

_CURVATURE = sp.Symbol("curvature", real=True)
_IBET = sp.Symbol("ibet", positive=True)


def _sbend_forward() -> dict[str, sp.Expr]:
    s = _DS / NSLICE
    h = _CURVATURE
    theta = h * s
    half_c, half_s = quad_cosc(theta**2 / 4), quad_sinc(theta**2 / 4)
    sinc = half_s * half_c  # sin(theta)/theta
    vers = half_s**2 / 2  # (1 - cos(theta))/theta^2

    r11 = 1 - theta**2 * vers
    r12 = s * sinc
    r16 = -_IBET * h * s**2 * vers
    r21 = -h * theta * sinc
    r26 = -_IBET * theta * sinc
    r34 = s
    r56 = s * (_IBETAGAM2 * sinc + (sinc - 1))
    return {
        "x": r11 * X + r12 * PX + r16 * PT,
        "px": r21 * X + r11 * PX + r26 * PT,
        "y": Y + r34 * PY,
        "t": -r26 * X - r16 * PX + T + r56 * PT,
        "py": PY,
        "pt": PT,
    }


SBEND = ElementMap(
    name="Sbend",
    params=[("ds", _DS), ("curvature", _CURVATURE)],
    const_syms=[_IBET, _IBETAGAM2],
    cxx_bindings={
        "ds": "m_ds",
        "curvature": "m_curvature",
        "ibet": "(1.0_prt/refpart.beta())",
        "ibetagam2": "(1.0_prt/(refpart.beta_gamma()*refpart.beta_gamma()))",
        "nslice": "nslice()",
    },
    forward=_sbend_forward,
    spin=None,  # Sbend spin VJP is deferred
    extra_includes=["mixin/quad_functions.H"],
    mirrors="src/elements/Sbend.H compute_constants() + operator() "
    "(ideal sector bend; half-angle functions of the curvature)",
)


# ---------------------------------------------------------------------------
# Quad  (mirrors src/elements/Quad.H compute_constants() and operator())
# ---------------------------------------------------------------------------
#
# compute_constants() caches the transfer-map blocks m_R11..m_R44 from the focusing
# functions of z = +-k*s^2; operator() applies them. The map below writes the blocks
# inline. The strength k is analytic in z, so the map is smooth through k = 0.

_K = sp.Symbol("k", real=True)
_QUAD_SLICE_DS = _DS / NSLICE
_QUAD_ZX = _K * _QUAD_SLICE_DS**2
_QUAD_ZY = -_QUAD_ZX


def _quad_forward() -> dict[str, sp.Expr]:
    s = _QUAD_SLICE_DS
    cx, sx = quad_cosc(_QUAD_ZX), quad_sinc(_QUAD_ZX)
    cy, sy = quad_cosc(_QUAD_ZY), quad_sinc(_QUAD_ZY)
    return {
        "x": cx * X + s * sx * PX,
        "px": -_K * s * sx * X + cx * PX,
        "y": cy * Y + s * sy * PY,
        "py": _K * s * sy * Y + cy * PY,
        "t": T + (s / _BETGAM2) * PT,
        "pt": PT,
    }


QUAD = ElementMap(
    name="Quad",
    params=[("ds", _DS), ("k", _K)],
    const_syms=[_BETGAM2],
    cxx_bindings={
        "ds": "m_ds",
        "k": "m_k",
        "betgam2": "(refpart.pt*refpart.pt - 1.0_prt)",
        "nslice": "nslice()",
    },
    forward=_quad_forward,
    spin=None,  # Quad spin VJP is deferred (quaternion adjoint)
    extra_includes=["mixin/quad_functions.H"],
    mirrors="src/elements/Quad.H compute_constants() + operator() "
    "(quadrupole; focusing functions of k*s^2)",
)


# ---------------------------------------------------------------------------
# ConstF  (mirrors src/elements/ConstF.H compute_constants() and operator())
# ---------------------------------------------------------------------------
#
# Each plane is the harmonic-oscillator block [[C, s*Sc], [-K*s*Sc, C]] with the
# entire focusing functions C=quad_cosc, Sc=quad_sinc of z = K*s^2, cached by
# compute_constants(). The element stores the *frequency* k[1/m] = sign(K)*sqrt|K|,
# so the focusing strength is K = sign(k)*k^2 = k*|k| (k>0 focus -> cos/sin, k<0
# defocus -> cosh/sinh, k=0 drift); dL/dk is continuous through k = 0.
# The longitudinal block carries betgam2 = refpart.pt^2 - 1 (kt >= 0 is enforced).

_KX = sp.Symbol("kx", real=True)
_KY = sp.Symbol("ky", real=True)
_KT = sp.Symbol(
    "kt", real=True
)  # kt >= 0 is enforced by the element; kt^2 needs no assumption
_CONSTF_SLICE_DS = _DS / NSLICE


def _constf_forward() -> dict[str, sp.Expr]:
    s = _CONSTF_SLICE_DS
    # focusing strengths K[1/m^2] = sign(k)*k^2 = k*|k|; kt >= 0 so Kt = kt^2
    kx2, ky2, kt2 = _KX * sp.Abs(_KX), _KY * sp.Abs(_KY), _KT**2
    zx, zy, zt = kx2 * s**2, ky2 * s**2, kt2 * s**2
    cx, sx = quad_cosc(zx), quad_sinc(zx)
    cy, sy = quad_cosc(zy), quad_sinc(zy)
    ct, st = quad_cosc(zt), quad_sinc(zt)
    return {
        "x": cx * X + s * sx * PX,
        "px": -kx2 * s * sx * X + cx * PX,
        "y": cy * Y + s * sy * PY,
        "py": -ky2 * s * sy * Y + cy * PY,
        "t": ct * T + (s * st / _BETGAM2) * PT,
        "pt": -kt2 * _BETGAM2 * s * st * T + ct * PT,
    }


CONSTF = ElementMap(
    name="ConstF",
    params=[("ds", _DS), ("kx", _KX), ("ky", _KY), ("kt", _KT)],
    const_syms=[_BETGAM2],
    cxx_bindings={
        "ds": "m_ds",
        "kx": "m_kx",
        "ky": "m_ky",
        "kt": "m_kt",
        "betgam2": "(refpart.pt*refpart.pt - 1.0_prt)",
        "nslice": "nslice()",
    },
    forward=_constf_forward,
    spin="identity",  # ConstF leaves spin unchanged
    extra_includes=["mixin/quad_functions.H"],
    mirrors="src/elements/ConstF.H compute_constants() + operator() "
    "(3-plane constant focusing; focusing functions of K*s^2)",
)


# ---------------------------------------------------------------------------
# ChrQuad  (mirrors src/elements/ChrQuad.H operator(): chromatic quadrupole)
# ---------------------------------------------------------------------------
#
# Like Quad, but the focusing is chromatic: the per-plane strengths kx = g/delta1 and
# ky = -kx depend on the particle's delta1, so ChrQuad.H evaluates the focusing functions
# of z = k*s^2 per particle instead of caching the map. The t update uses them at 4z
# (double the phase advance) through S(4z) = S*C and 1 - C(4z) = 2*z*S^2, so it has no
# 1/omega prefactor and is smooth into the g = 0 drift limit.
#
# ChrQuad.H normalizes the stored k to the MAD-X convention via
#   m_g = m_unit == 1 ? m_k / refpart.rigidity_Tm() : m_k
# so the unit conversion sits between the gradient target (m_k) and the map. It is folded in
# as g = k * dgdk (dgdk bound to that runtime ternary), so SymPy yields dL/dk = dL/dg * dgdk.

_DGDK = sp.Symbol("dgdk", positive=True)


def _chrquad_forward() -> dict[str, sp.Expr]:
    s = _DS / NSLICE
    g = _K * _DGDK  # unit-normalized strength m_g (1/m^2)
    d1 = sp.sqrt(1 - 2 * PT / _BETA + PT**2)  # delta + 1 (chromatic, per particle)
    inv_d1 = 1 / d1
    delta = d1 - 1
    kx = g * inv_d1  # per-plane signed strengths
    ky = -kx
    zx, zy = kx * s**2, ky * s**2
    cx, sx = quad_cosc(zx), quad_sinc(zx)
    cy, sy = quad_cosc(zy), quad_sinc(zy)

    # transverse position and momentum
    x_out = cx * X + s * sx * inv_d1 * PX
    px_out = -g * s * sx * X + cx * PX
    y_out = cy * Y + s * sy * inv_d1 * PY
    py_out = g * s * sy * Y + cy * PY

    # t update, with the focusing functions at 4z from those at z
    t0 = T - (PT + delta / _BETA) * s * inv_d1
    s4x, s4y = sx * cx, sy * cy
    dtx = (
        2 * zx * sx**2 * X * PX * d1
        - s * PX**2 * (1 + s4x)
        - s * X**2 * g * d1 * (1 - s4x)
    )
    dty = (
        2 * zy * sy**2 * Y * PY * d1
        - s * PY**2 * (1 + s4y)
        + s * Y**2 * g * d1 * (1 - s4y)
    )
    t_out = t0 + (-1 + _BETA * PT) / (4 * _BETA) * inv_d1**3 * (dtx + dty)

    return {
        "x": x_out,
        "y": y_out,
        "t": t_out,
        "px": px_out,
        "py": py_out,
        "pt": PT,
    }


CHRQUAD = ElementMap(
    name="ChrQuad",
    params=[("ds", _DS), ("k", _K)],
    const_syms=[_BETA, _DGDK],
    cxx_bindings={
        "ds": "m_ds",
        "k": "m_k",
        "beta": "refpart.beta()",
        "dgdk": "(m_unit == 1 ? 1.0_prt/refpart.rigidity_Tm() : 1.0_prt)",
        "nslice": "nslice()",
    },
    forward=_chrquad_forward,
    spin=None,  # ChrQuad spin VJP is deferred
    extra_includes=["mixin/quad_functions.H"],
    mirrors="src/elements/ChrQuad.H operator() "
    "(chromatic quadrupole; focusing functions of (g/delta1)*s^2)",
)


# ---------------------------------------------------------------------------
# registry
# ---------------------------------------------------------------------------

ALL_ELEMENTS: list[ElementMap] = [
    DRIFT,
    CHRDRIFT,
    EXACTDRIFT,
    SBEND,
    CONSTF,
    QUAD,
    CHRQUAD,
]


def by_name(name: str) -> ElementMap:
    for el in ALL_ELEMENTS:
        if el.name == name:
            return el
    raise KeyError(f"no forward map registered for element '{name}'")
