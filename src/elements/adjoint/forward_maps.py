#!/usr/bin/env python3
"""Symbolic forward maps for ImpactX lattice elements.

Each entry restates an element's per-particle phase-space map symbolically,
**mirroring** the hand-written ``operator()`` in ``src/elements/<Name>.H``.
The adjoint generator (``generate_adjoints.py``) differentiates these to produce
the per-element VJP kernels in ``src/elements/<Name>_adjoint.H``.

IMPORTANT: these maps are a hand-maintained mirror of the C++ pushers. Two checks
cover them: (1) ``validate.py`` compares the symbolic VJP with central finite
differences of the symbolic forward map, which checks the differentiation but not
the map itself; (2) the ``gradcheck`` tests in ``tests/python/test_adjoint.py``
compare the generated VJPs with finite differences of the compiled C++ push, at the
sampled beam states and parameters. A map whose Jacobian differs from the C++ one
fails (2). No check compares the values of the symbolic and C++ maps directly. The
comment above every map names the ``<Name>.H`` code it mirrors.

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
  have to agree with the C++ forward, which the gradient checks verify.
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
# Sbend  (mirrors src/elements/Sbend.H operator() + compute_constants, bend branch)
# ---------------------------------------------------------------------------
#
# Ideal sector bend: a linear map with cached matrix elements R_ij that depend on
# the bend radius rc and slice length via the bend angle theta = slice_ds / rc.
# Energy (pt) is unchanged. The forward push is left untouched; here we restate
# the rc != 0 (real bend) branch so SymPy can differentiate w.r.t. rc and ds. The
# state VJP is just R^T; the parameter VJP differentiates cos/sin(theta). 1/beta
# (ibet) is recomputed from the reference particle in the generated kernel.

_RC = sp.Symbol("rc", real=True)
_IBET = sp.Symbol("ibet", positive=True)


def _sbend_forward() -> dict[str, sp.Expr]:
    slice_ds = _DS / NSLICE
    theta = slice_ds / _RC
    ct = sp.cos(theta)
    st = sp.sin(theta)
    return {
        "x": ct * X + _RC * st * PX - _RC * _IBET * (1 - ct) * PT,
        "px": -(st / _RC) * X + ct * PX - st * _IBET * PT,
        "y": Y + slice_ds * PY,
        "t": st * _IBET * X
        + _RC * _IBET * (1 - ct) * PX
        + T
        + (-slice_ds + _RC * st * _IBET**2) * PT,
        "py": PY,
        "pt": PT,
    }


SBEND = ElementMap(
    name="Sbend",
    params=[("ds", _DS), ("rc", _RC)],
    const_syms=[_IBET],
    cxx_bindings={
        "ds": "m_ds",
        "rc": "m_rc",
        "ibet": "(1.0_prt/refpart.beta())",
        "nslice": "nslice()",
    },
    forward=_sbend_forward,
    spin=None,  # Sbend spin VJP is deferred
    mirrors="src/elements/Sbend.H operator() (ideal sector bend, rc != 0 branch)",
)


# ---------------------------------------------------------------------------
# Quad  (mirrors src/elements/Quad.H operator(), branch-free reformulation)
# ---------------------------------------------------------------------------
#
# Entire "focusing functions" of z = K*s^2 (K>0 focus, K<0 defocus, K=0 drift):
#   quad_cosc(z) = cos(sqrt z) / cosh(sqrt -z),  with  d/dz = -quad_sinc(z)/2
#   quad_sinc(z) = sin(sqrt z)/sqrt z / ...,      with  d/dz =  quad_dsinc(z)
# These mirror src/elements/mixin/quad_functions.H; SymPy differentiates the map
# through them and the generated VJP calls the same C++ helpers (or the cached
# values m_cosc_*, m_sinc_*, m_dsinc_*).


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
class ScaledArgumentIdentity:
    """Each family member at ``scale * z``, in terms of the family members at ``z``.

    ``rewrite[f](at_z)`` returns ``f(scale * z)``, where ``at_z`` maps each family
    member to its application at ``z``. The generator applies it when both arguments
    occur, so the family is evaluated only at ``z``. Numerically self-tested in
    validate.py.
    """

    scale: int
    rewrite: dict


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
    #: identities relating the members at related arguments
    identities: tuple = ()


# C, S and S' share one sqrt(|z|) and one (hyperbolic) sine/cosine pair.
# With w = sqrt(z): C(4z) = cos(2w) = 2C^2 - 1, S(4z) = sin(2w)/(2w) = S C, and,
# differentiating the latter with C' = -S/2, S'(4z) = (S' C - S^2/2) / 4.
QUAD_FUNCTIONS = FunctionFamily(
    members={quad_cosc: "C", quad_sinc: "S", quad_dsinc: "dS"},
    cxx="quad_functions",
    identities=(
        ScaledArgumentIdentity(
            scale=4,
            rewrite={
                quad_cosc: lambda f: 2 * f[quad_cosc] ** 2 - 1,
                quad_sinc: lambda f: f[quad_sinc] * f[quad_cosc],
                quad_dsinc: lambda f: (
                    (f[quad_dsinc] * f[quad_cosc] - f[quad_sinc] ** 2 / 2) / 4
                ),
            },
        ),
    ),
)

#: all function families the generator groups and rewrites
FUNCTION_FAMILIES: list[FunctionFamily] = [QUAD_FUNCTIONS]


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
    mirrors="src/elements/Quad.H operator() (quadrupole; cos/sinc of k*s^2)",
)


# ---------------------------------------------------------------------------
# ConstF  (mirrors src/elements/ConstF.H operator(): 3-plane constant focusing)
# ---------------------------------------------------------------------------
#
# Each plane is the harmonic-oscillator block [[C, s*Sc], [-K*s*Sc, C]] with the
# entire focusing functions C=quad_cosc, Sc=quad_sinc of z = K*s^2. The element
# stores the *frequency* k[1/m] = sign(K)*sqrt|K|, so the focusing strength is
# K = sign(k)*k^2 = k*|k| (k>0 focus -> cos/sin, k<0 defocus -> cosh/sinh, k=0
# drift). compute_constants() branches on sign(k); differentiating the entire-
# function form here differentiates *through* that branch (dL/dk smooth through 0).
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
    mirrors="src/elements/ConstF.H operator() (3-plane constant focusing; cos/sinc of K*s^2)",
)


# ---------------------------------------------------------------------------
# registry
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# ChrQuad  (mirrors src/elements/ChrQuad.H operator(): chromatic quadrupole)
# ---------------------------------------------------------------------------
#
# Like Quad, but the focusing is chromatic: omega = sqrt(|g|/delta1) depends on the
# particle's delta1, so the transfer-map blocks are per-particle (ChrQuad.H selects the
# focus/defocus trig with ternaries instead of caching them). In entire-function form the
# selects vanish: with the per-plane signed strengths kx = g/delta1 and ky = -kx and
# z = k*s^2, every block is a quad_cosc/quad_sinc of z.
#
# The longitudinal update in ChrQuad.H is written with (q1,p1) = the oscillatory plane and
# (q2,p2) = the hyperbolic plane, which swap with the sign of g. Writing each term with its
# own plane's *signed* strength removes the swap: both -(p2^2 + q2^2 w^2) and
# -(p1^2 - q1^2 w^2) become -(p^2 - q^2 * k * delta1^2). Its 1/omega prefactor is a
# removable singularity: sin/sinh(2 s omega) = 2 s omega * quad_sinc(4z), cos/cosh ->
# quad_cosc(4z) and w = omega*delta1, so one factor of omega cancels out of every term and
# the result is smooth into the g = 0 drift limit.
#
# ChrQuad.H normalizes the stored k to the MAD-X convention via
#   m_g = m_unit == 1 ? m_k / refpart.rigidity_Tm() : m_k
# so the unit conversion sits between the gradient target (m_k) and the map. It is folded in
# as g = k * dgdk (dgdk bound to that runtime ternary), so SymPy yields dL/dk = dL/dg * dgdk.

_DGDK = sp.Symbol("dgdk", positive=True)


def _chrquad_forward() -> dict[str, sp.Expr]:
    s = _DS / NSLICE
    g = _K * _DGDK  # unit-normalized strength (1/m^2)
    d1 = sp.sqrt(1 - 2 * PT / _BETA + PT**2)  # delta + 1 (chromatic, per particle)
    delta = d1 - 1
    kx = g / d1  # per-plane signed strengths
    ky = -kx
    zx, zy = kx * s**2, ky * s**2
    cx, sx = quad_cosc(zx), quad_sinc(zx)
    cy, sy = quad_cosc(zy), quad_sinc(zy)

    # transverse blocks (R12 = s*sinc/delta1, R21 = -g*s*sinc; y mirrors with +g)
    x_out = cx * X + (s * sx / d1) * PX
    px_out = -g * s * sx * X + cx * PX
    y_out = cy * Y + (s * sy / d1) * PY
    py_out = g * s * sy * Y + cy * PY

    # longitudinal: omega factored out of every term (removable 1/omega singularity)
    t0 = T - (PT + delta / _BETA) * s / d1
    sum_terms = (
        -(PX**2 - X**2 * kx * d1**2) * 2 * s * quad_sinc(4 * zx)
        - (PY**2 - Y**2 * ky * d1**2) * 2 * s * quad_sinc(4 * zy)
        - 2 * X * PX * d1 * quad_cosc(4 * zx)
        - 2 * Y * PY * d1 * quad_cosc(4 * zy)
        + 2
        * (
            X * PX * d1
            + Y * PY * d1
            - (PX**2 + PY**2) * s
            - (X**2 * kx + Y**2 * ky) * d1**2 * s
        )
    )
    t_out = t0 + (-1 + _BETA * PT) / (8 * _BETA * d1**3) * sum_terms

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
    mirrors="src/elements/ChrQuad.H operator() (chromatic quadrupole; cos/sinc of (g/delta1)*s^2)",
)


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
