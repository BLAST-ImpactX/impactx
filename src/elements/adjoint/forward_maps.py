#!/usr/bin/env python3
"""The symbolic side of the element forward maps of ImpactX.

The forward maps themselves are not written here: cxx_frontend.py translates them
from the C++ pushers in ``src/elements/<Name>.H``, the single source of the physics.
This module defines what the translation produces and the VJP generator
(generate_adjoints.py) consumes:

* the phase-space symbols and the map container ``ElementMap``
* the SymPy counterparts of the C++ helper functions the pushers call, with their
  derivatives (the function families, e.g. ``quad_functions``)

Three checks cover the translated maps: (1) ``validate.py`` compares the symbolic
VJP with central finite differences of the symbolic map, which checks the
differentiation; (2) ``test_forward_map_parity`` in
``tests/python/test_adjoint_generator.py`` compares the values of each translated map
(40 digits) and of the compiled C++ push on the same particles, within a few eps;
(3) the ``gradcheck`` tests in ``tests/python/test_adjoint.py`` compare the generated
VJPs with finite differences of the compiled C++ push.

Conventions
-----------
* Phase-space order is ``[x, y, t, px, py, pt]`` (matches ``RealSoA``).
* The differentiable parameters are the element's stored float members, named by its
  ``adjoint_param_names``, so parameter gradients map 1:1 to its Python properties.
* Only the forward map is needed: the backward pass recovers the primal with the
  element's own C++ inverse push (``reverse()`` + ``push``).
"""

from __future__ import annotations

import dataclasses
import math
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

# the energy of the reference particle, refpart.pt (= -gamma), as the maps read it,
# and its gradient slot in ElementMap.energy_view
REFERENCE_ENERGY = sp.Symbol("refpart_pt", real=True)
REFERENCE_ENERGY_SLOT = "refpart.pt"

# the constants of ablastr/constant.H that the element code reads, by their qualified
# C++ name: the name of their symbol and their value (for the validation). The
# generated code reads them by the same name, so it computes with the same values.
NAMED_CONSTANTS = {
    "ablastr::constant::math::pi": ("const_pi", math.pi),
    "ablastr::constant::SI::c": ("const_c", 299792458.0),
}

# the inputs of the maps of an integrator (src/particles/integrators/Integrators.H)
# besides the phase space: the step size of the map and the independent variable
TAU = sp.Symbol("tau", real=True)
ZEVAL = sp.Symbol("zeval", real=True)

#: the step-size coefficients c_k of one step of the integrators, tau_k = c_k * dz, in
#: the order of their maps (each step is palindromic). The same values as the
#: symp*_steps functions of Integrators.H: they generate the Python reference
#: integration that validates the adjoint integrators.
_W6 = (
    sp.Float("1.31518632068391121888424973", 30),
    sp.Float("-1.17767998417887100694641568", 30),
    sp.Float("0.23557321335935813368479318", 30),
    sp.Float("0.78451361047755726381949763", 30),
)
_ALPHA4 = sp.Float("-0.2599210498948732", 30)


def integrator_steps(order: int) -> list[tuple[int, sp.Expr]]:
    """The maps of one step of the integrator of an order: (map number, c_k)."""
    if order == 4:
        c2 = 1 / (1 + _ALPHA4)
        c1 = c2 / 2
        c3 = _ALPHA4 * c1
        c4 = (_ALPHA4 - 1) * c2
        half = [(1, c1), (2, c2), (1, c3), (2, c4)]
    elif order == 6:
        w0, w1, w2, w3 = _W6
        half = [
            (1, w3 / 2),
            (2, w3),
            (1, (w3 + w2) / 2),
            (2, w2),
            (1, (w2 + w1) / 2),
            (2, w1),
            (1, (w1 + w0) / 2),
            (2, w0),
        ]
    else:
        half = [(1, sp.Rational(1, 2)), (2, sp.Integer(1))]
    return half + half[-2::-1]


@dataclass
class Integration:
    """The integration of an element whose operator() pushes with an integrator of
    Integrators.H, e.g. ``integrators::symp_integrate_particle(particle, zin, zout,
    nsteps, m_int_order, refpart, *this)``.

    The phase space enters the integration as a vector; its maps (``map1``, ``map2``)
    advance the vector and the independent variable ``zeval`` by a step ``tau``.
    """

    #: the C++ integrator, e.g. "symp_integrate_particle"
    call: str
    #: the phase-space names of the entries of the integrated vector, in order, e.g.
    #: ["x", "px", "y", "py", "t", "pt"]
    entries: list[str]
    #: the bounds of the integration and their C++ expressions in the element
    zin: sp.Expr
    zout: sp.Expr
    cxx_zin: str
    cxx_zout: str
    #: the C++ expressions of the number of steps and of the order of the integrator
    cxx_nsteps: str
    cxx_order: str
    #: the orders the element's integrator can take
    orders: tuple[int, ...]
    #: the maps: name -> outputs {"particle": 6 expressions, "zeval": expression} of
    #: the inputs: the entries' PHASE symbols, TAU and ZEVAL
    maps: dict[str, dict] = field(default_factory=dict)

    @property
    def entry_symbols(self) -> list[sp.Symbol]:
        """The PHASE symbols of the entries of the integrated vector."""
        names = ["x", "y", "t", "px", "py", "pt"]
        return [PHASE[names.index(n)] for n in self.entries]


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
    #: constant symbols bound to cached members -> their definitions in terms of the
    #: other constants (consistent values for numerical checks)
    definitions: dict[sp.Symbol, sp.Expr] = field(default_factory=dict)
    #: the C++ code the map is translated from, for the generated-file header
    source: str = ""
    #: the values of the settings (enum and bool members) the map reads that the VJP
    #: covers, one {symbol name: value} per combination; [{}] if it reads none
    settings_cases: list[dict[str, int]] = field(default_factory=lambda: [{}])
    #: does the map compute with complex values (amrex::GpuComplex)?
    complex_values: bool = False
    #: the integration, for an element that pushes with an integrator; forward() is
    #: then not available (the integration has a runtime number of steps), and the VJP
    #: consists of the VJPs of the integrator's maps
    integration: Integration | None = None
    #: the constant symbols of the map that depend on the reference energy (cached
    #: members, reference-particle accessors like refpart.beta()) -> their definitions
    #: in terms of REFERENCE_ENERGY and of constants that do not depend on it
    energy_definitions: dict[sp.Symbol, sp.Expr] = field(default_factory=dict)
    #: the reference energy after the push of the reference particle, in terms of the
    #: reference particle before it (REFERENCE_ENERGY), the parameters and constants;
    #: None if the push leaves it unchanged
    reference_energy: sp.Expr | None = None

    @property
    def gpu_class(self) -> str:
        """The element's GPU type, e.g. "DriftGPU", which holds the kernel members."""
        return f"{self.name}GPU"

    def energy_view(self) -> ElementMap | None:
        """The map as a function of the reference energy: REFERENCE_ENERGY is one more
        parameter, the last, in the slot REFERENCE_ENERGY_SLOT, and the constants that
        depend on it are replaced by their definitions. None if the map does not
        depend on the reference energy."""

        def explicit(e):
            return e.xreplace(self.energy_definitions)

        exprs = []
        if self.integration is None:
            fwd = {k: explicit(e) for k, e in self.forward().items()}
            exprs = list(fwd.values())
            integration = None
        else:
            maps = {
                name: {
                    "particle": [explicit(e) for e in outputs["particle"]],
                    "zeval": explicit(outputs["zeval"]),
                }
                for name, outputs in self.integration.maps.items()
            }
            exprs = [o for outputs in maps.values() for o in outputs["particle"]]
            exprs += [outputs["zeval"] for outputs in maps.values()]
            integration = dataclasses.replace(self.integration, maps=maps)
            bounds = (self.integration.zin, self.integration.zout)
            if any(REFERENCE_ENERGY in explicit(b).free_symbols for b in bounds):
                raise ValueError(
                    f"{self.name}: the bounds of the integration depend on the "
                    "reference energy"
                )
        symbols = set().union(*(e.free_symbols for e in exprs))
        if REFERENCE_ENERGY not in symbols:
            return None
        params = [*self.params, (REFERENCE_ENERGY_SLOT, REFERENCE_ENERGY)]
        inputs = set(PHASE) | {s for _, s in params} | {NSLICE, TAU, ZEVAL}
        return dataclasses.replace(
            self,
            params=params,
            const_syms=sorted(symbols - inputs, key=str),
            forward=(lambda: fwd) if integration is None else self.forward,
            integration=integration,
            definitions={
                s: d
                for s, d in self.definitions.items()
                if s not in self.energy_definitions
            },
            energy_definitions={},
        )


# ---------------------------------------------------------------------------
# Complex values (amrex::GpuComplex)
# ---------------------------------------------------------------------------
#
# A complex value is a SymPy expression with I. Its real and imaginary parts are Re and
# Im, not sympy.re and sympy.im, which expand their argument into real expressions
# (polar forms with atan2): the generated code evaluates the complex expression with
# amrex::GpuComplex, as the C++ push does. The variables of the derivatives (the phase
# space and the parameters) are real, so the derivative of a part is the part of the
# derivative.


class Re(sp.Function):
    """The real part of a complex value (``.m_real`` of an amrex::GpuComplex)."""

    nargs = 1

    @classmethod
    def eval(cls, arg):
        if arg.is_extended_real:
            return arg
        if arg.is_number:
            return sp.re(arg)
        return None

    def _eval_is_extended_real(self):
        return True

    def _eval_derivative(self, s):
        if not s.is_extended_real:
            raise ValueError(f"Re: derivative by the non-real {s}")
        return Re(sp.diff(self.args[0], s))


class Im(sp.Function):
    """The imaginary part of a complex value (``.m_imag`` of an amrex::GpuComplex)."""

    nargs = 1

    @classmethod
    def eval(cls, arg):
        if arg.is_extended_real:
            return sp.Integer(0)
        if arg.is_number:
            return sp.im(arg)
        return None

    def _eval_is_extended_real(self):
        return True

    def _eval_derivative(self, s):
        if not s.is_extended_real:
            raise ValueError(f"Im: derivative by the non-real {s}")
        return Im(sp.diff(self.args[0], s))


# ---------------------------------------------------------------------------
# Focusing functions (src/elements/mixin/quad_functions.H)
# ---------------------------------------------------------------------------
#
# Entire "focusing functions" of z = K*s^2 (K>0 focus, K<0 defocus, K=0 drift):
#   quad_cosc(z) = cos(sqrt z) / cosh(sqrt -z),  with  d/dz = -quad_sinc(z)/2
#   quad_sinc(z) = sin(sqrt z)/sqrt z / ...,      with  d/dz =  quad_dsinc(z)
# The C++ pushers evaluate them with quad_functions(z), whose fields C, S, dS are
# these three functions; the generated VJP calls the same helper.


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

    The C++ helper ``cxx`` returns a struct with a field per member. The front end
    translates the fields of a helper call to the member functions; the generator
    replaces all member applications with one argument by one call of the helper.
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

#: all function families the front end translates and the generator groups
FUNCTION_FAMILIES: list[FunctionFamily] = [QUAD_FUNCTIONS]
