#!/usr/bin/env python3
"""C++ code printer for the ImpactX adjoint (VJP) generator.

Subclasses SymPy's C99 printer to emit code that matches the hand-written
element pushers in ``src/elements/*.H``:

* integer powers ``x**2`` / ``x**3`` become ``(x)*(x)`` / ``(x)*(x)*(x)``
  instead of ``pow(x, 2)`` (matches ``amrex::Math::powi<>`` usage; faster and
  numerically better, especially in single precision),
* ``x**-1`` becomes ``1.0/(x)``; half-integer powers map to ``sqrt``,
* transcendental functions (``sin``, ``cos``, ``sinh``, ``cosh``, ``sqrt``) are
  emitted *unqualified* so they bind via ``using namespace std;`` and ADL for
  the SIMD register type ``T_Real`` (the forward pushers do the same).

The emitted expressions are assigned to ``T_Real`` variables, so the integer
literals printed here (e.g. ``0.5``) participate in ``T_Real`` arithmetic.
"""

from __future__ import annotations

import sympy as sp
from sympy.printing.c import C99CodePrinter


class CxxPrinter(C99CodePrinter):
    """Emit ImpactX-style C++ for VJP expressions."""

    def __init__(self) -> None:
        # Map the focusing special functions to their C++ helper names (defined in
        # src/elements/mixin/quad_functions.H). Any occurrence not already replaced
        # by a cached member is emitted as a direct call.
        user_functions = {
            "quad_cosc": "quad_cosc",
            "quad_sinc": "quad_sinc",
            "quad_dsinc": "quad_dsinc",
        }
        # keep names like sqrt/sin/cos unqualified (no std::) for SIMD/ADL
        super().__init__(settings={"user_functions": user_functions})

    def _print_Abs(self, expr: sp.Expr) -> str:
        # scalar abs of an element parameter (e.g. |m_kx| from the sign(k)*sqrt|k|
        # convention); unqualified so the in-kernel `using namespace std` resolves it
        # (std::abs, overloaded for float/double)
        return f"abs({self._print(expr.args[0])})"

    def _print_Pow(self, expr: sp.Pow) -> str:
        base, exp = expr.base, expr.exp

        # small positive integer powers -> repeated multiplication
        if exp.is_Integer:
            n = int(exp)
            b = self.parenthesize(base, sp.printing.precedence.PRECEDENCE["Atom"])
            if n == 0:
                return "1.0"
            if n == 1:
                return b
            # parenthesize the whole product so it stays a single primary expression
            # (e.g. as a denominator factor in a Mul: a/(b*b), not a/b*b)
            if n in (2, 3, 4):
                return "(" + "*".join([b] * n) + ")"
            if n == -1:
                return f"1.0/({self._print(base)})"
            if n in (-2, -3, -4):
                return f"(1.0/({'*'.join([b] * (-n))}))"

        # half-integer powers -> sqrt
        if exp == sp.Rational(1, 2):
            return f"sqrt({self._print(base)})"
        if exp == sp.Rational(-1, 2):
            return f"1.0/sqrt({self._print(base)})"
        if exp == sp.Rational(3, 2):
            # one primary expression, like the integer powers (a/((b)*sqrt(b)))
            b = self._print(base)
            return f"(({b})*sqrt({b}))"
        if exp == sp.Rational(-3, 2):
            b = self._print(base)
            return f"1.0/(({b})*sqrt({b}))"

        # fall back to pow() for anything exotic
        return super()._print_Pow(expr)

    def _print_Rational(self, expr: sp.Rational) -> str:
        # emit as a floating-point ratio, e.g. 1/2 -> 0.5
        p, q = int(expr.p), int(expr.q)
        if q == 1:
            return f"{p}.0"
        return f"{p}.0/{q}.0"


def cxx(expr) -> str:
    """Convenience: print a single SymPy expression as C++."""
    return CxxPrinter().doprint(expr)
