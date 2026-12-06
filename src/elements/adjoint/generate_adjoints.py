#!/usr/bin/env python3
"""Generate per-element VJP (adjoint) kernels for ImpactX.

For each element with a VJP (an element ``<Name>GPU`` that declares
``adjoint_param_names``), this translates the C++ push to a SymPy forward map
(``cxx_frontend.py``) and derives:

* the **state cotangent** ``g_in = J^T g_out`` (J of the forward map), and
* the **parameter gradients** ``grad_p = sum_j g_out_j d(out_j)/d(p)`` for every
  differentiable float member ``p``,

both evaluated at the element INPUT primal. The primal itself is recovered with the
element's own C++ inverse push (``reverse()`` + ``push``), so no inverse is generated.

It CSE-reduces them and emits the out-of-line definitions of the element's
templated ``phasespace_adjoint`` (and a trivial identity-spin ``spin_and_phasespace_adjoint``
where applicable) into
``src/elements/<Name>_adjoint.H``. The file is guarded by ``#ifdef ImpactX_ADJOINT``
and included unconditionally at the bottom of the element header.

Usage
-----
    python generate_adjoints.py --write     # (re)write the *_adjoint.H files
    python generate_adjoints.py --check     # regenerate to temp & diff vs checked-in
    python generate_adjoints.py --validate  # finite-difference validation only

The translation reads the element headers with the compile flags of a configured CPU
build: ``--compile-commands <build>/compile_commands.json`` (default: ``build/`` in
the source tree; CMake exports it with ``ImpactX_ADJOINT``).

The generated headers are checked in (SymPy and libclang are dev/CI-only
dependencies, see requirements.txt, never build or runtime dependencies), mirroring
the ``.pyi`` stub workflow.
"""

from __future__ import annotations

import argparse
import difflib
import sys
from pathlib import Path

import sympy as sp
from cxx_printer import CxxPrinter, SquareRoot
from forward_maps import (
    FUNCTION_FAMILIES,
    NSLICE,
    PHASE,
    TAU,
    ZEVAL,
    ElementMap,
    Im,
    Re,
)
from validate import validate_all

# elements/ directory (two levels up from this file: src/elements/adjoint/ -> src/elements/)
ELEMENTS_DIR = Path(__file__).resolve().parent.parent
# the source tree, and its default build directory
REPO = ELEMENTS_DIR.parent.parent
DEFAULT_COMPILE_COMMANDS = REPO / "build" / "compile_commands.json"


def load_elements(compile_commands=DEFAULT_COMPILE_COMMANDS) -> list[ElementMap]:
    """The forward maps of all elements with a VJP, translated from the C++."""
    from cxx_frontend import element_maps

    if not Path(compile_commands).is_file():
        raise FileNotFoundError(
            f"{compile_commands} not found: configure a CPU build with "
            "-DImpactX_ADJOINT=ON (it exports compile_commands.json) and pass "
            "--compile-commands <build>/compile_commands.json"
        )
    return element_maps(Path(compile_commands), REPO)


PHASE_NAMES = ["x", "y", "t", "px", "py", "pt"]
COT_NAMES = ["gx", "gy", "gt", "gpx", "gpy", "gpt"]
G_OUT = sp.symbols("gx_out gy_out gt_out gpx_out gpy_out gpt_out", real=True)


def _cxx_subs(expr: sp.Expr, el: ElementMap) -> sp.Expr:
    """Replace constant/param symbols with symbols named by their C++ binding."""
    subs = {}
    for name, cxx in el.cxx_bindings.items():
        # cover the symbol regardless of its declared assumptions (real / positive /
        # nonnegative are distinct SymPy objects but bind to the same C++ member)
        for assume in ({"real": True}, {"positive": True}, {"nonnegative": True}):
            subs[sp.Symbol(name, **assume)] = sp.Symbol(cxx, real=True)
    # NSLICE may be positive-typed
    if "nslice" in el.cxx_bindings:
        subs[NSLICE] = sp.Symbol(el.cxx_bindings["nslice"], real=True)
    return expr.xreplace(subs)


def _is_half_integer(exp: sp.Expr) -> bool:
    return exp.is_Rational and exp.q == 2


def _share_square_roots(exprs: list[sp.Expr]) -> list[sp.Expr]:
    """Write the half-integer powers of a base as integer powers times one sqrt.

    CSE shares b**(1/2) with b**(-1/2), but not with b**(3/2) or b**(5/2): SymPy keeps
    each as a power of its own, which prints its own sqrt. For every base raised to
    half-integer powers of two or more magnitudes, this writes b**(+-(n + 1/2)) as
    (b**n * SquareRoot(b))**(+-1), so that CSE evaluates sqrt(b) once. The other
    bases keep their powers.
    """
    magnitudes = {}
    for e in exprs:
        for power in e.atoms(sp.Pow):
            if _is_half_integer(power.exp):
                magnitudes.setdefault(power.base, set()).add(abs(power.exp))
    shared = {b for b, m in magnitudes.items() if len(m) > 1}
    if not shared:
        return exprs

    def rewrite(e):
        if e.is_Atom:
            return e
        args = [rewrite(a) for a in e.args]
        if isinstance(e, sp.Pow) and e.base in shared and _is_half_integer(e.exp):
            base = args[0]
            power = base ** ((abs(e.exp.p) - 1) // 2) * SquareRoot(base)
            return power if e.exp > 0 else 1 / power
        return e if args == list(e.args) else e.func(*args)

    return [rewrite(e) for e in exprs]


def _emit_cse_block(
    pairs, printer, counter, indent="    ", real_type="T_Real", varying=None
):
    """CSE a list of (lhs, expr) and return C++ lines (temps + assignments).

    ``lhs`` is either a target string (e.g. "x", "gpx = ", "grad_ds += ") with the
    operator already attached, paired with the rhs expr.

    ``varying``: the symbols that differ per particle. If given, a temporary that
    depends on none of them is a scalar (amrex::ParticleReal), the others real_type
    (e.g. a SIMD register).
    """
    exprs = _share_square_roots([e for _, e in pairs])
    repl, reduced = sp.cse(exprs, symbols=counter, optimizations="basic", order="none")
    lines = []
    varying = None if varying is None else set(varying)
    for sym, sub in repl:
        # a condition (e.g. on an enum setting) is a bool
        condition = (
            sp.core.relational.Relational,
            sp.logic.boolalg.BooleanFunction,
            sp.logic.boolalg.BooleanAtom,
        )
        kind = "bool" if isinstance(sub, condition) else real_type
        if varying is not None and kind == real_type:
            if sub.free_symbols & varying:
                varying.add(sym)
            else:
                kind = "amrex::ParticleReal"
        lines.append(f"{indent}{kind} const {sym} = {printer.doprint(sub)};")
    for (lhs, _), e in zip(pairs, reduced):
        lines.append(f"{indent}{lhs}{printer.doprint(e)};")
    return lines


def _emit_block(
    pairs,
    printer,
    counter,
    indent,
    real_type,
    families=FUNCTION_FAMILIES,
    varying=None,
):
    """Emit a CSE block, evaluating each function family once per distinct argument.

    All member applications with one argument (e.g. C(z), S(z), dS(z)) become the fields
    of one call of the family's C++ helper. The arguments are emitted first (their own
    CSE block), then the helper calls, then the expressions using their fields.

    ``varying``: see _emit_cse_block; a helper call of a scalar argument is scalar too.
    """
    members = {f: family for family in families for f in family.members}
    apps = set()
    for _, e in pairs:
        apps |= e.atoms(*members) if members else set()
    if not apps:
        return _emit_cse_block(
            pairs, printer, counter, indent, real_type, varying=varying
        )

    # one fused evaluation per (family, argument), in a deterministic order
    keys = sorted(
        {(families.index(members[type(app)]), app.args[0]) for app in apps},
        key=lambda k: (k[0], sp.default_sort_key(k[1])),
    )

    def arg_type(arg):
        if varying is not None and not (arg.free_symbols & set(varying)):
            return "amrex::ParticleReal"
        return real_type

    arg_pairs = [
        (f"{arg_type(arg)} const fz_{n} = ", arg) for n, (_, arg) in enumerate(keys)
    ]
    lines = _emit_cse_block(
        arg_pairs, printer, counter, indent, real_type, varying=varying
    )
    subs = {}
    scalar_fields = set()
    for n, (fi, arg) in enumerate(keys):
        family = families[fi]
        lines.append(f"{indent}auto const f_{n} = {family.cxx}(fz_{n});")
        for f, field in family.members.items():
            subs[f(arg)] = sp.Symbol(f"f_{n}.{field}", real=True)
            if arg_type(arg) != real_type:
                scalar_fields.add(subs[f(arg)])
    fused = [(lhs, e.xreplace(subs)) for lhs, e in pairs]
    if varying is not None:
        varying = set(varying) | ({s for s in subs.values()} - scalar_fields)
    return lines + _emit_cse_block(
        fused, printer, counter, indent, real_type, varying=varying
    )


# symbols that differ per particle: the input phase space and the output cotangents
_PARTICLE_SYMBOLS = frozenset(PHASE) | frozenset(G_OUT)


def _is_complex(expr) -> bool:
    """Does the expression have a complex value (an amrex::GpuComplex)?"""
    if isinstance(expr, (Re, Im)):
        return False
    if expr is sp.I:
        return True
    return any(_is_complex(a) for a in expr.args)


class _Hoister:
    """Replace element-uniform subexpressions by named per-slice constants.

    An element slice evaluates its VJP for every particle, but many subexpressions
    depend only on the element parameters and the reference particle (e.g. the
    focusing functions of k*s^2). Like the forward pass, which caches these in
    compute_constants(), such subexpressions are computed once per slice
    (``adjoint_constants``) and read by the per-particle kernel (``adjc.u_<n>``).

    Maximal uniform subtrees are hoisted; for products and sums, the uniform factors
    and terms are grouped into one constant (e.g. k*s**2 of k*s**2*x). The constants
    are real: uniform complex values stay in the per-particle code.

    ``varying``: the symbols that are not uniform over a slice; by default the phase
    space and the cotangents. The maps of an integrator also vary with their step
    size and the independent variable.
    """

    def __init__(self, varying=_PARTICLE_SYMBOLS):
        self.constants = {}  # uniform expr -> constant symbol, in creation order
        #: the symbols that are not uniform over a slice
        self.varying = frozenset(varying)

    def _hoistable(self, expr: sp.Expr) -> bool:
        """Can this expression be a per-slice constant (uniform and real)?"""
        return not (expr.free_symbols & self.varying) and not _is_complex(expr)

    def _constant(self, expr: sp.Expr) -> sp.Expr:
        if expr.is_Atom:
            return expr  # numbers and single (member) symbols are read directly
        if expr not in self.constants:
            self.constants[expr] = sp.Symbol(f"adjc.u_{len(self.constants)}", real=True)
        return self.constants[expr]

    def __call__(self, expr: sp.Expr) -> sp.Expr:
        if self._hoistable(expr):
            return self._constant(expr)
        if expr.is_Atom:
            return expr  # a per-particle symbol or the imaginary unit
        if isinstance(expr, (sp.Add, sp.Mul)):
            uniform = [a for a in expr.args if self._hoistable(a)]
            varying = [self(a) for a in expr.args if not self._hoistable(a)]
            if uniform:
                varying.append(self._constant(expr.func(*uniform)))
            return expr.func(*varying)
        return expr.func(*(self(a) for a in expr.args))


def _build(el: ElementMap):
    """Return (cotangent_grad_pairs, used_phase_names, constants) for emission.

    ``constants`` maps each hoisted element-uniform expression to its symbol.

    The VJP is evaluated at the element INPUT primal, which the caller recovers
    beforehand with the element's own inverse push (``reverse()`` + ``push``).
    """
    fwd = el.forward()
    out_exprs = [fwd[k] for k in PHASE_NAMES]

    # state cotangents g_in = J^T g_out (functions of the INPUT primal)
    g_in = [
        sum(G_OUT[j] * sp.diff(out_exprs[j], PHASE[i]) for j in range(6))
        for i in range(6)
    ]

    # parameter gradients (functions of the INPUT primal)
    g_par = [
        (name, sum(G_OUT[j] * sp.diff(out_exprs[j], p) for j in range(6)))
        for (name, p) in el.params
    ]

    g_in = [_cxx_subs(e, el) for e in g_in]
    g_par = [(name, _cxx_subs(e, el)) for name, e in g_par]

    # cotangent + grad assignments: skip g_in components equal to their g_out
    cg_pairs = []
    for i, e in enumerate(g_in):
        if e == G_OUT[i]:
            continue  # unchanged: the variable already holds g_out
        cg_pairs.append((f"{COT_NAMES[i]} = ", e))
    for idx, (name, e) in enumerate(g_par):
        if e == 0:
            continue
        cg_pairs.append((f"grad_params[{idx}] += ", e))

    # element-uniform subexpressions -> per-slice constants
    hoist = _Hoister()
    cg_pairs = [(lhs, hoist(e)) for lhs, e in cg_pairs]

    # which input phase-space components the VJP reads (the rest are unused)
    free = set().union(*(e.free_symbols for _, e in cg_pairs)) if cg_pairs else set()
    free_names = {sym.name for sym in free}
    used_phase = {n for n in PHASE_NAMES if n in free_names}

    return cg_pairs, used_phase, hoist.constants


def _signature(
    el: ElementMap,
    method: str,
    spin: bool,
    used_phase,
    writes_grads: bool = True,
    used_cotangents=COT_NAMES,
) -> str:
    C = "T_Real const & AMREX_RESTRICT"
    R = "T_Real & AMREX_RESTRICT"
    unused = "[[maybe_unused]] "
    args = [f"{'' if n in used_phase else unused}{C} {n}" for n in PHASE_NAMES]
    if spin:
        args += [f"{unused}{C} sx", f"{unused}{C} sy", f"{unused}{C} sz"]
    args += [f"{'' if n in used_cotangents else unused}{R} {n}" for n in COT_NAMES]
    if spin:
        args += [f"{unused}{R} gsx", f"{unused}{R} gsy", f"{unused}{R} gsz"]
    if el.params:
        # unused if every parameter gradient is zero (e.g. LinearMap's ds)
        args.append(
            f"{'' if writes_grads else unused}T_Real * AMREX_RESTRICT grad_params"
        )
    args.append(
        f"[[maybe_unused]] mixin::AdjointConstants<{el.gpu_class}> const & AMREX_RESTRICT adjc"
    )
    args.append("[[maybe_unused]] T_IdCpu const & AMREX_RESTRICT idcpu")
    args.append("[[maybe_unused]] RefPart const & AMREX_RESTRICT refpart")
    # build the comma-separated list cleanly
    arg_block = ",\n        ".join(args)
    return (
        f"    template<typename T_Real, typename T_IdCpu>\n"
        f"    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE\n"
        f"    void {el.gpu_class}::{method} (\n        {arg_block}\n    ) const"
    )


def _header_begin(el: ElementMap, printer, constants, includes) -> list[str]:
    """The generated header up to and with adjoint_constants: the per-slice constants
    of the VJP."""
    const_temp_type = "auto" if el.complex_values else "amrex::ParticleReal"
    out = []
    out.append(
        "/* THIS FILE IS AUTO-GENERATED by src/elements/adjoint/generate_adjoints.py"
    )
    out.append(" * DO NOT EDIT. Regenerate with: python generate_adjoints.py --write")
    out.append(f" * Generated from: {el.source}")
    out.append(" *")
    out.append(" * Per-element vector-Jacobian product (reverse-mode AD / adjoint).")
    out.append(" * License: BSD-3-Clause-LBNL")
    out.append(" */")
    out.append(f"#ifndef IMPACTX_{el.name.upper()}_ADJOINT_H")
    out.append(f"#define IMPACTX_{el.name.upper()}_ADJOINT_H")
    out.append("")
    out.append(
        "// push_all_adjoint<> declaration + the explicit-instantiation control macros"
    )
    out.append(
        "// (IMPACTX_PUSH_ADJOINT_{EXTERN_TEMPLATE,INSTANTIATE}; empty unless ImpactX_ADJOINT)."
    )
    out.append(
        "// Included unconditionally so the matching INSTANTIATE in the element .cpp resolves"
    )
    out.append("// even when ImpactX_ADJOINT is off.")
    out.append('#include "particles/PushAdjoint.H"')
    out.append("")
    out.append("#ifdef ImpactX_ADJOINT")
    out.append("")
    for inc in includes:
        out.append(f'#include "{inc}"')
    if includes:
        out.append("")
    # the per-slice constants: one member per hoisted element-uniform expression
    out.append("namespace impactx::elements::mixin")
    out.append("{")
    out.append(
        "    /** Element-uniform parts of the VJP of "
        + el.name
        + ", computed once per slice."
    )
    out.append("     *")
    out.append(
        "     * Filled by @c "
        + el.gpu_class
        + "::adjoint_constants from the prepared forward element"
    )
    out.append("     * and its reference particle; read by the per-particle kernel.")
    out.append("     */")
    out.append("    template<>")
    out.append(f"    struct AdjointConstants<{el.gpu_class}>")
    out.append("    {")
    for expr, sym in constants.items():
        member = sym.name.removeprefix("adjc.")
        out.append(
            f"        amrex::ParticleReal {member};  //!< {printer.doprint(expr)}"
        )
    out.append("    };")
    out.append("} // namespace impactx::elements::mixin")
    out.append("")
    out.append("namespace impactx::elements")
    out.append("{")

    # per-slice constants, computed once from the prepared forward element
    out.append("    /** Compute the element-uniform parts of the VJP, once per slice.")
    out.append("     *")
    out.append(
        "     * Call on the element prepared for the forward push (compute_constants at"
    )
    out.append(
        "     * the slice-exit reference particle), with that reference particle."
    )
    out.append("     */")
    out.append(f"    inline mixin::AdjointConstants<{el.gpu_class}>")
    out.append(f"    {el.gpu_class}::adjoint_constants (")
    out.append("        [[maybe_unused]] RefPart const & AMREX_RESTRICT refpart")
    out.append("    ) const")
    out.append("    {")
    const_pairs = [(f"{sym.name} = ", expr) for expr, sym in constants.items()]
    const_lines = _emit_block(
        const_pairs,
        printer,
        sp.numbered_symbols("cse_"),
        indent="        ",
        real_type=const_temp_type,
    )
    out.append("        using namespace amrex::literals; // for _prt")
    out.append("        using namespace std;")
    if any("Complex(" in line for line in const_lines):
        out.append("        using Complex = amrex::GpuComplex<amrex::ParticleReal>;")
    out.append("")
    out.append(f"        mixin::AdjointConstants<{el.gpu_class}> adjc;")
    out.extend(const_lines)
    out.append("        return adjc;")
    out.append("    }")
    out.append("")
    return out


def _header_end(el: ElementMap) -> list[str]:
    """The end of the generated header."""
    out = []
    out.append("")
    out.append("} // namespace impactx::elements")
    out.append("")
    out.append("// declare the per-element push_all_adjoint<> instantiation")
    out.append(
        f"// (defined once in {el.name}.cpp via IMPACTX_PUSH_ADJOINT_INSTANTIATE)"
    )
    out.append(
        f"IMPACTX_PUSH_ADJOINT_EXTERN_TEMPLATE(impactx::elements::{el.gpu_class})"
    )
    out.append("")
    out.append("#endif // ImpactX_ADJOINT")
    out.append(f"#endif // IMPACTX_{el.name.upper()}_ADJOINT_H")
    out.append("")
    return out


def generate_header(el: ElementMap) -> str:
    if el.integration is not None:
        return _generate_integrated_header(el)
    printer = CxxPrinter(complex_values=el.complex_values)
    counter = sp.numbered_symbols("cse_")
    cg_pairs, used_phase, constants = _build(el)
    # temporaries: complex or real, as C++ deduces it for an element with complex values
    temp_type = "auto" if el.complex_values else "T_Real"

    out = _header_begin(el, printer, constants, el.extra_includes)
    out.append("    /** Per-particle VJP of " + el.name + ".")
    out.append("     *")
    out.append(
        "     * The phase-space args are the element INPUT primal, recovered beforehand by"
    )
    out.append(
        "     * the element's own inverse push (no tape); the g* cotangents enter as the"
    )
    out.append(
        "     * OUTPUT adjoint and leave as the INPUT adjoint (J^T g); grad_params"
    )
    out.append("     * accumulate the per-particle parameter gradients (+=).")
    out.append("     */")
    writes_grads = any(lhs.startswith("grad_params") for lhs, _ in cg_pairs)
    # the cotangents the VJP reads or sets (an unchanged one, e.g. of a thin
    # element's t, keeps its value)
    read = set().union(*(e.free_symbols for _, e in cg_pairs)) if cg_pairs else set()
    used_cotangents = {
        n
        for i, n in enumerate(COT_NAMES)
        if G_OUT[i] in read or any(lhs == f"{n} = " for lhs, _ in cg_pairs)
    }
    out.append(
        _signature(
            el,
            "phasespace_adjoint",
            spin=False,
            used_phase=used_phase,
            writes_grads=writes_grads,
            used_cotangents=used_cotangents,
        )
    )
    vjp_lines = _emit_block(cg_pairs, printer, counter, "        ", temp_type)
    out.append("    {")
    out.append("        using namespace amrex::literals; // for _prt")
    out.append("        using namespace std; // unqualified math for SIMD ADL")
    if any("Complex(" in line for line in vjp_lines):
        out.append("        using Complex = amrex::GpuComplex<T_Real>;")
    out.append("")
    out.append(
        "        // read output cotangents into locals (avoid in-place aliasing)"
    )
    for i, n in enumerate(COT_NAMES):
        if G_OUT[i] in read:
            out.append(f"        T_Real const {G_OUT[i]} = {n};")
    out.append("")
    out.append(
        "        // input-state cotangents J^T g_out, and parameter gradients (+=)"
    )
    out.extend(vjp_lines)
    out.append("    }")

    if el.spin == "identity":
        out.append("")
        out.append(
            "    /** Spin is unaffected by "
            + el.name
            + ": forward to the phase-space VJP,"
        )
        out.append("     *  leaving the spin cotangents (gsx,gsy,gsz) untouched. */")
        out.append(
            _signature(
                el, "spin_and_phasespace_adjoint", spin=True, used_phase=used_phase
            )
        )
        out.append("    {")
        out.append("        // spin cotangents pass through unchanged")
        grad_args = "grad_params, " if el.params else ""
        out.append("        phasespace_adjoint(")
        out.append("            " + ", ".join(PHASE_NAMES) + ",")
        out.append("            " + ", ".join(COT_NAMES) + ",")
        out.append(f"            {grad_args}adjc, idcpu, refpart);")
        out.append("    }")

    out += _header_end(el)
    return "\n".join(out)


# the cotangents of the maps of an integrator besides the phase space: of zeval after a
# map, and of the bounds of the integration
GZ_OUT = sp.Symbol("gzeval_out", real=True)
G_ZIN, G_ZOUT = sp.symbols("g_zin g_zout", real=True)


def _build_integrated(el: ElementMap):
    """The VJPs of the maps of an element that pushes with an integrator, and the
    parameter gradients through the bounds of its integration.

    Returns ({map name: pairs}, bound pairs, constants, varying, cotangent symbols).
    The VJP of a map is evaluated at its INPUT, which the adjoint integrator
    (IntegratorsAdjoint.H) recovers with the inverse of the map.
    """
    integ = el.integration
    entries = integ.entry_symbols
    # cot(i) holds the cotangent of the vector entry i, e.g. gpx_out for px
    g_entries = [G_OUT[PHASE_NAMES.index(n)] for n in integ.entries]
    per_particle = frozenset(entries) | frozenset(g_entries) | {GZ_OUT, G_ZIN, G_ZOUT}
    # not uniform over a slice: the particles, and the step size and position of a map
    hoist = _Hoister(per_particle | {TAU, ZEVAL})

    maps = {}
    for name, outputs in integ.maps.items():
        outs = [*outputs["particle"], outputs["zeval"]]
        cots = [*g_entries, GZ_OUT]

        def vjp(var, outs=outs, cots=cots):
            return _cxx_subs(sum(c * sp.diff(o, var) for c, o in zip(cots, outs)), el)

        pairs = []
        for i, sym in enumerate(entries):
            e = vjp(sym)
            if e != g_entries[i]:  # unchanged: cot(i) already holds it
                pairs.append((f"cot({i + 1}) = ", e))
        e = vjp(ZEVAL)
        if e != GZ_OUT:
            pairs.append(("g_zeval = ", e))
        e = vjp(TAU)
        if e != 0:
            pairs.append(("g_tau += ", e))
        for idx, (_, p) in enumerate(el.params):
            e = vjp(p)
            if e != 0:
                pairs.append((f"grad_params[{idx}] += ", e))
        maps[name] = [(lhs, hoist(e)) for lhs, e in pairs]

    bounds = []
    for idx, (_, p) in enumerate(el.params):
        e = _cxx_subs(
            G_ZIN * sp.diff(integ.zin, p) + G_ZOUT * sp.diff(integ.zout, p), el
        )
        if e != 0:
            bounds.append((f"grad_params[{idx}] += ", hoist(e)))
    return maps, bounds, hoist.constants, per_particle, g_entries


def _maybe_unused(used: bool) -> str:
    return "" if used else "[[maybe_unused]] "


def _map_adjoint(el, name, pairs, printer, varying, g_entries) -> list[str]:
    """The definition of the VJP mapK_adjoint of the map mapK of an integrator."""
    entries = el.integration.entry_symbols
    read = set().union(*(e.free_symbols for _, e in pairs)) if pairs else set()
    sets_cot = any(lhs.startswith("cot(") for lhs, _ in pairs)
    reads_cot = any(g in read for g in g_entries)
    sets_gz = any(lhs.startswith("g_zeval") for lhs, _ in pairs)
    sets_tau = any(lhs.startswith("g_tau") for lhs, _ in pairs)
    writes_grads = any(lhs.startswith("grad_params") for lhs, _ in pairs)
    lines = _emit_block(
        pairs,
        printer,
        sp.numbered_symbols("cse_"),
        "        ",
        "T_Real",
        varying=varying,
    )
    adjc_type = f"mixin::AdjointConstants<{el.gpu_class}>"
    args = [
        f"{_maybe_unused(TAU in read)}amrex::ParticleReal const tau",
        f"{_maybe_unused(any(s in read for s in entries))}"
        "amrex::SmallVector<T_Real, 6, 1> const & AMREX_RESTRICT particle",
        f"{_maybe_unused(ZEVAL in read)}amrex::ParticleReal const zeval",
        f"{_maybe_unused(sets_cot or reads_cot)}"
        "amrex::SmallVector<T_Real, 6, 1> & AMREX_RESTRICT cot",
        f"{_maybe_unused(sets_gz or GZ_OUT in read)}T_Real & AMREX_RESTRICT g_zeval",
        f"{_maybe_unused(sets_tau)}T_Real & AMREX_RESTRICT g_tau",
        f"{_maybe_unused(writes_grads)}T_Real * AMREX_RESTRICT grad_params",
        f"[[maybe_unused]] {adjc_type} const & AMREX_RESTRICT adjc",
        "[[maybe_unused]] RefPart const & AMREX_RESTRICT refpart",
    ]
    out = [
        f"    /** The VJP of {name}, at its input (see IntegratorsAdjoint.H).",
        "     *",
        "     * @c cot and @c g_zeval enter as the cotangents of the output of the map and",
        "     * leave as those of its input; @c g_tau and the parameter gradients",
        "     * accumulate (+=).",
        "     */",
        "    template<typename T_Real>",
        "    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE",
        f"    void {el.gpu_class}::{name}_adjoint (",
        "        " + ",\n        ".join(args),
        "    ) const",
        "    {",
        "        using namespace amrex::literals; // for _prt",
        "        using namespace std; // unqualified math for SIMD ADL",
        "",
        "        // the input of the map, and the cotangents of its output",
    ]
    for i, sym in enumerate(entries):
        if sym in read:
            out.append(f"        T_Real const {sym} = particle({i + 1});")
    for i, g in enumerate(g_entries):
        if g in read:
            out.append(f"        T_Real const {g} = cot({i + 1});")
    if GZ_OUT in read:
        out.append(f"        T_Real const {GZ_OUT} = g_zeval;")
    out.append("")
    out.append(
        "        // the cotangents of its input, of tau, and parameter gradients (+=)"
    )
    out += lines
    out.append("    }")
    return out


def _integrated_phasespace_adjoint(el, bounds, printer, varying) -> list[str]:
    """The phase-space VJP of an element that pushes with an integrator: the adjoint
    integrator, which also recovers the input of the integration."""
    integ = el.integration
    read = set().union(*(e.free_symbols for _, e in bounds)) if bounds else set()
    names = integ.entries
    g_names = [COT_NAMES[PHASE_NAMES.index(n)] for n in names]
    bound_lines = _emit_block(
        bounds,
        printer,
        sp.numbered_symbols("cse_"),
        "        ",
        "T_Real",
        varying=varying,
    )
    order = [] if integ.call != "symp_integrate_particle" else [integ.cxx_order]
    call_args = [integ.cxx_zin, integ.cxx_zout, integ.cxx_nsteps, *order]
    phase = ",\n        ".join(f"T_Real & AMREX_RESTRICT {n}" for n in PHASE_NAMES)
    cots = ",\n        ".join(f"T_Real & AMREX_RESTRICT {n}" for n in COT_NAMES)
    out = [
        f"    /** Per-particle VJP of {el.name}.",
        "     *",
        "     * The phase-space args enter as the element OUTPUT primal and leave as its",
        "     * INPUT primal, which the adjoint integrator recovers with the inverse maps",
        "     * (no tape); the g* cotangents enter as the OUTPUT adjoint and leave as the",
        "     * INPUT adjoint (J^T g); grad_params accumulate the per-particle parameter",
        "     * gradients (+=).",
        "     */",
        "    template<typename T_Real, typename T_IdCpu>",
        "    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE",
        f"    void {el.gpu_class}::phasespace_adjoint (",
        f"        {phase},",
        f"        {cots},",
        "        T_Real * AMREX_RESTRICT grad_params,",
        f"        mixin::AdjointConstants<{el.gpu_class}> const & AMREX_RESTRICT adjc,",
        "        [[maybe_unused]] T_IdCpu const & AMREX_RESTRICT idcpu,",
        "        RefPart const & AMREX_RESTRICT refpart",
        "    ) const",
        "    {",
        "        using namespace amrex::literals; // for _prt",
        "        using namespace std; // unqualified math for SIMD ADL",
        "",
        "        // the integration of operator(), backward",
        f"        amrex::SmallVector<T_Real, 6, 1> particle{{{', '.join(names)}}};",
        f"        amrex::SmallVector<T_Real, 6, 1> cot{{{', '.join(g_names)}}};",
        f"        {_maybe_unused(G_ZIN in read)}T_Real g_zin = T_Real(0.0_prt);",
        f"        {_maybe_unused(G_ZOUT in read)}T_Real g_zout = T_Real(0.0_prt);",
        f"        integrators::{integ.call}_adjoint(",
        "            particle, cot, g_zin, g_zout, grad_params,",
        f"            {', '.join(call_args)}, refpart, *this, adjc);",
    ]
    for i, (n, g) in enumerate(zip(names, g_names)):
        out.append(f"        {n} = particle({i + 1});")
    for i, g in enumerate(g_names):
        out.append(f"        {g} = cot({i + 1});")
    if bound_lines:
        out.append("")
        out.append(
            "        // parameter gradients through the bounds of the integration (+=)"
        )
        out += bound_lines
    out.append("    }")
    return out


def _generate_integrated_header(el: ElementMap) -> str:
    """The generated header of an element that pushes with an integrator."""
    printer = CxxPrinter(complex_values=el.complex_values)
    maps, bounds, constants, varying, g_entries = _build_integrated(el)
    includes = ["particles/integrators/IntegratorsAdjoint.H", *el.extra_includes]
    out = _header_begin(el, printer, constants, includes)
    for name, pairs in maps.items():
        out += _map_adjoint(el, name, pairs, printer, varying, g_entries)
        out.append("")
    out += _integrated_phasespace_adjoint(el, bounds, printer, varying)
    out += _header_end(el)
    return "\n".join(out)


def _target_path(el: ElementMap) -> Path:
    return ELEMENTS_DIR / f"{el.name}_adjoint.H"


def cmd_write(elements) -> int:
    for el in elements:
        content = generate_header(el)
        path = _target_path(el)
        path.write_text(content)
        print(f"  wrote {path.relative_to(ELEMENTS_DIR.parent.parent)}")
    return 0


def cmd_check(elements) -> int:
    drift = 0
    for el in elements:
        content = generate_header(el)
        path = _target_path(el)
        if not path.exists():
            print(f"  MISSING {path.name} (run --write)")
            drift = 1
            continue
        current = path.read_text()
        if current != content:
            drift = 1
            print(
                f"  DRIFT  {path.name}: checked-in file differs from generated output"
            )
            diff = difflib.unified_diff(
                current.splitlines(),
                content.splitlines(),
                fromfile=f"{path.name} (checked-in)",
                tofile=f"{path.name} (generated)",
                lineterm="",
            )
            print("\n".join(list(diff)[:40]))
        else:
            print(f"  OK     {path.name}")
    return drift


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", action="store_true", help="(re)write *_adjoint.H")
    g.add_argument("--check", action="store_true", help="diff checked-in vs generated")
    g.add_argument(
        "--validate", action="store_true", help="finite-difference check only"
    )
    ap.add_argument("--element", help="restrict to one element by name")
    ap.add_argument(
        "--compile-commands",
        default=DEFAULT_COMPILE_COMMANDS,
        help="compile_commands.json of a configured CPU build "
        f"(default: {DEFAULT_COMPILE_COMMANDS.relative_to(REPO)})",
    )
    args = ap.parse_args(argv)

    elements = load_elements(args.compile_commands)
    if args.element:
        elements = [el for el in elements if el.name == args.element]
        if not elements:
            print(f"unknown element '{args.element}'")
            return 2

    if args.validate:
        return 0 if validate_all(elements) else 1
    if args.write:
        print("Validating symbolic VJPs (finite differences):")
        if not validate_all(elements):
            print("ABORT: validation failed; not writing.")
            return 1
        print("Writing headers:")
        return cmd_write(elements)
    if args.check:
        print("Validating symbolic VJPs (finite differences):")
        ok = validate_all(elements)
        print("Checking generated files:")
        drift = cmd_check(elements)
        return 0 if (ok and drift == 0) else 1
    return 2


if __name__ == "__main__":
    sys.exit(main())
