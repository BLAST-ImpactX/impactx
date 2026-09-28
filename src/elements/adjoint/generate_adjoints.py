#!/usr/bin/env python3
"""Generate per-element VJP (adjoint) kernels for ImpactX.

For each registered element (``forward_maps.py``) this derives, with SymPy:

* the **inverse map** (forward with slice length ``ds -> -ds``) for no-tape primal
  recovery of the particle state,
* the **state cotangent** ``g_in = J^T g_out`` (J of the forward map), and
* the **parameter gradients** ``grad_p = sum_j g_out_j d(out_j)/d(p)`` for every
  differentiable float member ``p``,

CSE-reduces them, and emits the out-of-line definitions of the element's
templated ``phasespace_adjoint`` (and a trivial identity-spin
``spin_and_phasespace_adjoint`` where applicable) into
``src/elements/<Name>_adjoint.H``. The file is guarded by ``#ifdef ImpactX_ADJOINT``
and included unconditionally at the bottom of the element header.

Usage
-----
    python generate_adjoints.py --write     # (re)write the *_adjoint.H files
    python generate_adjoints.py --check     # regenerate to temp & diff vs checked-in
    python generate_adjoints.py --validate  # finite-difference validation only

The generated headers are checked in (SymPy is a dev/CI-only dependency, never a
build or runtime dependency), mirroring the ``.pyi`` stub workflow.
"""

from __future__ import annotations

import argparse
import difflib
import sys
from pathlib import Path

import sympy as sp
from cxx_printer import CxxPrinter
from forward_maps import ALL_ELEMENTS, NSLICE, PHASE, ElementMap
from validate import validate_all

# elements/ directory (two levels up from this file: src/elements/adjoint/ -> src/elements/)
ELEMENTS_DIR = Path(__file__).resolve().parent.parent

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


def _emit_cse_block(pairs, printer, counter, indent="    "):
    """CSE a list of (lhs, expr) and return C++ lines (temps + assignments).

    ``lhs`` is either a target string (e.g. "x", "gpx = ", "grad_ds += ") with the
    operator already attached, paired with the rhs expr.
    """
    exprs = [e for _, e in pairs]
    repl, reduced = sp.cse(exprs, symbols=counter, optimizations="basic", order="none")
    lines = []
    for sym, sub in repl:
        lines.append(f"{indent}T_Real const {sym} = {printer.doprint(sub)};")
    for (lhs, _), e in zip(pairs, reduced):
        lines.append(f"{indent}{lhs}{printer.doprint(e)};")
    return lines


def _build(el: ElementMap):
    """Return (inverse_pairs, cotangent_grad_pairs) of (lhs, expr) for emission."""
    fwd = el.forward()
    out_exprs = [fwd[k] for k in PHASE_NAMES]

    # inverse map (primal recovery): an explicit one if provided (thin kicks), else
    # the one-parameter flow inverted by negating the slice length (forward ds -> -ds)
    if el.inverse is not None:
        inv_map = el.inverse()
        inv = [inv_map[k] for k in PHASE_NAMES]
    else:
        inv = [fwd[k].subs(el.length_sym, -el.length_sym) for k in PHASE_NAMES]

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

    # replace cached special-function applications (e.g. quad_cosc(zx) -> m_cosc_x)
    # so the VJP reuses values cached in compute_constants()
    func_subs = {app: sp.Symbol(name, real=True) for app, name in el.cached_funcs}

    def _sub_all(e):
        return _cxx_subs(e.xreplace(func_subs), el)

    inv = [_sub_all(e) for e in inv]
    g_in = [_sub_all(e) for e in g_in]
    g_par = [(name, _sub_all(e)) for name, e in g_par]

    # inverse assignments: skip components that do not change (expr == symbol)
    inv_pairs = []
    inv_tmp_assign = []
    for i, e in enumerate(inv):
        if e == PHASE[i]:
            continue
        tmp = sp.Symbol(f"_{PHASE_NAMES[i]}in", real=True)
        inv_pairs.append((f"T_Real const {tmp} = ", e))
        inv_tmp_assign.append(f"    {PHASE_NAMES[i]} = {tmp};")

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

    return inv_pairs, inv_tmp_assign, cg_pairs


def _signature(el: ElementMap, method: str, spin: bool) -> str:
    R = "T_Real & AMREX_RESTRICT"
    args = [f"{R} {n}" for n in PHASE_NAMES]
    if spin:
        args += [f"{R} sx", f"{R} sy", f"{R} sz"]
    args += [f"{R} {n}" for n in COT_NAMES]
    if spin:
        args += [f"{R} gsx", f"{R} gsy", f"{R} gsz"]
    if el.params:
        args.append("T_Real * AMREX_RESTRICT grad_params")
    args.append("[[maybe_unused]] T_IdCpu const & AMREX_RESTRICT idcpu")
    args.append("[[maybe_unused]] RefPart const & AMREX_RESTRICT refpart")
    # build the comma-separated list cleanly
    arg_block = ",\n        ".join(args)
    return (
        f"    template<typename T_Real, typename T_IdCpu>\n"
        f"    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE\n"
        f"    void {el.gpu_class}::{method} (\n        {arg_block}\n    ) const"
    )


def generate_header(el: ElementMap) -> str:
    printer = CxxPrinter()
    counter = sp.numbered_symbols("cse_")
    inv_pairs, inv_tmp_assign, cg_pairs = _build(el)

    out = []
    out.append(
        "/* THIS FILE IS AUTO-GENERATED by src/elements/adjoint/generate_adjoints.py"
    )
    out.append(" * DO NOT EDIT. Regenerate with: python generate_adjoints.py --write")
    out.append(f" * Mirrors: {el.mirrors}")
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
    for inc in el.extra_includes:
        out.append(f'#include "{inc}"')
    if el.extra_includes:
        out.append("")
    out.append("namespace impactx::elements")
    out.append("{")
    out.append("    /** Per-particle VJP of " + el.name + ".")
    out.append("     *")
    out.append(
        '     * In-place "walk-backward" contract: phase-space args enter as the element'
    )
    out.append(
        "     * OUTPUT primal and leave as the INPUT primal (recovered via the exact inverse"
    )
    out.append(
        "     * map, no tape); the g* cotangents enter as the OUTPUT adjoint and leave as the"
    )
    out.append(
        "     * INPUT adjoint; grad_* accumulate the per-particle parameter gradients (+=)."
    )
    out.append("     */")
    out.append(_signature(el, "phasespace_adjoint", spin=False))
    out.append("    {")
    out.append("        using namespace amrex::literals; // for _prt")
    out.append("        using namespace std; // unqualified math for SIMD ADL")
    out.append("")
    out.append(
        "        // read output cotangents into locals (avoid in-place aliasing)"
    )
    for i, n in enumerate(COT_NAMES):
        out.append(f"        T_Real const {G_OUT[i]} = {n};")
    out.append("")
    out.append("        // recover the INPUT primal in place via the exact inverse map")
    out.extend(_emit_cse_block(inv_pairs, printer, counter, indent="        "))
    out.extend("    " + line for line in inv_tmp_assign)
    out.append("")
    out.append(
        "        // input-state cotangents J^T g_out, and parameter gradients (+=)"
    )
    out.extend(_emit_cse_block(cg_pairs, printer, counter, indent="        "))
    out.append("    }")

    if el.spin == "identity":
        out.append("")
        out.append(
            "    /** Spin is unaffected by "
            + el.name
            + ": forward to the phase-space VJP,"
        )
        out.append("     *  leaving the spin cotangents (gsx,gsy,gsz) untouched. */")
        out.append(_signature(el, "spin_and_phasespace_adjoint", spin=True))
        out.append("    {")
        out.append("        // spin cotangents pass through unchanged")
        grad_args = "grad_params, " if el.params else ""
        out.append("        phasespace_adjoint(")
        out.append("            " + ", ".join(PHASE_NAMES) + ",")
        out.append("            " + ", ".join(COT_NAMES) + ",")
        out.append(f"            {grad_args}idcpu, refpart);")
        out.append("        amrex::ignore_unused(sx, sy, sz, gsx, gsy, gsz);")
        out.append("    }")

    # ordinal <-> stored-member accessors, so the Python autograd glue can inject
    # parameter values for the forward pass and read them back (params are public
    # element members; after a set, compute_constants() refreshes cached constants).
    members = [el.cxx_bindings[name] for name, _ in el.params]
    out.append("")
    out.append(
        "    /** Set the ordinal-th differentiable parameter (stored member). */"
    )
    out.append(f"    inline void {el.gpu_class}::set_adjoint_param (")
    out.append("        int ordinal, amrex::ParticleReal value)")
    out.append("    {")
    out.append("        switch (ordinal) {")
    for idx, mem in enumerate(members):
        out.append(f"        case {idx}: {mem} = value; break;")
    out.append("        default: break;")
    out.append("        }")
    out.append("    }")
    out.append("")
    out.append(
        "    /** Get the ordinal-th differentiable parameter (stored member). */"
    )
    out.append(f"    inline amrex::ParticleReal {el.gpu_class}::get_adjoint_param (")
    out.append("        int ordinal) const")
    out.append("    {")
    out.append("        switch (ordinal) {")
    for idx, mem in enumerate(members):
        out.append(f"        case {idx}: return {mem};")
    out.append("        default: return amrex::ParticleReal(0);")
    out.append("        }")
    out.append("    }")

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
    args = ap.parse_args(argv)

    elements = ALL_ELEMENTS
    if args.element:
        elements = [el for el in ALL_ELEMENTS if el.name == args.element]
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
