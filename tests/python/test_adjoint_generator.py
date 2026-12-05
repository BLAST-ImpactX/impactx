#!/usr/bin/env python3
#
# Copyright 2022-2026 The Regents of the University of California, through Lawrence
#           Berkeley National Laboratory (subject to receipt of any required
#           approvals from the U.S. Dept. of Energy). All rights reserved.
#
# This file is part of ImpactX.
#
# License: BSD-3-Clause-LBNL
#
"""Tests of the VJP (adjoint) generator in src/elements/adjoint/, without PyTorch.

The generator translates the C++ element pushers into SymPy forward maps
(cxx_frontend.py), differentiates them and prints the VJP kernels *_adjoint.H
(cxx_printer.py). These tests need the generator's dependencies
(src/elements/adjoint/requirements.txt) and skip without them; the translation also
needs the compile_commands.json of a scalar CPU build (exported with
ImpactX_ADJOINT). The compiled VJPs themselves are tested in test_adjoint.py.
"""

import functools
import importlib
import math
import os
import pathlib
import re
import sys

import numpy as np
import pytest

from impactx import Config, ImpactX, distribution, elements, impactx_pybind

_GENERATOR_DIR = (
    pathlib.Path(__file__).resolve().parents[2] / "src" / "elements" / "adjoint"
)


def _import_generator(*names):
    """Modules of the VJP generator (src/elements/adjoint/)."""
    sys.path.insert(0, str(_GENERATOR_DIR))
    try:
        return [importlib.import_module(n) for n in names]
    finally:
        sys.path.remove(str(_GENERATOR_DIR))


def _generator():
    """The generator modules that translate the C++, or skip without libclang."""
    pytest.importorskip("sympy")
    pytest.importorskip(
        "clang.cindex",
        reason="needs libclang, see src/elements/adjoint/requirements.txt",
    )
    return _import_generator(
        "cxx_frontend", "forward_maps", "generate_adjoints", "validate"
    )


def _compile_commands():
    """compile_commands.json of the build to translate the element pushers with.

    By default, that of the build tree holding the tested impactx package
    (<build>/lib/site-packages/impactx); IMPACTX_COMPILE_COMMANDS overrides it (an
    absolute path), e.g. with a scalar CPU build's when testing a GPU build.
    """
    import impactx

    path = os.environ.get("IMPACTX_COMPILE_COMMANDS")
    if path is None:
        build = pathlib.Path(impactx.__file__).resolve().parents[3]
        path = build / "compile_commands.json"
    path = pathlib.Path(path)
    if not path.is_file():
        pytest.skip(f"no compile_commands.json of the build: {path}")
    return path


@functools.lru_cache(maxsize=None)
def _translators(compile_commands):
    """{name: ElementTranslator} of the elements with a VJP (one parse per session)."""
    cxx_frontend, _, generate_adjoints, _ = _generator()
    try:
        return cxx_frontend.element_translators(
            compile_commands, generate_adjoints.REPO
        )
    except cxx_frontend.UnsupportedBuild as e:
        pytest.skip(str(e))


def _make_sim(lattice, *, npart=16, kin_energy_MeV=2.0e3):
    """A small, diagnostics-free simulation with a Waterbag beam and given lattice."""
    sim = ImpactX()
    sim.verbose = 0
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.init_grids()

    ref = sim.beam.ref
    ref.set_species("positron").set_kin_energy_MeV(kin_energy_MeV)

    distr = distribution.Waterbag(
        lambdaX=2.0e-4,
        lambdaY=2.0e-4,
        lambdaT=3.1622776602e-5,
        lambdaPx=1.1180339887e-5,
        lambdaPy=1.1180339887e-5,
        lambdaPt=3.1622776602e-5,
    )
    sim.add_particles(1.0e-12, distr, npart)
    sim.lattice.extend(lattice)
    return sim


def _phase_space(sim):
    """The beam phase space (x, y, t, px, py, pt) of this rank, as float64 arrays,
    ordered by particle id."""
    df = sim.beam.to_df(local=True).reset_index(drop=True).sort_values("idcpu")
    columns = [
        "position_x",
        "position_y",
        "position_t",
        "momentum_x",
        "momentum_y",
        "momentum_t",
    ]
    return [df[c].to_numpy(dtype=np.float64) for c in columns]


# -- the C++ printer ------------------------------------------------------------


def test_printer_powers_evaluate_like_sympy():
    """The printed C++ of a power evaluates like the SymPy expression, wherever the
    power stands.

    cxx_printer.py prints small integer and half-integer powers as products and
    square roots. Each printed power has to stay one operand, e.g. after a division:
    a/((c)*sqrt(c)) for a*c**(-3/2), not a/(c)*sqrt(c).
    """
    sp = pytest.importorskip("sympy")
    (cxx_printer,) = _import_generator("cxx_printer")

    a, b, c, d = sp.symbols("a b c d", positive=True)
    values = {a: 1.3, b: 0.7, c: 2.9, d: 0.45}
    half = sp.Rational(1, 2)
    exponents = [-5, -4, -3, -2, -1, -3 * half, -half, half, 3 * half, 2, 3, 4, 5]
    namespace = {"sqrt": math.sqrt, "pow": math.pow}
    for base in (c, c + d):
        for n in exponents:
            power = base**n
            for expr in (
                power,
                -power,
                a * power,
                a / (b * power),
                a * b / power,
                (a + b * power) / d,
                sp.sqrt(a + power),
            ):
                text = cxx_printer.cxx(expr)
                value = eval(  # noqa: S307  (generated by our own printer)
                    text.replace("_prt", ""),
                    namespace,
                    {str(s): v for s, v in values.items()},
                )
                expected = float(expr.subs(values))
                assert value == pytest.approx(expected, rel=1e-12), (
                    f"{expr} printed as {text}"
                )


# -- the C++ translation --------------------------------------------------------

# Elements that exercise the translation of powi<N>: a negative or explicitly
# signed exponent, in a template (a dependent call) and in a plain function.
_POWI_ELEMENTS = r"""
#include "elements/All.H"

namespace impactx::elements
{
    struct PowiTestGPU
    {
        static constexpr std::array<char const *, 2> adjoint_param_names = {"ds", "k"};

        amrex::ParticleReal m_ds = 1;
        amrex::ParticleReal m_k = 1;
        amrex::ParticleReal m_c = 0;

        void compute_constants (RefPart const & refpart)
        {
            using amrex::Math::powi;
            m_c = powi<-2>(m_k) * refpart.beta();
        }

        template<typename T_Real=amrex::ParticleReal, typename T_IdCpu=uint64_t>
        void operator() (
            T_Real & x, T_Real & y, T_Real & t, T_Real & px, T_Real & py, T_Real & pt,
            [[maybe_unused]] T_IdCpu const & idcpu,
            [[maybe_unused]] RefPart const & refpart
        ) const
        {
            using namespace amrex::literals;
            using amrex::Math::powi;
            T_Real const d = 1_prt + pt;
            x = x + m_ds * powi<-2>(d) * px;
            y = y + m_c * py;
            px = px * amrex::Math::powi<-1>(m_ds) + powi<3>(x);
            py = py * powi<+2>(m_k);
        }
    };

    struct PowiNamedExponentGPU
    {
        static constexpr std::array<char const *, 1> adjoint_param_names = {"ds"};
        static constexpr int n = 2;

        amrex::ParticleReal m_ds = 1;

        void compute_constants ([[maybe_unused]] RefPart const & refpart) {}

        template<typename T_Real=amrex::ParticleReal, typename T_IdCpu=uint64_t>
        void operator() (
            T_Real & x, T_Real & y, T_Real & t, T_Real & px, T_Real & py, T_Real & pt,
            [[maybe_unused]] T_IdCpu const & idcpu,
            [[maybe_unused]] RefPart const & refpart
        ) const
        {
            using amrex::Math::powi;
            x = x + m_ds * powi<n>(px);
        }
    };
}
"""


def test_translate_powi_exponents():
    """powi<N> translates to the power N, also for negative and signed N; an
    exponent the translator cannot evaluate is an error, not a wrong power."""
    compile_commands = _compile_commands()
    cxx_frontend, forward_maps, generate_adjoints, _ = _generator()
    import sympy as sp

    try:
        classes = cxx_frontend.parse_elements(
            compile_commands, generate_adjoints.REPO, source=_POWI_ELEMENTS
        )
    except cxx_frontend.UnsupportedBuild as e:
        pytest.skip(str(e))

    translator = cxx_frontend.ElementTranslator(classes["PowiTest"], "PowiTest")
    out = translator.forward(inline=True)
    x, y, t, px, py, pt = forward_maps.PHASE
    ds, k = translator.params["ds"], translator.params["k"]
    beta = sp.Symbol("refpart_beta", real=True)
    x1 = x + ds * (1 + pt) ** -2 * px
    expected = {
        "x": x1,
        "y": y + k**-2 * beta * py,
        "t": t,
        "px": px / ds + x1**3,
        "py": py * k**2,
        "pt": pt,
    }
    for name, e in expected.items():
        assert sp.simplify(out[name] - e) == 0, f"{name}: {out[name]} != {e}"

    named = cxx_frontend.ElementTranslator(
        classes["PowiNamedExponent"], "PowiNamedExponent"
    )
    with pytest.raises(cxx_frontend.TranslationError, match="exponent"):
        named.forward()


# Elements that exercise the translation of amrex::SmallMatrix values: members of
# matrix type (start index 1 and 0), brace lists (a vector padded with zeros, nested
# rows of a matrix), products, element access of locals and members, and no
# compute_constants. MatrixSumGPU uses an operation the translator does not support.
_MATRIX_ELEMENTS = r"""
#include "elements/All.H"

namespace impactx::elements
{
    struct MatrixTestGPU
    {
        static constexpr std::array<char const *, 1> adjoint_param_names = {"ds"};

        amrex::ParticleReal m_ds = 1;
        amrex::SmallMatrix<amrex::ParticleReal, 2, 2, amrex::Order::F, 1> m_a;
        amrex::SmallMatrix<amrex::ParticleReal, 2, 2, amrex::Order::C, 0> m_b;

        template<typename T_Real=amrex::ParticleReal, typename T_IdCpu=uint64_t>
        void operator() (
            T_Real & x, T_Real & y, T_Real & t, T_Real & px, T_Real & py, T_Real & pt,
            [[maybe_unused]] T_IdCpu const & idcpu,
            [[maybe_unused]] RefPart const & refpart
        ) const
        {
            amrex::SmallVector<T_Real, 2, 1> const u{x, px};
            amrex::SmallVector<T_Real, 2, 1> const v = m_a * u;
            amrex::SmallVector<T_Real, 2, 0> const w{y};
            amrex::SmallVector<T_Real, 2, 0> const z = m_b * w;
            amrex::SmallMatrix<T_Real, 2, 2, amrex::Order::F, 1> const n{{t, pt}, {pt, t}};
            amrex::SmallVector<T_Real, 2, 1> const q = n * u;
            x = v(1);
            px = v(2);
            y = z(0) + m_ds * z(1);
            py = q(2) + m_a(1, 2) * py;
        }
    };

    struct MatrixSumGPU
    {
        static constexpr std::array<char const *, 1> adjoint_param_names = {"ds"};

        amrex::ParticleReal m_ds = 1;
        amrex::SmallMatrix<amrex::ParticleReal, 2, 2, amrex::Order::F, 1> m_a;

        template<typename T_Real=amrex::ParticleReal, typename T_IdCpu=uint64_t>
        void operator() (
            T_Real & x, T_Real & y, T_Real & t, T_Real & px, T_Real & py, T_Real & pt,
            [[maybe_unused]] T_IdCpu const & idcpu,
            [[maybe_unused]] RefPart const & refpart
        ) const
        {
            amrex::SmallVector<T_Real, 2, 1> const u{x, px};
            amrex::SmallVector<T_Real, 2, 1> const v = (m_a + m_a) * u;
            x = v(1);
        }
    };
}
"""


def test_translate_matrices():
    """SmallMatrix and SmallVector values translate entry by entry: members of matrix
    type are constants bound to their element access; an unsupported matrix
    operation is an error, not a wrong map."""
    compile_commands = _compile_commands()
    cxx_frontend, forward_maps, generate_adjoints, _ = _generator()
    import sympy as sp

    try:
        classes = cxx_frontend.parse_elements(
            compile_commands, generate_adjoints.REPO, source=_MATRIX_ELEMENTS
        )
    except cxx_frontend.UnsupportedBuild as e:
        pytest.skip(str(e))

    translator = cxx_frontend.ElementTranslator(classes["MatrixTest"], "MatrixTest")
    out = translator.forward()
    x, y, t, px, py, pt = forward_maps.PHASE
    ds = translator.params["ds"]

    def a(i, j):
        return sp.Symbol(f"m_a_{i}_{j}", real=True)

    def b(i, j):
        return sp.Symbol(f"m_b_{i}_{j}", real=True)

    expected = {
        "x": a(1, 1) * x + a(1, 2) * px,
        "y": b(0, 0) * y + ds * b(1, 0) * y,
        "t": t,
        "px": a(2, 1) * x + a(2, 2) * px,
        "py": pt * x + t * px + a(1, 2) * py,
        "pt": pt,
    }
    for name, e in expected.items():
        assert sp.expand(out[name] - e) == 0, f"{name}: {out[name]} != {e}"
    bindings = {s.name: cxx for s, cxx in translator.bindings.items()}
    assert bindings["m_a_1_2"] == "m_a(1,2)"
    assert bindings["m_b_1_0"] == "m_b(1,0)"

    summed = cxx_frontend.ElementTranslator(classes["MatrixSum"], "MatrixSum")
    with pytest.raises(cxx_frontend.TranslationError, match="matrix operation"):
        summed.forward()


def test_generator_self_validation():
    """The VJPs translated from the C++ match finite differences, and the checked-in
    *_adjoint.H are current.

    This is the dev/CI guard mirroring the .pyi-stub consistency check: it translates
    the element pushers, runs the generator's validation and a no-drift diff against
    the committed headers. Skipped where SymPy or libclang are unavailable (dev-only
    dependencies).
    """
    compile_commands = _compile_commands()
    _, _, generate_adjoints, validate = _generator()
    maps = [t.element_map() for t in _translators(compile_commands).values()]
    assert validate.validate_all(maps), "symbolic VJP vs finite-diff"
    assert generate_adjoints.cmd_check(maps) == 0, (
        "checked-in *_adjoint.H differ from the generator output; run "
        "`python src/elements/adjoint/generate_adjoints.py --write`"
    )


# -- value parity of the translated maps and the compiled pushers ---------------


def _mp_cosc(z):
    """C(z) = cos(sqrt(z)) or cosh(sqrt(-z)), in mpmath (see quad_functions.H)."""
    import mpmath as mp

    z = mp.mpf(z)
    return mp.cos(mp.sqrt(z)) if z >= 0 else mp.cosh(mp.sqrt(-z))


def _mp_sinc(z):
    """S(z) = sin(sqrt(z))/sqrt(z) or sinh(sqrt(-z))/sqrt(-z), in mpmath."""
    import mpmath as mp

    z = mp.mpf(z)
    if z == 0:
        return mp.mpf(1)
    w = mp.sqrt(abs(z))
    return mp.sin(w) / w if z > 0 else mp.sinh(w) / w


@functools.lru_cache(maxsize=None)
def _map_functions(compile_commands, name):
    """An element's translated map as mpmath functions of (state, params, constants).

    Returns (parameter slots, the parameters' and the constants' C++ bindings,
    {coordinate: function}); a matrix parameter has one slot per entry.
    """
    import sympy as sp

    _, forward_maps, _, _ = _generator()
    translator = _translators(compile_commands)[name]
    fwd = translator.forward(inline=True)
    params = [sym for _, sym, _ in translator.param_slots]
    symbols = set().union(*(e.free_symbols for e in fwd.values()))
    consts = sorted(
        symbols - set(forward_maps.PHASE) - set(params) - {forward_maps.NSLICE}, key=str
    )
    args = [*forward_maps.PHASE, *params, *consts, forward_maps.NSLICE]
    modules = [{"quad_cosc": _mp_cosc, "quad_sinc": _mp_sinc}, "mpmath"]
    fns = {k: sp.lambdify(args, e, modules=modules) for k, e in fwd.items()}
    slots = [slot for slot, _, _ in translator.param_slots]
    param_bindings = [cxx for _, _, cxx in translator.param_slots]
    const_bindings = [translator.bindings[c] for c in consts]
    return slots, param_bindings, const_bindings, fns


def _constant_value(cxx, ref, element):
    """The value of a parameter or constant of a translated map, from its C++ binding:
    refpart.<x> or refpart.<x>() is the property ref.<x>, m_<x> the element property
    <x>, and m_<x>(i,j) an entry of the element's matrix property <x>."""
    if m := re.fullmatch(r"refpart\.(\w+)(?:\(\))?", cxx):
        return getattr(ref, m[1])
    if m := re.fullmatch(r"m_(\w+)\((\d+)(?:,(\d+))?\)", cxx):
        matrix = getattr(element, m[1])
        return matrix[int(m[2]), int(m[3])] if m[3] else matrix[int(m[2])]
    if m := re.fullmatch(r"m_(\w+)", cxx):
        return getattr(element, m[1])
    raise KeyError(f"no value for the constant {cxx}")


def _linear_map_matrix(kind):
    """A symplectic transport map for LinearMap, as a Map6x6: "identity", "quad" (a
    quadrupole), or "coupled" (a rolled quadrupole, a bend, a solenoid and the
    fully coupled map of validate.py, so that no entry is zero)."""
    from impactx import Map6x6, RefPart

    _, _, _, validate = _generator()
    ref = RefPart()
    ref.set_species("electron").set_kin_energy_MeV(100.0)
    total = np.eye(6)
    if kind in ("quad", "coupled"):
        rotation = 30.0 if kind == "coupled" else 0.0
        maps = [elements.Quad(ds=0.3, k=2.0, rotation=rotation)]
        if kind == "coupled":
            maps += [elements.Sbend(ds=0.5, rc=3.0), elements.Sol(ds=0.4, ks=1.5)]
        for el in maps:
            total = np.array(el.transfer_map(ref).to_numpy()) @ total
    if kind == "coupled":
        total = validate._coupled_symplectic_map() @ total
    R = Map6x6.identity()
    for (i, j), v in np.ndenumerate(total):
        R[i + 1, j + 1] = float(v)
    return R


def _make_element(name, params):
    """The element of a parity case, unsliced; for a LinearMap, "R" names a
    _linear_map_matrix (it has no slices)."""
    if name == "LinearMap":
        params = dict(params, R=_linear_map_matrix(params["R"]))
        return elements.LinearMap(name="e", **params)
    return getattr(elements, name)(name="e", nslice=1, **params)


# (element, parameters): every element with a VJP; for the focusing elements both
# signs of the strength, zero strength and the series range of the focusing functions
_PARITY_CASES = (
    [
        ("Drift", {"ds": 0.7}),
        ("ChrDrift", {"ds": 0.7}),
        ("ExactDrift", {"ds": 0.7}),
        ("Sbend", {"ds": 0.5, "rc": 3.0}),
        ("Sbend", {"ds": 0.5, "rc": -3.0}),
        ("Sbend", {"ds": 0.5, "rc": 0.0}),
        # bend angle 5e-5: the series range of the half-angle functions
        ("Sbend", {"ds": 0.5, "rc": 1.0e4}),
    ]
    + [
        (name, {"ds": 0.3, "k": k})
        for name in ("Quad", "ChrQuad")
        for k in (2.0, -2.0, 0.0, 1e-5, -1e-5, 40.0)
    ]
    + [
        ("ConstF", {"ds": 0.4, "kx": kx, "ky": ky, "kt": kt})
        for kx, ky, kt in ((1.2, -0.8, 5e-4), (0.0, 0.0, 0.0), (-3e-3, 3e-3, 2e-2))
    ]
    + [("LinearMap", {"R": R, "ds": 0.5}) for R in ("identity", "quad", "coupled")]
)


@pytest.mark.skipif(
    not hasattr(impactx_pybind, "track_particles_adjoint"),
    reason="ImpactX was built without -DImpactX_ADJOINT=ON",
)
def test_forward_map_parity_covers_all_elements():
    """Every element with a VJP has a value-parity case."""
    names = {
        name
        for name, cls in vars(elements).items()
        if isinstance(cls, type) and hasattr(cls, "adjoint_param_names")
    }
    assert names == {name for name, _ in _PARITY_CASES}


@pytest.mark.parametrize("reverse", [False, True], ids=["ds+", "ds-"])
@pytest.mark.parametrize(
    "name,params",
    _PARITY_CASES,
    ids=[
        name
        + "-"
        + "-".join(
            f"{k}={v:g}" if isinstance(v, float) else f"{k}={v}"
            for k, v in params.items()
        )
        for name, params in _PARITY_CASES
    ],
)
def test_forward_map_parity(name, params, reverse):
    """The compiled push of an element agrees with its translated SymPy map.

    The VJPs are generated from SymPy forward maps that cxx_frontend.py translates
    from the C++ pushers. Both are evaluated on the same particles: the map with 40
    digits (mpmath), the push in the build's particle precision, for a forward and a
    reversed (ds < 0) element. Errors are in units of the precision's eps, relative to
    each coordinate's magnitude; for t relative to ds, since the t update cancels
    terms of order ds.
    """
    compile_commands = _compile_commands()
    _generator()
    import mpmath as mp

    slots, param_bindings, const_bindings, fns = _map_functions(compile_commands, name)
    element = _make_element(name, params)
    if reverse:
        element.reverse()
    sim = _make_sim([element])
    try:
        before = _phase_space(sim)
        ref = sim.beam.ref
        # the parameter values as stored (rounded to the particle precision)
        values = [mp.mpf(_constant_value(c, ref, element)) for c in param_bindings]
        consts = [mp.mpf(_constant_value(c, ref, element)) for c in const_bindings]
        sim.track_particles()
        after = _phase_space(sim)
    finally:
        sim.finalize()

    single = Config.precision_particles == "SINGLE"
    eps = np.finfo(np.float32 if single else np.float64).eps
    order = ["x", "y", "t", "px", "py", "pt"]
    worst = {}
    with mp.workdps(40):
        args = values + consts + [mp.mpf(1)]
        for i in range(len(before[0])):
            state = [mp.mpf(float(c[i])) for c in before]
            for j, k in enumerate(order):
                expected = fns[k](*state, *args)
                magnitude = max(abs(expected), abs(state[j]), mp.mpf("1e-300"))
                if k == "t":
                    magnitude = max(magnitude, abs(values[slots.index("ds")]))
                error = abs(mp.mpf(float(after[j][i])) - expected)
                worst[k] = max(worst.get(k, 0.0), float(error / magnitude) / eps)
    assert max(worst.values()) <= 16, (
        f"{name}: C++ push vs translated map, max error in eps per coordinate: {worst}"
    )
