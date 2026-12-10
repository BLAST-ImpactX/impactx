#!/usr/bin/env python3
#
# Copyright 2022-2026 The Regents of the University of California, through Lawrence
#           Berkeley National Laboratory (subject to receipt of any required
#           approvals from the U.S. Dept. of Energy). All rights reserved.
#
# This file is part of ImpactX.
#
# Authors: Axel Huebl, Chad Mitchell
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
import itertools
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

    cxx_printer.py prints integer and half-integer powers as products, powi and
    square roots, never with pow. Each printed power has to stay one operand, e.g.
    after a division: a/((c)*sqrt(c)) for a*c**(-3/2), not a/(c)*sqrt(c).
    """
    sp = pytest.importorskip("sympy")
    (cxx_printer,) = _import_generator("cxx_printer")

    a, b, c, d = sp.symbols("a b c d", positive=True)
    values = {a: 1.3, b: 0.7, c: 2.9, d: 0.45}
    half = sp.Rational(1, 2)
    exponents = [-7, -5, -4, -3, -2, -1, 2, 3, 4, 5, 7]
    exponents += [n * half for n in (-7, -5, -3, -1, 1, 3, 5, 7)]
    namespace = {"sqrt": math.sqrt, "powi": lambda n, x: x**n}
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
                assert "pow(" not in text, f"{expr} printed as {text}"
                python = re.sub(
                    r"amrex::Math::powi<(\d+)>\(",
                    r"powi(\1, ",
                    text.replace("_prt", ""),
                )
                value = eval(  # noqa: S307  (generated by our own printer)
                    python, namespace, {str(s): v for s, v in values.items()}
                )
                expected = float(expr.subs(values))
                assert value == pytest.approx(expected, rel=1e-12), (
                    f"{expr} printed as {text}"
                )


def test_square_roots_shared():
    """The half-integer powers of one base share one sqrt in the generated C++.

    SymPy keeps b**(1/2), b**(-3/2) and b**(-5/2) as powers of their own, and CSE alone
    prints a sqrt for each. The generator writes them as integer powers of b times one
    sqrt(b). The emitted code evaluates like the SymPy expressions, for a real and a
    complex base. A base with a single magnitude, like sqrt(c) and 1/sqrt(c), keeps
    its powers: CSE shares those already.
    """
    sp = pytest.importorskip("sympy")
    cxx_printer, generate_adjoints = _import_generator(
        "cxx_printer", "generate_adjoints"
    )
    import cmath

    x, y, a = sp.symbols("x y a", real=True)
    values = {x: 0.3, y: -0.4, a: 1.7}
    half = sp.Rational(1, 2)
    c = y**2 + 1
    for base, complex_values in ((x**2 + a, False), ((x + sp.I * y) ** 2 + a, True)):
        exprs = [
            y * base**half,
            x / base ** (3 * half),
            base ** (-5 * half) + base ** (-half),
            x * sp.sqrt(c) + y / sp.sqrt(c),
        ]
        shared = generate_adjoints._share_square_roots(exprs)
        for e, s in zip(exprs, shared):
            assert s.replace(cxx_printer.SquareRoot, sp.sqrt) == e
        assert shared[-1] == exprs[-1]

        lines = generate_adjoints._emit_cse_block(
            [(f"out_{i} = ", e) for i, e in enumerate(exprs)],
            cxx_printer.CxxPrinter(complex_values=complex_values),
            sp.numbered_symbols("cse_"),
            indent="",
            real_type="auto" if complex_values else "T_Real",
        )
        code = "\n".join(lines)
        assert code.count("sqrt(") == 2, code  # one for base, one for c

        python = re.sub(r"^\w+ const ", "", code, flags=re.MULTILINE)
        python = python.replace("_prt", "").replace(";", "")
        python = python.replace(".m_real", ".real").replace(".m_imag", ".imag")
        namespace = {"sqrt": cmath.sqrt, "Complex": complex}
        namespace |= {str(s): v for s, v in values.items()}
        exec(python, namespace)  # noqa: S102  (generated by our own printer)
        for i, e in enumerate(exprs):
            expected = complex(e.subs(values).evalf(30))
            assert namespace[f"out_{i}"] == pytest.approx(expected, rel=1e-13), code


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


# Elements that exercise branches on settings (an enum with an unsupported value and a
# bool, with adjoint_supported), an else-if chain, a structured binding of sincos,
# calls of own member functions with an output argument and a return value, a helper
# function that returns a struct, and complex values. BranchOnParameterGPU branches on
# a parameter, which is an error.
_BRANCH_ELEMENTS = r"""
#include "elements/All.H"

namespace impactx::elements
{
    template<typename T_Real>
    struct SumProduct
    {
        T_Real sum;
        T_Real product;
    };

    template<typename T_Real>
    SumProduct<T_Real> sum_product (T_Real const & u, amrex::ParticleReal v)
    {
        T_Real const s = u + v;
        return {s, u * v};
    }

    struct BranchTestGPU
    {
        static constexpr std::array<char const *, 2> adjoint_param_names = {"a", "b"};

        enum class Mode { linear, quadratic, unsupported };

        amrex::ParticleReal m_a = 1;
        amrex::ParticleReal m_b = 1;
        Mode m_mode = Mode::linear;
        bool m_flag = false;
        amrex::ParticleReal m_c = 0;
        amrex::ParticleReal m_s = 0;

        bool adjoint_supported () const { return m_mode != Mode::unsupported; }

        void compute_constants (RefPart const & refpart)
        {
            auto const [sin_a, cos_a] = amrex::Math::sincos(m_a);
            if (m_mode == Mode::linear) {
                m_c = sin_a;
            } else if (m_mode == Mode::quadratic) {
                m_c = cos_a * refpart.beta();
            } else {
                m_c = refpart.beta() / m_a;
            }
            m_s = m_flag ? m_b : -m_b;
        }

        template<typename T_Real>
        T_Real scaled (T_Real const & v, T_Real & out) const
        {
            out = v * m_b;
            return v + m_c;
        }

        template<typename T_Real>
        amrex::GpuComplex<T_Real> root (T_Real const & u, T_Real const & v) const
        {
            using Complex = amrex::GpuComplex<T_Real>;
            Complex z(u, v);
            Complex w = amrex::sqrt(z * z + m_a);
            return w;
        }

        template<typename T_Real=amrex::ParticleReal, typename T_IdCpu=uint64_t>
        void operator() (
            T_Real & x, T_Real & y, T_Real & t, T_Real & px, T_Real & py, T_Real & pt,
            [[maybe_unused]] T_IdCpu const & idcpu,
            [[maybe_unused]] RefPart const & refpart
        ) const
        {
            if (m_mode == Mode::linear || m_mode == Mode::quadratic) {
                x = x + m_c * px;
            } else {
                x = x / pt;
            }
            T_Real q = 0;
            T_Real const r = scaled(y, q);
            y = r + q;
            auto const w = root(px, py);
            px = w.m_real + m_s * x;
            py = w.m_imag;
            auto const sp = sum_product(pt, m_a);
            pt = pt + sp.product - sp.sum;
            if (!m_flag && m_mode != Mode::quadratic) {
                t = t + m_a;
            }
        }
    };

    struct BranchOnParameterGPU
    {
        static constexpr std::array<char const *, 1> adjoint_param_names = {"a"};

        amrex::ParticleReal m_a = 1;

        void compute_constants ([[maybe_unused]] RefPart const & refpart) {}

        template<typename T_Real=amrex::ParticleReal, typename T_IdCpu=uint64_t>
        void operator() (
            T_Real & x, T_Real & y, T_Real & t, T_Real & px, T_Real & py, T_Real & pt,
            [[maybe_unused]] T_IdCpu const & idcpu,
            [[maybe_unused]] RefPart const & refpart
        ) const
        {
            if (m_a > 0) {
                x = x + m_a * px;
            }
        }
    };
}
"""


def test_translate_branches_calls_complex():
    """Branches on settings are translated for the covered settings only (pruned
    where all agree, a Piecewise where they differ, an else-if chain in its context);
    calls of member and helper functions are evaluated in place with their output
    arguments and their (struct) return values; complex values keep their real and
    imaginary parts unexpanded. A branch on a parameter is an error where the map uses
    it."""
    compile_commands = _compile_commands()
    cxx_frontend, forward_maps, generate_adjoints, _ = _generator()
    import sympy as sp

    try:
        classes = cxx_frontend.parse_elements(
            compile_commands, generate_adjoints.REPO, source=_BRANCH_ELEMENTS
        )
    except cxx_frontend.UnsupportedBuild as e:
        pytest.skip(str(e))

    translator = cxx_frontend.ElementTranslator(classes["BranchTest"], "BranchTest")
    assert translator.enum_names["m_mode"] == {
        "linear": 0,
        "quadratic": 1,
        "unsupported": 2,
    }
    out = translator.forward(inline=True)
    x, y, t, px, py, pt = forward_maps.PHASE
    a, b = translator.params["a"], translator.params["b"]
    mode = sp.Symbol("m_mode", real=True)
    flag = sp.Symbol("m_flag", real=True)
    beta = sp.Symbol("refpart_beta", real=True)
    c = sp.Piecewise((sp.sin(a), sp.Eq(mode, 0)), (sp.cos(a) * beta, True))
    s = sp.Piecewise((b, sp.Ne(flag, 0)), (-b, True))
    x1 = x + c * px
    w = sp.sqrt((px + sp.I * py) ** 2 + a)
    expected = {
        "x": x1,
        "y": y + c + y * b,
        "t": sp.Piecewise((t + a, sp.And(sp.Eq(flag, 0), sp.Ne(mode, 1))), (t, True)),
        "px": forward_maps.Re(w) + s * x1,
        "py": forward_maps.Im(w),
        "pt": pt * a - a,
    }
    # every covered setting: mode linear or quadratic, flag false or true
    for m, f in itertools.product((0, 1), (0, 1)):
        settings = {mode: m, flag: f}
        for name, e in expected.items():
            got, want = out[name].subs(settings), e.subs(settings)
            assert sp.simplify(got - want) == 0, f"{name} {settings}: {got} != {want}"
    element_map = translator.element_map()
    assert element_map.complex_values
    assert sorted(map(sorted, map(dict.items, element_map.settings_cases))) == [
        [("m_flag", f), ("m_mode", m)] for f in (0, 1) for m in (0, 1)
    ]

    on_parameter = cxx_frontend.ElementTranslator(
        classes["BranchOnParameter"], "BranchOnParameter"
    )
    with pytest.raises(cxx_frontend.TranslationError, match=r"branch on \['a'\]"):
        on_parameter.forward()


# Elements that push with an integrator of Integrators.H: IntegrationTestGPU packs the
# phase space, integrates with the order of a member, and unpacks it; its maps assign
# entries of the vector and advance zeval. IntegrationScaledGPU transforms the
# vector before the integration, which is not supported.
_INTEGRATION_ELEMENT = r"""
    struct NAMEGPU
    {
        static constexpr std::array<char const *, 2> adjoint_param_names = {"ds", "k"};

        amrex::ParticleReal m_ds = 1;
        amrex::ParticleReal m_k = 1;
        int m_int_order = 4;
        int m_mapsteps = 3;
        amrex::ParticleReal m_slice_ds = 0;

        int nslice () const { return 1; }

        void compute_constants (RefPart const & refpart)
        {
            m_slice_ds = m_ds / nslice();
        }

        template<typename T_Real, typename T_IdCpu>
        void operator() (
            T_Real & AMREX_RESTRICT x, T_Real & AMREX_RESTRICT y,
            T_Real & AMREX_RESTRICT t, T_Real & AMREX_RESTRICT px,
            T_Real & AMREX_RESTRICT py, T_Real & AMREX_RESTRICT pt,
            T_IdCpu const & AMREX_RESTRICT idcpu,
            RefPart const & AMREX_RESTRICT refpart) const
        {
            amrex::ParticleReal const zin = 0_prt;
            amrex::ParticleReal const zout = m_slice_ds;
            int const nsteps = m_mapsteps;
            amrex::SmallVector<T_Real, 6, 1> particle{x, PX, y, py, t, pt};
            integrators::symp_integrate_particle(
                particle, zin, zout, nsteps, m_int_order, refpart, *this);
            x = particle(1);
            px = particle(2);
            y = particle(3);
            py = particle(4);
            t = particle(5);
            pt = particle(6);
        }

        template<typename T_Real>
        void map1 (amrex::ParticleReal const tau,
                   amrex::SmallVector<T_Real, 6, 1> & particle,
                   amrex::ParticleReal & zeval,
                   RefPart const & AMREX_RESTRICT refpart) const
        {
            particle(1) = particle(1) + tau * particle(2);
            particle(3) += tau * particle(4) * refpart.beta();
            zeval += tau;
        }

        template<typename T_Real>
        void map2 (amrex::ParticleReal const tau,
                   amrex::SmallVector<T_Real, 6, 1> & particle,
                   amrex::ParticleReal & zeval,
                   [[maybe_unused]] RefPart const & AMREX_RESTRICT refpart) const
        {
            particle(2) -= tau * m_k * particle(1) * zeval;
            zeval += 0_prt;
        }
    };
"""
# Elements that push with an integrator of Integrators.H: IntegrationTestGPU packs the
# phase space, integrates with the order of a member, and unpacks it; its maps assign
# entries of the vector and advance zeval. IntegrationScaledGPU transforms the
# vector before the integration (2 px), which is not supported.
_INTEGRATION_ELEMENTS = (
    '#include "elements/All.H"\n\nnamespace impactx::elements\n{\n'
    "    using namespace amrex::literals;\n"
    + _INTEGRATION_ELEMENT.replace("NAME", "IntegrationTest").replace("PX", "px")
    + _INTEGRATION_ELEMENT.replace("NAME", "IntegrationScaled").replace("PX", "2 * px")
    + "}\n"
)


def test_translate_integration():
    """operator() with an integrator: the integration is recorded (the vector entries,
    the bounds and their C++ expressions, the steps and the order), and the maps are
    translated with the step size and zeval as inputs; a transformation of the vector
    around the integration is an error."""
    compile_commands = _compile_commands()
    cxx_frontend, forward_maps, generate_adjoints, _ = _generator()
    import sympy as sp

    try:
        classes = cxx_frontend.parse_elements(
            compile_commands, generate_adjoints.REPO, source=_INTEGRATION_ELEMENTS
        )
    except cxx_frontend.UnsupportedBuild as e:
        pytest.skip(str(e))

    translator = cxx_frontend.ElementTranslator(
        classes["IntegrationTest"], "IntegrationTest"
    )
    integration = translator.integration()
    assert integration.call == "symp_integrate_particle"
    assert integration.entries == ["x", "px", "y", "py", "t", "pt"]
    assert integration.cxx_zin == "0_prt"
    assert integration.cxx_zout == "m_slice_ds"
    assert integration.cxx_nsteps == "m_mapsteps"
    assert integration.cxx_order == "m_int_order"
    assert integration.orders == (2, 4, 6)
    ds, k = translator.params["ds"], translator.params["k"]
    assert integration.zin == 0
    assert sp.simplify(integration.zout - ds / forward_maps.NSLICE) == 0

    x, y, t, px, py, pt = forward_maps.PHASE
    tau, zeval = forward_maps.TAU, forward_maps.ZEVAL
    beta = translator.bindings  # the reference-particle constant
    (b,) = [s for s, cxx in beta.items() if cxx == "refpart.beta()"]
    map1, map2 = integration.maps["map1"], integration.maps["map2"]
    assert map1["particle"] == [x + tau * px, px, y + tau * py * b, py, t, pt]
    assert map1["zeval"] == zeval + tau
    assert map2["particle"] == [x, px - tau * k * x * zeval, y, py, t, pt]
    assert map2["zeval"] == zeval

    element_map = translator.element_map()
    assert element_map.integration is integration or element_map.integration
    with pytest.raises(cxx_frontend.TranslationError):
        element_map.forward()

    scaled = cxx_frontend.ElementTranslator(
        classes["IntegrationScaled"], "IntegrationScaled"
    )
    with pytest.raises(cxx_frontend.TranslationError, match="phase space"):
        scaled.integration()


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
def _map_functions(compile_commands, name, energy=False):
    """An element's translated map as an mpmath function of (state, params, constants).

    Returns (parameter slots, the parameters' and the constants' C++ bindings,
    evaluate(state, args, element) -> {coordinate: value}, the enum names, the number
    of maps the push of an element evaluates); a matrix parameter has one slot per
    entry. For an element that pushes with an integrator, evaluate integrates with its
    translated maps, in the integrator's order and number of steps of the element.

    energy: the map as a function of the reference energy (ElementMap.energy_view):
    the constants that depend on it are computed from refpart.pt with their
    definitions, the accessors of the reference particle translated from its C++.
    """
    import sympy as sp

    _, forward_maps, _, _ = _generator()
    translator = _translators(compile_commands)[name]
    integration = translator.integration()
    view = translator.element_map().energy_view() if energy else None
    if energy and integration is not None:
        integration = view.integration

    def inline(e):
        for _ in range(len(translator.definitions) + 1):
            e = e.xreplace(translator.definitions)
        return e

    if energy and integration is None:
        fwd = {k: inline(e) for k, e in view.forward().items()}
        exprs = list(fwd.values())
    elif integration is None:
        fwd = translator.forward(inline=True)
        exprs = list(fwd.values())
    else:
        maps = {
            int(m.removeprefix("map")): [
                inline(e) for e in [*outputs["particle"], outputs["zeval"]]
            ]
            for m, outputs in integration.maps.items()
        }
        bounds = [inline(integration.zin), inline(integration.zout)]
        exprs = [*bounds, *(e for outs in maps.values() for e in outs)]
    params = [sym for _, sym, _ in translator.param_slots]
    symbols = set().union(*(e.free_symbols for e in exprs))
    inputs = {forward_maps.NSLICE, forward_maps.TAU, forward_maps.ZEVAL}
    consts = sorted(symbols - set(forward_maps.PHASE) - set(params) - inputs, key=str)
    args = [*params, *consts, forward_maps.NSLICE]
    import mpmath as mp

    modules = [
        {"quad_cosc": _mp_cosc, "quad_sinc": _mp_sinc, "Re": mp.re, "Im": mp.im},
        "mpmath",
    ]
    if integration is None:
        fns = {
            k: sp.lambdify([*forward_maps.PHASE, *args], e, modules=modules)
            for k, e in fwd.items()
        }

        def evaluate(state, values, element):
            return {k: f(*state, *values) for k, f in fns.items()}

        def maps_per_push(element):
            return 1

    else:
        entries = integration.entry_symbols
        map_fns = {
            m: sp.lambdify(
                [*entries, forward_maps.TAU, forward_maps.ZEVAL, *args],
                outs,
                modules=modules,
            )
            for m, outs in maps.items()
        }
        zin, zout = (sp.lambdify(args, b, modules=modules) for b in bounds)
        names = ["x", "y", "t", "px", "py", "pt"]

        def evaluate(state, values, element):
            v = [state[names.index(n)] for n in integration.entries]
            nsteps = element.mapsteps
            z0, z1 = zin(*values), zout(*values)
            dz = (z1 - z0) / nsteps
            zeval = z0
            for _ in range(nsteps):
                for m, c in forward_maps.integrator_steps(element.int_order):
                    tau = mp.mpf(str(sp.N(c, 40))) * dz
                    out = map_fns[m](*v, tau, zeval, *values)
                    v, zeval = list(out[:6]), out[6]
            return dict(zip(integration.entries, v))

        def maps_per_push(element):
            steps = forward_maps.integrator_steps(element.int_order)
            return element.mapsteps * len(steps)

    slots = [slot for slot, _, _ in translator.param_slots]
    param_bindings = [cxx for _, _, cxx in translator.param_slots]
    const_bindings = [translator.bindings[c] for c in consts]
    return (
        slots,
        param_bindings,
        const_bindings,
        evaluate,
        translator.enum_names,
        maps_per_push,
    )


def _constant_value(cxx, ref, element, enum_names=None):
    """The value of a parameter or constant of a translated map, from its C++ binding:
    refpart.<x> or refpart.<x>() is the property ref.<x>, m_<x> the element property
    <x> (for an enum setting, the value of the name the property gives, from
    enum_names), m_<x>(i,j) an entry of the element's matrix property <x>, and a
    named constant like ablastr::constant::math::pi its value."""
    _, forward_maps, _, _ = _generator()
    if cxx in forward_maps.NAMED_CONSTANTS:
        return forward_maps.NAMED_CONSTANTS[cxx][1]
    if m := re.fullmatch(r"refpart\.(\w+)(?:\(\))?", cxx):
        return getattr(ref, m[1])
    if m := re.fullmatch(r"m_(\w+)\((\d+)(?:,(\d+))?\)", cxx):
        matrix = getattr(element, m[1])
        return matrix[int(m[2]), int(m[3])] if m[3] else matrix[int(m[2])]
    if m := re.fullmatch(r"m_(\w+)", cxx):
        value = getattr(element, m[1])
        if isinstance(value, str):
            return (enum_names or {})[cxx][value]
        return value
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
    _linear_map_matrix (it has no slices); thin elements have no slices."""
    if name == "LinearMap":
        params = dict(params, R=_linear_map_matrix(params["R"]))
        return elements.LinearMap(name="e", **params)
    cls = getattr(elements, name)
    if issubclass(cls, elements.mixin.Thin):
        return cls(name="e", **params)
    return cls(name="e", nslice=1, **params)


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
    + [
        ("DipEdge", {"psi": 0.1, "rc": 3.0, "g": 0.05, "K2": 0.5, "model": model})
        for model in ("linear_slac75", "linear_hwang_lee")
    ]
    # the edges of the IOTA lattice: pole-face angle 0
    + [("DipEdge", {"psi": 0.0, "rc": 0.822230996255981, "g": 0.058, "K2": 0.5})]
    # |zeta| up to ~0.35 (cnll 1 mm). Not a case: a kick strength knll/cnll much
    # larger than the momenta, e.g. 4e-4 for the IOTA lenses and this beam (1e-5). The
    # C++ push computes the lens function F'(zeta) with an absolute error of ~20 eps
    # (its arcsin is the logarithm of a number near 1), more than 16 eps of the
    # momenta there; the translated map is the same.
    + [("NonlinearLens", {"knll": 2.0e-9, "cnll": 1.0e-3})]
    # at, below and above the zero crossing; k t ~ 0.3 over the bunch
    + [
        ("ShortRF", {"V": 0.5, "freq": 5.0e11, "phase": phase})
        for phase in (-90.0, -60.0, 30.0)
    ]
    # pushes with the integrator of its order: the translated maps, integrated
    + [
        ("ExactQuad", {"ds": 0.3, "k": k, "int_order": order, "mapsteps": 3})
        for k in (2.0, -2.0, 0.0, 1e-5, 40.0)
        for order in (2, 4, 6)
    ]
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
    terms of order ds. An element that pushes with an integrator is compared with the
    integration of its translated maps.
    """
    _check_forward_map_parity(name, params, reverse, energy=False)


# one case per element whose map depends on the reference energy
_ENERGY_NAMES = (
    "ChrDrift",
    "ChrQuad",
    "ConstF",
    "Drift",
    "ExactDrift",
    "ExactQuad",
    "Quad",
    "Sbend",
    "ShortRF",
)
_ENERGY_PARITY_CASES = [
    next(case for case in _PARITY_CASES if case[0] == name) for name in _ENERGY_NAMES
]


@pytest.mark.parametrize(
    "name,params", _ENERGY_PARITY_CASES, ids=[name for name in _ENERGY_NAMES]
)
def test_energy_map_parity(name, params):
    """The translated map as a function of the reference energy agrees with the
    compiled push.

    The derivative of a map by the reference energy differentiates the constants that
    depend on it (cached members, the accessors of the reference particle) through
    their definitions, translated from the C++ (ReferenceParticle.H for the
    accessors). Computed from refpart.pt, mass and charge with these definitions, the
    map must reproduce the compiled push, as test_forward_map_parity checks with the
    constants the push reads.
    """
    _check_forward_map_parity(name, params, False, energy=True)


def test_energy_dependence():
    """The maps that depend on the reference energy, and the translated accessors of
    the reference particle."""
    compile_commands = _compile_commands()
    _, forward_maps, _, _ = _generator()
    import sympy as sp

    maps = {n: t.element_map() for n, t in _translators(compile_commands).items()}
    reads = {n for n, el in maps.items() if el.energy_view() is not None}
    assert reads == set(_ENERGY_NAMES)

    pt = forward_maps.REFERENCE_ENERGY
    mass, charge, c = sp.symbols("refpart_mass refpart_charge const_c", real=True)
    expected = {
        "refpart_gamma": -pt,
        "refpart_beta": sp.sqrt(1 - 1 / pt**2),
        "refpart_beta_gamma": sp.sqrt(pt**2 - 1),
        "refpart_rigidity_Tm": mass * sp.sqrt(pt**2 - 1) * c / charge,
    }
    found = {}
    for el in maps.values():
        for sym, d in el.energy_definitions.items():
            if sym.name in expected:
                found[sym.name] = d
    assert set(found) == set(expected)
    for name, d in found.items():
        assert sp.simplify(d - expected[name]) == 0, f"{name}: {d}"


def test_reference_energy_parity():
    """The translated push of the reference particle changes its energy as the
    compiled one, and the elements whose translated push leaves it unchanged keep it.

    The VJP of the push for the energy (reference_energy_adjoint) is generated from the
    translated push; its energy is compared, evaluated with 40 digits at the entrance
    reference particle, with sim.track_reference over the element.
    """
    compile_commands = _compile_commands()
    _generator()
    import mpmath as mp
    import sympy as sp

    translators = _translators(compile_commands)
    single = Config.precision_particles == "SINGLE"
    eps = np.finfo(np.float32 if single else np.float64).eps
    sim = _make_sim([])
    try:
        for name, params in _PARITY_CASES:
            translator = translators[name]
            pt_out = translator.reference_energy()
            element = _make_element(name, params)
            sim.lattice.clear()
            sim.lattice.append(element)
            ref = sim.beam.ref.copy()
            entrance = ref.copy()
            sim.track_reference(ref)
            if pt_out is None:
                assert ref.pt == entrance.pt, f"{name}: changes the reference energy"
                continue
            values = {sym: cxx for _, sym, cxx in translator.param_slots}
            values.update(translator.bindings)
            subs = {
                sym: mp.mpf(_constant_value(values[sym], entrance, element))
                for sym in pt_out.free_symbols
            }
            with mp.workdps(40):
                expected = sp.lambdify(list(subs), pt_out, modules="mpmath")(
                    *subs.values()
                )
                error = abs(mp.mpf(ref.pt) - expected) / abs(expected)
            assert float(error) <= 4 * eps, (
                f"{name} {params}: reference energy {ref.pt} vs translated {expected}"
            )
    finally:
        sim.finalize()


def _check_forward_map_parity(name, params, reverse, *, energy):
    """The body of test_forward_map_parity; energy: compare the map as a function of
    the reference energy (see _map_functions)."""
    compile_commands = _compile_commands()
    _generator()
    import mpmath as mp

    (
        slots,
        param_bindings,
        const_bindings,
        evaluate,
        enum_names,
        maps_per_push,
    ) = _map_functions(compile_commands, name, energy)
    element = _make_element(name, params)
    if reverse:
        element.reverse()
    sim = _make_sim([element])
    try:
        before = _phase_space(sim)
        sim.track_particles()
        after = _phase_space(sim)
        # the values the push reads: the parameters as stored (rounded to the particle
        # precision) and the reference particle at the slice exit (an RF cavity
        # changes its energy)
        ref = sim.beam.ref
        values = [
            mp.mpf(_constant_value(c, ref, element, enum_names)) for c in param_bindings
        ]
        consts = [
            mp.mpf(_constant_value(c, ref, element, enum_names)) for c in const_bindings
        ]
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
            outputs = evaluate(state, args, element)
            for j, k in enumerate(order):
                expected = outputs[k]
                magnitude = max(abs(expected), abs(state[j]), mp.mpf("1e-300"))
                if k == "t" and "ds" in slots:
                    magnitude = max(magnitude, abs(values[slots.index("ds")]))
                error = abs(mp.mpf(float(after[j][i])) - expected)
                worst[k] = max(worst.get(k, 0.0), float(error / magnitude) / eps)
    # 16 eps for one map; an integration composes n maps, each rounding like one map
    # (on GPU with the fast-math sine and cosine, a few eps each): their errors add up
    # like a random walk
    bound = 16 * math.sqrt(maps_per_push(element))
    assert max(worst.values()) <= bound, (
        f"{name}: C++ push vs translated map, max error in eps per coordinate: {worst}"
        f" (bound {bound:.0f} eps)"
    )
