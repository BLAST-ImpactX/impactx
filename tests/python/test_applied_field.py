#!/usr/bin/env python3
#
# Copyright 2022-2026 The ImpactX Community
#
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

"""Orbit and spin in an AppliedField follow the Lorentz force and the Thomas-BMT equation.

The reference integrates both with z as the independent variable, in the magnetic field
B = curl A of the same formulas that the element gets, or the samples of B on a grid. With
a = q A / p0, the canonical momenta are P = u + a, with the kinetic momentum u, and

    dP_i/dz = (u_x da_x/di + u_y da_y/di) / u_z + da_z/di,   i = x, y.
"""

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from impactx import Config, elements

SINGLE = Config.precision == "SINGLE"

# a solenoid of two current loops with a soft edge, in T-m, as in examples/vector_potential
PROFILE = "((1-2*z)/sqrt(0.111156+(1-2*z)**2)+(1+2*z)/sqrt(0.111156+(1+2*z)**2))"
DPROFILE = (
    "0.222312*(1/(0.111156+(1+2*z)**2)**1.5-1/(0.111156+(1-2*z)**2)**1.5)"  # d/dz
)

FIELDS = {
    "solenoid": dict(
        ds=3.0,
        unit=1,
        ax=f"-0.790585*y*{PROFILE}",
        ay=f"0.790585*x*{PROFILE}",
        daxdy=f"-0.790585*{PROFILE}",
        daydx=f"0.790585*{PROFILE}",
        daxdz=f"-0.790585*y*{DPROFILE}",
        daydz=f"0.790585*x*{DPROFILE}",
    ),
    # a quadrupole with the gradient g = 1 + 0.5 z + 0.4 z^2, with skew quadrupole and
    # sextupole components: all ten formulas contribute, without a symmetry in x, y or z
    "asymmetric": dict(
        ds=1.0,
        unit=0,
        ax="-0.25*(0.5+0.8*z)*x*y**2",
        ay="0.25*(0.5+0.8*z)*x**2*y",
        daxdx="-0.25*(0.5+0.8*z)*y**2",
        daxdy="-0.5*(0.5+0.8*z)*x*y",
        daxdz="-0.2*x*y**2",
        daydx="0.5*(0.5+0.8*z)*x*y",
        daydy="0.25*(0.5+0.8*z)*x**2",
        daydz="0.2*x**2*y",
        dazdx="-(1+0.5*z+0.4*z**2)*x + 0.35*y - 0.75*(x**2-y**2)",
        dazdy="(1+0.5*z+0.4*z**2)*y + 0.35*x + 1.5*x*y",
    ),
    # a solenoid, a quadrupole, a sextupole and a deflecting field that vanish at both ends.
    # The gauge is not the one of the samples: only there, the canonical momenta are the same.
    "fringes": dict(
        ds=1.0,
        unit=0,
        ax="-0.4*y*exp(-80*z**2)",
        daxdy="-0.4*exp(-80*z**2)",
        daxdz="64*y*z*exp(-80*z**2)",
        dazdx="(-6*x - 9*(x**2-y**2))*exp(-80*z**2)",
        dazdy="(6*y + 18*x*y + 0.02)*exp(-80*z**2)",
    ),
}
FORMULAS = [k for k in FIELDS["asymmetric"] if k not in ("ds", "unit")]

# the grid of the samples in x and y: it does not have samples on the axis
GRID = dict(xmin=-0.09, xmax=0.08, ymin=-0.08, ymax=0.1)

# initial particles: x, y, t, px, py, pt
PARTICLES = np.array(
    [
        [2.0e-2, -1.0e-2, 1.0e-3, 3.0e-3, 5.0e-3, 0.0],
        [-3.0e-2, 2.0e-2, -2.0e-3, -4.0e-3, 2.0e-3, 1.0e-2],
        [1.0e-2, 4.0e-2, 0.0, 1.0e-2, -6.0e-3, -2.0e-2],
    ]
)
SPINS = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.6, 0.0, 0.8]])

COLUMNS = [
    "position_x",
    "position_y",
    "position_t",
    "momentum_x",
    "momentum_y",
    "momentum_t",
]
SPIN_COLUMNS = ["spin_x", "spin_y", "spin_z"]


@pytest.fixture(scope="function")
def beam(request):
    from impactx import ImpactX

    sim = ImpactX()
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.spin = getattr(request, "param", True)
    sim.init_grids()
    sim.beam.ref.set_species("proton").set_kin_energy_MeV(250.0)

    yield sim.beam

    sim.finalize()


def evaluate(formula, x, y, z):
    """Evaluate a formula of the element in Python."""
    return eval(formula, {"sqrt": np.sqrt, "exp": np.exp}, dict(x=x, y=y, z=z))


def sample(field, nx=8, ny=7, nz=401):
    """Replace the formulas of the vector potential by samples of B = curl A."""
    ds = field["ds"]
    grid = np.meshgrid(
        np.linspace(GRID["xmin"], GRID["xmax"], nx),
        np.linspace(GRID["ymin"], GRID["ymax"], ny),
        np.linspace(-ds / 2, ds / 2, nz),
        indexing="ij",
    )
    a = {
        k: evaluate(field.get(k, "0"), *grid) * np.ones_like(grid[0]) for k in FORMULAS
    }
    return dict(
        ds=ds,
        unit=field["unit"],
        bx=a["dazdy"] - a["daydz"],
        by=a["daxdz"] - a["dazdx"],
        bz=a["daydx"] - a["daxdy"],
        **GRID,
    )


def reference(field, ref):
    """Phase space and spin of all particles after the element."""
    beta, gamma, anomaly = ref.beta, ref.gamma, ref.gyromagnetic_anomaly
    scale = 1.0 / ref.rigidity_Tm if field["unit"] == 1 else 1.0

    def rhs(z, state):
        x, y, t, px, py, pt = state[:6]
        a = {
            k: scale * evaluate(field.get(k, "0"), x, y, z) for k in FORMULAS
        }  # a = q A / p0

        # orbit
        ux, uy = px - a["ax"], py - a["ay"]
        u2 = (1.0 / beta - pt) ** 2 - 1.0 / (beta * gamma) ** 2
        uz = np.sqrt(u2 - ux**2 - uy**2)
        orbit = [
            ux / uz,
            uy / uz,
            (1.0 / beta - pt) / uz - 1.0 / beta,
            (ux * a["daxdx"] + uy * a["daydx"]) / uz + a["dazdx"],
            (ux * a["daxdy"] + uy * a["daydy"]) / uz + a["dazdy"],
            0.0,
        ]

        # spin: dS/dt = Omega x S, with q B / (m c) in 1/m and velocities in c
        b = (beta * gamma) * np.array(
            [
                a["dazdy"] - a["daydz"],
                a["daxdz"] - a["dazdx"],
                a["daydx"] - a["daxdy"],
            ]
        )
        g = gamma * (1.0 - beta * pt)
        v = beta * gamma * np.array([ux, uy, uz]) / g
        omega = (
            -((1.0 + anomaly * g) * b - anomaly * g**2 / (1.0 + g) * v.dot(b) * v) / g
        )
        return np.concatenate([orbit, np.cross(omega, state[6:]) / v[2]])

    ds = field["ds"]
    return np.array(
        [
            solve_ivp(
                rhs,
                (-ds / 2, ds / 2),
                np.concatenate([p, s]),
                method="DOP853",
                rtol=1.0e-13,
                atol=1.0e-15,
            ).y[:, -1]
            for p, s in zip(PARTICLES, SPINS)
        ]
    )


def track(field, beam, nslice=1, spin=True, **kwargs):
    """Phase space and spin of all particles after the element."""
    el = elements.AppliedField(**field, nslice=nslice, **kwargs)

    spins = dict(zip(["sx", "sy", "sz"], SPINS.T)) if spin else {}
    beam.add_n_particles(*PARTICLES.T, beam.ref.qm_ratio_SI, 1.0e-12, **spins)
    beam.ref.sedge = beam.ref.s
    for _ in range(nslice):
        el.push(beam)

    df = beam.to_df(local=True).reset_index(drop=True).sort_values("idcpu")
    beam.clear_particles()
    return df[COLUMNS + (SPIN_COLUMNS if spin else [])].to_numpy(dtype=np.float64)


@pytest.mark.parametrize("name", list(FIELDS))
def test_formulas_are_consistent(name):
    """The derivatives in this test are the derivatives of its vector potential."""
    field = FIELDS[name]
    x, y, z, h = 0.02, -0.03, 0.3, 1.0e-4

    for component in "xy":
        for i, d in enumerate("xyz"):
            lo, hi = [x, y, z], [x, y, z]
            lo[i] -= h
            hi[i] += h
            a = field.get(f"a{component}", "0")
            expected = (evaluate(a, *hi) - evaluate(a, *lo)) / (2 * h)
            actual = evaluate(field.get(f"da{component}d{d}", "0"), x, y, z)
            np.testing.assert_allclose(actual, expected, rtol=1e-5, atol=1e-10)


@pytest.mark.parametrize("nslice", [1, 3])
@pytest.mark.parametrize("source", ["formulas", "samples"])
@pytest.mark.parametrize("name", list(FIELDS))
def test_orbit_and_spin(beam, name, source, nslice):
    """The element agrees with an independent integration of the equations of motion."""
    field = FIELDS[name]
    expected = reference(field, beam.ref)
    if source == "samples":
        field = sample(field)
    # more steps than needed only add round-off in single precision
    steps = 30 if SINGLE else 120
    actual = track(field, beam, nslice=nslice, int_order=6, mapsteps=steps // nslice)

    atol = 2.0e-6 if SINGLE else 2.0e-9
    np.testing.assert_allclose(actual[:, :6], expected[:, :6], rtol=0, atol=atol)
    np.testing.assert_allclose(
        actual[:, 6:], expected[:, 6:], rtol=0, atol=10 * atol if SINGLE else atol
    )


@pytest.mark.skipif(SINGLE, reason="below the round-off of single precision")
@pytest.mark.parametrize("int_order", [2, 4, 6])
@pytest.mark.parametrize(
    ("name", "source"),
    [
        ("solenoid", "formulas"),
        ("asymmetric", "formulas"),
        ("asymmetric", "samples"),  # the splines are exact for this field
        ("fringes", "formulas"),
    ],
)
def test_order(beam, name, source, int_order):
    """The orbit and the spin converge with the order of the integration.

    The field of the samples does not vanish at the ends of the element, where the stages of
    the integration leave the grid for the orders 4 and 6.
    """
    field = FIELDS[name]
    expected = reference(field, beam.ref)
    if source == "samples":
        field = sample(field, nz=9)
    mapsteps = {"solenoid": 40, "asymmetric": 4, "fringes": 30}[name]

    def errors(n):
        d = np.abs(track(field, beam, int_order=int_order, mapsteps=n) - expected)
        return np.array([d[:, :6].max(), d[:, 6:].max()])

    order = np.log2(errors(mapsteps) / errors(2 * mapsteps))
    print(f"{name}: order of the orbit {order[0]:.2f}, of the spin {order[1]:.2f}")
    assert np.all(order > int_order - 0.5)


@pytest.mark.parametrize("int_order", [2, 4, 6])
def test_spin_does_not_change_the_orbit(beam, int_order):
    """Tracking the spin leaves the orbit unchanged, and the length of the spin too."""
    kwargs = dict(int_order=int_order, mapsteps=10)
    with_spin = track(FIELDS["asymmetric"], beam, **kwargs)
    beam.ref.s = 0.0

    import amrex.space3d as amr

    pp_algo = amr.ParmParse("algo")
    pp_algo.remove("spin")
    pp_algo.add("spin", False)
    without_spin = track(FIELDS["asymmetric"], beam, spin=False, **kwargs)

    eps = np.finfo(np.float32 if SINGLE else np.float64).eps
    np.testing.assert_allclose(with_spin[:, :6], without_spin, rtol=0, atol=2 * eps)
    np.testing.assert_allclose(
        np.linalg.norm(with_spin[:, 6:], axis=1), 1.0, rtol=100 * eps
    )


@pytest.mark.parametrize("component", ["x", "y"])
@pytest.mark.parametrize("beam", [True, False], indirect=True, ids=["spin", "nospin"])
def test_missing_z_derivative(beam, request, component):
    """The spin needs dA_x/dz and dA_y/dz: a missing one is an error, not a wrong field."""
    spin = "nospin" not in request.node.callspec.id
    field = {k: v for k, v in FIELDS["solenoid"].items() if k != f"da{component}dz"}

    if spin:
        with pytest.raises(ValueError, match=f"dA_{component}/dz is not set"):
            track(field, beam)
    else:
        # the orbit does not depend on it
        track(field, beam, spin=False)


@pytest.mark.parametrize("source", ["formulas", "samples"])
def test_bscale(beam, source):
    """The scaling factor multiplies the whole field."""
    weak, strong = FIELDS["asymmetric"], dict(FIELDS["asymmetric"])
    for k in FORMULAS:
        strong[k] = f"1.5*({strong[k]})"
    if source == "samples":
        weak, strong = sample(weak), sample(strong)
    kwargs = dict(int_order=4, mapsteps=10)
    expected = track(strong, beam, **kwargs)
    beam.ref.s = 0.0
    actual = track(weak, beam, bscale=1.5, **kwargs)

    eps = np.finfo(np.float32 if SINGLE else np.float64).eps
    np.testing.assert_allclose(actual, expected, rtol=0, atol=20 * eps)
