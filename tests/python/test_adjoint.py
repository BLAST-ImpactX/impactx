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
"""Tests for the reverse-mode (per-element VJP / adjoint) differentiable tracking."""

import math

import numpy as np
import pytest

from impactx import Config, ImpactX, distribution, elements, impactx_pybind

# skip the whole module unless built with ImpactX_ADJOINT and torch is importable
torch = pytest.importorskip("torch")
pytestmark = pytest.mark.skipif(
    not hasattr(impactx_pybind, "track_particles_adjoint"),
    reason="ImpactX was built without -DImpactX_ADJOINT=ON",
)


# the precision of the particles, and so of the tracking and its gradients
_DOUBLE = Config.precision_particles == "DOUBLE"


def _np(tensor):
    """A host NumPy copy of a tensor on any device (CPU, or GPU in a GPU build)."""
    return tensor.detach().cpu().numpy()


def _leaves(beam):
    """A copy of a BeamState whose coordinates are new tensors that need gradients."""
    return beam._replace(
        **{
            c: getattr(beam, c).detach().clone().requires_grad_(True)
            for c in beam._fields[:6]
        }
    )


def _assert_ulp_close(actual, expected, max_ulp=4, scale=0.0):
    """Assert agreement within a few units in the last place (ULP) of the particle
    precision, per component.

    The backward pass recovers the primal with the same element code as plain
    back-tracking, but that code is inlined into a different kernel (the fused
    adjoint kernel). Compilers contract ``a*b + c`` into fused multiply-adds (FMA)
    per inlining context (GCC by default with FMA-capable targets, e.g. -march=native
    with SIMD; NVCC by default on GPU), so a few operations can round differently.
    Agreement is therefore exact up to a few ULP, not bit for bit.

    scale: compare in ULP of at least this magnitude, for a push that computes a
    value as the difference of larger terms: a different rounding of these terms is
    many ULP of a value near zero.

    In single precision, with fast-math, both are equally far from the exact beam (up to
    about 80 ULP of its largest value in ExactQuad), but not the same way: there, the
    check allows 64 ULP of the largest value.
    """
    a = np.asarray(_np(actual) if torch.is_tensor(actual) else actual, dtype=float)
    b = np.asarray(
        _np(expected) if torch.is_tensor(expected) else expected, dtype=float
    )
    if not _DOUBLE:
        max_ulp, scale = 64, max(scale, np.abs(b).max())
    magnitude = np.maximum(np.maximum(np.abs(a), np.abs(b)), scale)
    ulp = np.spacing(magnitude.astype(np.float64 if _DOUBLE else np.float32))
    diff = np.abs(a - b)
    assert np.all(diff <= max_ulp * ulp), (
        f"max deviation {np.max(diff / ulp)} ULP exceeds {max_ulp} ULP"
    )


def _make_sim(
    lattice,
    *,
    npart=8,
    kin_energy_MeV=2.0e3,
    species="positron",
    lambdas=None,
    seed=0,
):
    """A small, diagnostics-free simulation with a Waterbag beam and given lattice.

    The beam is the same for any number of OpenMP threads: add_particles samples a
    share of the particles per thread, with a random generator per thread, so its
    beam depends on the number of threads, which can also change between the
    simulations of one process. _waterbag_state samples it instead. The particles are
    still split into one tile per thread, so tests that compare two runs, e.g. with a
    finite difference or bitwise, run both in one simulation: sums over particles,
    and in SIMD builds the particles that a SIMD remainder loop pushes, depend on the
    tiles.

    @param lambdas the sizes and correlations of the Waterbag (default: _BEAM_LAMBDAS)
    @param seed the seed of the beam on MPI rank 0 (the others add to it)
    """
    from impactx import autodiff

    lambdas = _BEAM_LAMBDAS if lambdas is None else lambdas
    sim = ImpactX()
    sim.verbose = 0
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.init_grids()

    ref = sim.beam.ref
    ref.set_species(species).set_kin_energy_MeV(kin_energy_MeV)

    sim.add_particles(1.0e-12, distribution.Waterbag(**lambdas), npart)
    sim.lattice.extend(lattice)
    like = autodiff.beam_state(sim).x
    coordinates = _waterbag_state(len(like), lambdas, seed, like)
    autodiff.set_beam_state(sim, autodiff.BeamState(*coordinates))
    return sim


def _waterbag_state(n, lambdas, seed, like):
    """n particles of a Waterbag distribution, sampled as ImpactX's Waterbag does:
    uniform in the six-dimensional ball of radius sqrt(8), then transformed to the beam
    ellipse of the sizes and correlations in lambdas. From a generator seeded per MPI
    rank, as tensors of the dtype and device of like."""
    import amrex.space3d as amr

    rank = amr.ParallelDescriptor.MyProc()
    generator = torch.Generator().manual_seed(seed + 7919 * rank)
    g = torch.randn(n, 6, generator=generator, dtype=torch.float64)
    g = g / g.norm(dim=1, keepdim=True)
    u = math.sqrt(8.0) * torch.rand(n, generator=generator, dtype=torch.float64) ** (
        1.0 / 6.0
    )
    x, y, t, px, py, pt = (g * u[:, None]).T
    state = []
    for q, p, (size_q, size_p, mu) in (
        (x, px, ("lambdaX", "lambdaPx", "muxpx")),
        (y, py, ("lambdaY", "lambdaPy", "muypy")),
        (t, pt, ("lambdaT", "lambdaPt", "mutpt")),
    ):
        root = math.sqrt(1.0 - lambdas.get(mu, 0.0) ** 2)
        state.append(lambdas[size_q] * q / root)
        state.append(lambdas[size_p] * (-lambdas.get(mu, 0.0) * q / root + p))
    x, px, y, py, t, pt = state
    return tuple(
        c.contiguous().to(dtype=like.dtype, device=like.device)
        for c in (x, y, t, px, py, pt)
    )


# the beam of _make_sim: a Waterbag with these sizes per coordinate
_BEAM_LAMBDAS = dict(
    lambdaX=2.0e-4,
    lambdaY=2.0e-4,
    lambdaT=3.1622776602e-5,
    lambdaPx=1.1180339887e-5,
    lambdaPy=1.1180339887e-5,
    lambdaPt=3.1622776602e-5,
)
_BEAM_SCALES = tuple(
    _BEAM_LAMBDAS[k]
    for k in ("lambdaX", "lambdaY", "lambdaT", "lambdaPx", "lambdaPy", "lambdaPt")
)


def _normalized_loss(out, scales=_BEAM_SCALES):
    """sum of the squared coordinates of a BeamState, each in units of its beam size: a
    loss whose gradients are of order one or larger, so that gradcheck's absolute
    tolerance does not hide small parameter gradients."""
    return torch.stack(
        [((o.double() / s) ** 2).sum() for o, s in zip(out[:6], scales)]
    ).sum()


def _gradcheck(f, inputs, *, single_eps=1e-2, single_atol=1e-2):
    """torch.autograd.gradcheck of a loss f w.r.t. all inputs, in both precisions.

    The error of a finite difference is the rounding error of the tracking, divided by
    the step: single precision needs larger steps than double precision. There, the
    check steps in units of the size of each input, its largest absolute value (or 1):
    it varies float64 variables u around 0, with input = x + size * u.

    @param single_eps,single_atol step and absolute tolerance in single precision, both
                   for the variables u
    """
    if _DOUBLE:
        return torch.autograd.gradcheck(f, inputs, eps=1e-6, atol=1e-6, rtol=1e-3)

    x = [i.detach().double() for i in inputs]
    sizes = [float(x_i.abs().max()) or 1.0 for x_i in x]

    def scaled(*u):
        return f(
            *(
                (x_i + size * u_i).to(dtype=i.dtype)
                for x_i, size, u_i, i in zip(x, sizes, u, inputs)
            )
        )

    u = [torch.zeros_like(x_i, requires_grad=True) for x_i in x]
    return torch.autograd.gradcheck(
        scaled, u, eps=single_eps, atol=single_atol, rtol=1e-2
    )


def test_drift_gradcheck():
    """torch.autograd.gradcheck of a single Drift, w.r.t. beam state and ds."""
    from impactx import autodiff

    sim = _make_sim([elements.Drift(ds=0.5, nslice=1, name="d1")])
    try:
        x, y, t, px, py, pt, _ = autodiff.beam_state(sim, requires_grad=True)
        ds = autodiff.lattice_param(sim, 0, "ds", requires_grad=True)

        def f(x, y, t, px, py, pt, ds):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, {(0, "ds"): ds})
            # a simple scalar loss that depends on all outputs and on ds
            return _normalized_loss(out)

        assert _gradcheck(f, (x, y, t, px, py, pt, ds))
    finally:
        sim.finalize()


@pytest.mark.parametrize(
    "factory",
    [
        pytest.param(lambda: elements.Drift(ds=0.5, nslice=1, name="d"), id="Drift"),
        pytest.param(
            lambda: elements.ChrDrift(ds=0.5, nslice=1, name="c"), id="ChrDrift"
        ),
        pytest.param(
            lambda: elements.ExactDrift(ds=0.5, nslice=1, name="e"), id="ExactDrift"
        ),
    ],
)
def test_drift_family_gradcheck(factory):
    """gradcheck of each drift-like element w.r.t. beam state and ds."""
    from impactx import autodiff

    sim = _make_sim([factory()])
    try:
        x, y, t, px, py, pt, _ = autodiff.beam_state(sim, requires_grad=True)
        ds = autodiff.lattice_param(sim, 0, "ds", requires_grad=True)

        def f(x, y, t, px, py, pt, ds):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, {(0, "ds"): ds})
            return _normalized_loss(out)

        # FIXME: in single precision, the arrival time of ChrDrift is off by up to 2 %
        # of its change, which needs a larger step for pt and a larger tolerance
        # https://github.com/BLAST-ImpactX/impactx/issues/1482
        single = {}
        if isinstance(sim.lattice[0], elements.ChrDrift):
            single = dict(single_eps=0.3, single_atol=3e-2)
        assert _gradcheck(f, (x, y, t, px, py, pt, ds), **single)
    finally:
        sim.finalize()


def test_drift_param_grad_finite_difference():
    """Cross-check dL/d(ds) from the adjoint against a central finite difference, in
    one simulation (see _make_sim)."""
    from impactx import autodiff

    ds0 = 0.5
    sim = _make_sim([elements.Drift(ds=ds0, nslice=1, name="d1")])
    try:
        x, y, t, px, py, pt, _ = autodiff.beam_state(sim, requires_grad=True)
        ds = autodiff.lattice_param(sim, 0, "ds", requires_grad=True)
        beam = autodiff.BeamState(x, y, t, px, py, pt)
        out = autodiff.track_particles(sim, beam, {(0, "ds"): ds})
        loss = _normalized_loss(out)
        loss.backward()
        grad_adjoint = float(ds.grad)

        def loss_for(ds_value):
            ds = torch.tensor(ds_value, dtype=torch.float64)
            with torch.no_grad():
                beam = autodiff.BeamState(x, y, t, px, py, pt)
                out = autodiff.track_particles(sim, beam, {(0, "ds"): ds})
            return float(_normalized_loss(out))

        eps = 1e-6 if _DOUBLE else 1e-2
        grad_fd = (loss_for(ds0 + eps) - loss_for(ds0 - eps)) / (2 * eps)
    finally:
        sim.finalize()

    rtol = 1e-4 if _DOUBLE else 1e-2
    assert np.isclose(grad_adjoint, grad_fd, rtol=rtol, atol=1e-8), (
        f"adjoint dL/dds={grad_adjoint} vs finite-diff={grad_fd}"
    )


def test_drift_reversibility_roundtrip():
    """The backward pass must recover the initial beam state to ~machine precision."""
    from impactx import autodiff

    sim = _make_sim([elements.Drift(ds=0.7, nslice=3, name="d1")])
    try:
        beam0 = autodiff.beam_state(sim)
        beam = autodiff.beam_state(sim, requires_grad=True)
        out = autodiff.track_particles(sim, beam)
        # trigger the backward pass; its primal recovery walks the beam back to start
        torch.stack([o.sum() for o in out[:6]]).sum().backward()

        recovered = autodiff.beam_state(sim)
        for a, b in zip(beam0, recovered):
            np.testing.assert_allclose(_np(a), _np(b), rtol=1e-9, atol=1e-12)
    finally:
        sim.finalize()


def test_drift_nslice_gradcheck():
    """gradcheck with nslice>1 exercises the per-slice reverse loop + grad accumulation."""
    from impactx import autodiff

    sim = _make_sim([elements.Drift(ds=0.9, nslice=4, name="d")])
    try:
        x, y, t, px, py, pt, _ = autodiff.beam_state(sim, requires_grad=True)
        ds = autodiff.lattice_param(sim, 0, "ds", requires_grad=True)

        def f(x, y, t, px, py, pt, ds):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, {(0, "ds"): ds})
            return _normalized_loss(out)

        assert _gradcheck(f, (x, y, t, px, py, pt, ds))
    finally:
        sim.finalize()


@pytest.mark.parametrize("rc", [2.0, -2.0, 0.0], ids=["bend", "reverse", "straight"])
def test_sbend_gradcheck(rc):
    """gradcheck of a sector bend w.r.t. beam state, ds and curvature -- incl. straight.

    The map is written with the half-angle focusing functions of the bend angle
    curvature*ds, which are analytic in the curvature, so the gradient is smooth
    through the straight element (curvature 0).
    """
    from impactx import autodiff

    sim = _make_sim([elements.Sbend(ds=0.5, rc=rc, nslice=1, name="b")])
    try:
        x, y, t, px, py, pt, _ = autodiff.beam_state(sim, requires_grad=True)
        ds = autodiff.lattice_param(sim, 0, "ds", requires_grad=True)
        h = autodiff.lattice_param(sim, 0, "curvature", requires_grad=True)

        def f(x, y, t, px, py, pt, ds, h):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(
                sim, beam, {(0, "ds"): ds, (0, "curvature"): h}
            )
            return _normalized_loss(out)

        assert _gradcheck(f, (x, y, t, px, py, pt, ds, h))
    finally:
        sim.finalize()


def test_sbend_rc_and_curvature_properties():
    """Sbend.rc and Sbend.curvature = 1/rc are settable; 0 is straight for both."""
    sim = _make_sim([elements.Sbend(ds=1.0, rc=-4.0, nslice=1, name="b")])
    try:
        bend = sim.lattice[0]
        ref = sim.beam.ref
        assert bend.rc == -4.0
        assert bend.curvature == -0.25
        assert bend.signed_rc(ref) == -4.0

        bend.rc = 2.5
        assert sim.lattice[0].rc == 2.5
        assert bend.curvature == pytest.approx(0.4)
        assert bend.signed_rc(ref) == 2.5

        bend.curvature = 0.5
        assert bend.rc == 2.0
        assert bend.to_dict()["rc"] == 2.0

        # straight: rc = 0 and curvature = 0
        bend.rc = 0.0
        assert bend.curvature == 0.0
        bend.curvature = 0.0
        assert bend.rc == 0.0
        assert bend.signed_rc(ref) == 0.0

        with pytest.raises(TypeError):
            bend.signed_rc()
    finally:
        sim.finalize()


def test_arc_cell_gradcheck():
    """End-to-end gradcheck of a drift-bend-drift arc cell w.r.t. state and curvature."""
    from impactx import autodiff

    sim = _make_sim(
        [
            elements.Drift(ds=0.5, nslice=1, name="d1"),
            elements.Sbend(ds=1.0, rc=3.0, nslice=2, name="b"),
            elements.Drift(ds=0.5, nslice=1, name="d2"),
        ]
    )
    try:
        x, y, t, px, py, pt, _ = autodiff.beam_state(sim, requires_grad=True)
        h = autodiff.lattice_param(sim, 1, "curvature", requires_grad=True)

        def f(x, y, t, px, py, pt, h):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, {(1, "curvature"): h})
            return _normalized_loss(out)

        assert _gradcheck(f, (x, y, t, px, py, pt, h))
    finally:
        sim.finalize()


def test_constf_gradcheck():
    """gradcheck of constant focusing w.r.t. state and kx, ky, kt, ds.

    kx > 0 (focus, cos/sin) and ky < 0 (defocus, cosh/sinh) exercise both signs of
    the focusing functions of K*s^2, which ConstF::compute_constants evaluates for
    either sign without a branch, so dL/dk* is continuous across k* = 0. With
    kt^2 * betgam^2 * ds^2 ~ 1, the longitudinal motion stays of the order of the beam
    size, so its terms of the loss do not swamp the finite differences.
    """
    from impactx import autodiff

    sim = _make_sim(
        [elements.ConstF(ds=0.4, kx=0.7, ky=-0.5, kt=5e-4, nslice=1, name="cf")]
    )
    try:
        x, y, t, px, py, pt, _ = autodiff.beam_state(sim, requires_grad=True)
        ds = autodiff.lattice_param(sim, 0, "ds", requires_grad=True)
        kx = autodiff.lattice_param(sim, 0, "kx", requires_grad=True)
        ky = autodiff.lattice_param(sim, 0, "ky", requires_grad=True)
        kt = autodiff.lattice_param(sim, 0, "kt", requires_grad=True)

        def f(x, y, t, px, py, pt, ds, kx, ky, kt):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(
                sim, beam, {(0, "ds"): ds, (0, "kx"): kx, (0, "ky"): ky, (0, "kt"): kt}
            )
            return _normalized_loss(out)

        assert _gradcheck(f, (x, y, t, px, py, pt, ds, kx, ky, kt))
    finally:
        sim.finalize()


@pytest.mark.parametrize("k", [2.0, -2.0, 0.0], ids=["focus", "defocus", "drift"])
def test_chrquad_gradcheck(k):
    """gradcheck of a chromatic quadrupole w.r.t. state, ds and k -- including k=0.

    ChrQuad's focusing is chromatic (its strength k/delta1 depends on the particle's
    delta1), so the VJP also carries the dL/dpt coupling through the focusing. The
    focusing functions of z = (k/delta1)*s^2 are analytic in k, so the gradient stays
    smooth into the k=0 drift limit.
    """
    from impactx import autodiff

    sim = _make_sim([elements.ChrQuad(ds=0.3, k=k, nslice=1, name="cq")])
    try:
        x, y, t, px, py, pt, _ = autodiff.beam_state(sim, requires_grad=True)
        ds = autodiff.lattice_param(sim, 0, "ds", requires_grad=True)
        kk = autodiff.lattice_param(sim, 0, "k", requires_grad=True)

        def f(x, y, t, px, py, pt, ds, kk):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, {(0, "ds"): ds, (0, "k"): kk})
            return _normalized_loss(out)

        # single precision: a larger step, for the rounding errors of the arrival time
        # https://github.com/BLAST-ImpactX/impactx/issues/1482
        assert _gradcheck(f, (x, y, t, px, py, pt, ds, kk), single_eps=0.1)
    finally:
        sim.finalize()


@pytest.mark.parametrize("k", [2.0, -2.0, 0.0], ids=["focus", "defocus", "drift"])
def test_quad_gradcheck(k):
    """gradcheck of a quadrupole w.r.t. state, ds and k -- including k=0.

    The map is written with the focusing functions of z=k*s^2, which are analytic
    in k, so the gradient is smooth across focusing, defocusing and the drift k=0.
    """
    from impactx import autodiff

    sim = _make_sim([elements.Quad(ds=0.3, k=k, nslice=1, name="q")])
    try:
        x, y, t, px, py, pt, _ = autodiff.beam_state(sim, requires_grad=True)
        ds = autodiff.lattice_param(sim, 0, "ds", requires_grad=True)
        kk = autodiff.lattice_param(sim, 0, "k", requires_grad=True)

        def f(x, y, t, px, py, pt, ds, kk):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, {(0, "ds"): ds, (0, "k"): kk})
            return _normalized_loss(out)

        assert _gradcheck(f, (x, y, t, px, py, pt, ds, kk))
    finally:
        sim.finalize()


@pytest.mark.parametrize("int_order", [2, 4, 6])
@pytest.mark.parametrize(
    ("k", "unit"),
    [(2.0, 0), (-2.0, 0), (0.0, 0), (5.0, 1)],
    ids=["focus", "defocus", "drift", "si"],
)
def test_exactquad_gradcheck(int_order, k, unit):
    """gradcheck of an exact quadrupole w.r.t. state, ds and k.

    ExactQuad pushes with the symplectic integrator of its order: its VJP is the
    adjoint integrator with the VJPs of the integrator's maps. ds enters through the
    step sizes of the maps; the map with the quadrupole is written with the focusing
    functions of z=k*tau^2, smooth across focusing, defocusing and the drift k=0.
    """
    from impactx import autodiff

    quad = elements.ExactQuad(
        ds=0.3, k=k, unit=unit, int_order=int_order, mapsteps=3, nslice=2, name="q"
    )
    sim = _make_sim([quad])
    try:
        x, y, t, px, py, pt, _ = autodiff.beam_state(sim, requires_grad=True)
        ds = autodiff.lattice_param(sim, 0, "ds", requires_grad=True)
        kk = autodiff.lattice_param(sim, 0, "k", requires_grad=True)

        def f(x, y, t, px, py, pt, ds, kk):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, {(0, "ds"): ds, (0, "k"): kk})
            return _normalized_loss(out)

        assert _gradcheck(f, (x, y, t, px, py, pt, ds, kk))
    finally:
        sim.finalize()


def _coupled_linear_map(*, ds=0.5, name="lm"):
    """A LinearMap whose symplectic transport map couples the planes: a rolled
    quadrupole, a bend and a solenoid."""
    from impactx import Map6x6, RefPart

    ref = RefPart()
    ref.set_species("electron").set_kin_energy_MeV(100.0)
    total = np.eye(6)
    for el in (
        elements.Quad(ds=0.3, k=2.0, rotation=30.0),
        elements.Sbend(ds=0.5, rc=3.0),
        elements.Sol(ds=0.4, ks=1.5),
    ):
        total = np.array(el.transfer_map(ref).to_numpy()) @ total
    R = Map6x6.identity()
    for (i, j), v in np.ndenumerate(total):
        R[i + 1, j + 1] = float(v)
    return elements.LinearMap(R=R, ds=ds, name=name)


@pytest.mark.parametrize("model", ["linear_slac75", "linear_hwang_lee"])
@pytest.mark.parametrize("psi", [0.0, 0.1], ids=["psi0", "psi0.1"])
def test_dipedge_gradcheck(model, psi):
    """gradcheck of a bend edge w.r.t. the beam state, psi, rc, g and K2, for both
    linear models; psi = 0 as in the IOTA lattice."""
    from impactx import autodiff

    sim = _make_sim(
        [elements.DipEdge(psi=psi, rc=3.0, g=0.05, K2=0.5, model=model, name="e")]
    )
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        names = ("psi", "rc", "g", "K2")
        params = [autodiff.lattice_param(sim, 0, n) for n in names]

        def f(*args):
            values = dict(zip([(0, n) for n in names], args[6:]))
            beam = autodiff.BeamState(*args[:6])
            return _normalized_loss(autodiff.track_particles(sim, beam, values))

        assert _gradcheck(f, (*state[:6], *params))
    finally:
        sim.finalize()


def test_dipedge_nonlinear_model_rejected():
    """The VJP of DipEdge covers its linear models only: the backward pass recovers
    the beam with the reversed element, which inverts the nonlinear model only
    approximately. Differentiable tracking rejects it before it tracks."""
    from impactx import autodiff

    edge = elements.DipEdge(
        psi=0.1, rc=3.0, g=0.05, K2=0.5, model="nonlinear_hwang_lee", name="edge"
    )
    sim = _make_sim([edge])
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        before = [s.detach().clone() for s in state]
        with pytest.raises(RuntimeError, match="'edge': needs a linear model"):
            autodiff.track_particles(sim, state)
        for a, b in zip(autodiff.beam_state(sim), before):
            assert torch.equal(a, b)
    finally:
        sim.finalize()


def test_nonlinear_lens_gradcheck():
    """gradcheck of a nonlinear lens w.r.t. the beam state, knll and cnll: a VJP in
    complex arithmetic. With cnll = 1 mm, the beam (2e-4 m) reaches |zeta| ~ 0.3, well
    into the nonlinear range of the lens function F'(zeta)."""
    from impactx import autodiff

    sim = _make_sim([elements.NonlinearLens(knll=2.0e-9, cnll=1.0e-3, name="e")])
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        knll = autodiff.lattice_param(sim, 0, "knll")
        cnll = autodiff.lattice_param(sim, 0, "cnll")

        def f(x, y, t, px, py, pt, knll, cnll):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            params = {(0, "knll"): knll, (0, "cnll"): cnll}
            return _normalized_loss(autodiff.track_particles(sim, beam, params))

        assert _gradcheck(f, (*state[:6], knll, cnll))
    finally:
        sim.finalize()


@pytest.mark.parametrize(
    "phase", [-90.0, -60.0, 30.0], ids=["zero-crossing", "bunching", "debunching"]
)
def test_shortrf_gradcheck(phase):
    """gradcheck of a short RF cavity between drifts w.r.t. the beam state and the RF
    frequency, voltage and phase. With k t ~ 0.3 over the bunch, the kick is nonlinear
    in t; off the zero crossing, the cavity also changes the reference energy of the
    drift after it, and the gradients of V and phase include that change.

    The frequency enters in GHz, since gradcheck steps by an absolute eps. The calls
    of gradcheck all start from the same reference energy: track_particles() keeps the
    reference particle at the entrance."""
    from impactx import autodiff

    lattice = [
        elements.Drift(ds=0.5, nslice=1, name="d1"),
        elements.ShortRF(V=0.5, freq=5.0e11, phase=phase, name="rf"),
        elements.Drift(ds=0.5, nslice=1, name="d2"),
    ]
    sim = _make_sim(lattice)
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        freq_ghz = (autodiff.lattice_param(sim, 1, "freq") / 1e9).detach()
        freq_ghz.requires_grad_(True)
        voltage = autodiff.lattice_param(sim, 1, "V")
        rf_phase = autodiff.lattice_param(sim, 1, "phase")

        def f(x, y, t, px, py, pt, freq_ghz, voltage, rf_phase):
            params = {
                (1, "freq"): freq_ghz * 1e9,
                (1, "V"): voltage,
                (1, "phase"): rf_phase,
            }
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, params)
            return _normalized_loss(out)

        assert _gradcheck(f, (*state[:6], freq_ghz, voltage, rf_phase))
    finally:
        sim.finalize()


def _energy_lattice():
    """A ShortRF that changes the reference energy (by 0.5 MeV), after a drift and
    before elements whose maps depend on it, also through the rigidity (strengths in
    T/m). Its kick V k t is about the energy spread of the beam, so that two periods
    stay in the range where finite differences converge."""
    return [
        elements.Drift(ds=0.3, nslice=1, name="d0"),
        elements.ShortRF(V=1.0e-3, freq=5.0e10, phase=-60.0, name="rf"),
        elements.Drift(ds=0.4, nslice=2, name="d1"),
        elements.Quad(ds=0.2, k=2.0, nslice=2, name="q"),
        elements.ChrQuad(ds=0.2, k=-2.0, unit=1, nslice=1, name="cq"),
        elements.Sbend(ds=0.5, rc=3.0, nslice=2, name="b"),
        elements.ChrDrift(ds=0.3, nslice=1, name="cd"),
        elements.ExactDrift(ds=0.3, nslice=1, name="ed"),
        elements.ConstF(ds=0.3, kx=1.0, ky=-0.8, kt=1.0, nslice=1, name="cf"),
        elements.ExactQuad(
            ds=0.2, k=1.5, unit=1, int_order=4, mapsteps=2, nslice=1, name="eq"
        ),
    ]


def _energy_ring():
    """A compact period with a ShortRF, for two periods: the beam stays within a few
    times its size, so that finite differences converge."""
    return [
        elements.Drift(ds=0.2, nslice=1, name="d0"),
        elements.ShortRF(V=1.0e-3, freq=5.0e10, phase=-60.0, name="rf"),
        elements.Quad(ds=0.2, k=2.0, nslice=2, name="q"),
        elements.ChrDrift(ds=0.2, nslice=1, name="cd"),
        elements.Sbend(ds=0.3, rc=3.0, nslice=1, name="b"),
    ]


# 100 MeV protons: beta = 0.43, so that the maps depend strongly on the reference energy
_ENERGY_BEAM = dict(species="proton", kin_energy_MeV=100.0)


@pytest.mark.parametrize(
    "lattice,periods", [(_energy_lattice, 1), (_energy_ring, 2)], ids=["line", "ring"]
)
def test_reference_energy_gradcheck(lattice, periods):
    """gradcheck w.r.t. the voltage and phase of a ShortRF, through the reference
    energy it changes and the maps of all elements after it, and w.r.t. the reference
    energy at the entrance, with the exit energy in the loss. With two periods, the
    energy changes in both, and the first period carries the cotangent from the
    second.

    The voltage enters in units of 1e-3 and the frequency in GHz, since gradcheck
    steps by an absolute eps."""
    from impactx import autodiff

    sim = _make_sim(lattice(), **_ENERGY_BEAM)
    sim.periods = periods
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        voltage_milli = (autodiff.lattice_param(sim, 1, "V") * 1e3).detach()
        voltage_milli.requires_grad_(True)
        freq_ghz = (autodiff.lattice_param(sim, 1, "freq") / 1e9).detach()
        freq_ghz.requires_grad_(True)
        rf_phase = autodiff.lattice_param(sim, 1, "phase")

        def f(x, y, t, px, py, pt, kin_energy, voltage_milli, freq_ghz, rf_phase):
            params = {
                (1, "V"): voltage_milli * 1e-3,
                (1, "freq"): freq_ghz * 1e9,
                (1, "phase"): rf_phase,
            }
            beam = autodiff.BeamState(x, y, t, px, py, pt, kin_energy)
            out = autodiff.track_particles(sim, beam, params)
            return _normalized_loss(out) + 10.0 * out.kin_energy_MeV

        inputs = (*state, voltage_milli, freq_ghz, rf_phase)
        # in single precision, rounding errors of the arrival time dominate the finite
        # differences; the gradients w.r.t. the entrance energy and the RF parameters
        # are of order 1e4
        assert _gradcheck(f, inputs, single_atol=1e2 if periods == 1 else 5e2)
    finally:
        sim.finalize()


def test_reference_energy_shared_element():
    """A ShortRF at two lattice positions is one element: the gradients of its voltage
    and phase sum both energy changes, each through the maps after it, also when the
    parameters are named at the later position only."""
    from impactx import autodiff

    rf = elements.ShortRF(V=1.0e-3, freq=5.0e10, phase=-60.0, name="rf")
    lattice = [
        rf,
        elements.Drift(ds=0.4, nslice=2, name="d"),
        rf,
        elements.Quad(ds=0.2, k=2.0, nslice=2, name="q"),
    ]
    sim = _make_sim(lattice, **_ENERGY_BEAM)
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        voltage_milli = (autodiff.lattice_param(sim, 2, "V") * 1e3).detach()
        voltage_milli.requires_grad_(True)
        rf_phase = autodiff.lattice_param(sim, 2, "phase")

        def f(x, y, t, px, py, pt, voltage_milli, rf_phase):
            params = {(2, "V"): voltage_milli * 1e-3, (2, "phase"): rf_phase}
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, params)
            return _normalized_loss(out)

        assert _gradcheck(f, (*state[:6], voltage_milli, rf_phase))
    finally:
        sim.finalize()


def test_reference_energy_cotangent():
    """The backward pass with and without the cotangent of the reference energy.

    It changes only the gradients of the parameters that change the reference energy
    (V and phase of the ShortRF), here by 0.6 % and 2 %: the state cotangents and the
    other gradients stay those of the backward pass without it. Without a request, the
    backward pass carries it from the elements of param_elements that change the
    reference energy."""
    from impactx import autodiff

    sim = _make_sim(_energy_lattice(), **_ENERGY_BEAM)
    try:
        impactx_pybind.add_cotangent_components(sim, False)
        names = impactx_pybind.adjoint_cotangent_names
        state0 = autodiff.beam_state(sim)
        ref0 = sim.beam.ref.copy()
        positions = list(range(len(sim.lattice)))

        def backward(reference_energy):
            sim.beam.set_ref_particle(ref0)
            autodiff.set_beam_state(sim, state0)
            sim.track_particles()
            ones = torch.ones_like(autodiff.beam_state(sim).x)
            autodiff._scatter(sim, names, [ones] * 6)
            grads = impactx_pybind.track_particles_adjoint(
                sim, positions, reference_energy
            )
            return grads, [_np(g).copy() for g in autodiff._gather(sim, names)]

        assert impactx_pybind.reference_energy_params(sim, 1) == [1, 2]  # V, phase
        for i in positions[2:] + [0]:
            assert impactx_pybind.reference_energy_params(sim, i) == []

        without = impactx_pybind.ReferenceEnergyAdjoint()
        with_energy = impactx_pybind.ReferenceEnergyAdjoint()
        with_energy.elements = [1]
        grads_without, cot_without = backward(without)
        grads_with, cot_with = backward(with_energy)
        grads_default, cot_default = backward(None)

        tol = 1e-12 if state0.x.dtype == torch.float64 else 1e-5
        for a, b in zip(cot_with, cot_without):
            np.testing.assert_allclose(a, b, rtol=tol, atol=tol * np.abs(b).max())
        for i in positions:
            if i != 1:
                # single precision: relative to the largest gradient of the element
                atol = 0.0 if _DOUBLE else tol * np.abs(grads_without[i]).max()
                np.testing.assert_allclose(
                    grads_with[i], grads_without[i], rtol=tol, atol=atol
                )
        np.testing.assert_allclose(grads_with[1][0], grads_without[1][0], rtol=tol)
        for slot in (1, 2):  # V, phase
            assert abs(grads_with[1][slot] - grads_without[1][slot]) > 1e-3 * abs(
                grads_with[1][slot]
            ), (slot, grads_with[1], grads_without[1])
        for a, b in zip(grads_default, grads_with):
            np.testing.assert_array_equal(a, b)
        for a, b in zip(cot_default, cot_with):
            np.testing.assert_array_equal(a, b)

        not_changing = impactx_pybind.ReferenceEnergyAdjoint()
        not_changing.elements = [3]
        with pytest.raises(RuntimeError, match="does not change the reference energy"):
            backward(not_changing)
        outside = impactx_pybind.ReferenceEnergyAdjoint()
        outside.elements = [len(sim.lattice)]
        with pytest.raises(IndexError, match="reference_energy"):
            backward(outside)
    finally:
        sim.finalize()


def test_backward_keeps_latest_entrance_energy():
    """A backward pass leaves the entrance energy as it found it, like the
    parameters: set by the latest forward pass, also when that is not its own. Its
    gradients are those of its own forward pass."""
    from impactx import autodiff

    sim = _make_sim(_energy_lattice(), **_ENERGY_BEAM)
    try:
        state = autodiff.beam_state(sim)
        # both entrance energies differ from the one of the simulation, so that both
        # forward passes set theirs
        e1 = (state.kin_energy_MeV + 0.5).requires_grad_(True)
        e2 = (state.kin_energy_MeV + 1.0).requires_grad_(True)
        beam1 = state._replace(kin_energy_MeV=e1)
        beam2 = state._replace(kin_energy_MeV=e2)

        out1 = autodiff.track_particles(sim, beam1)
        ref1 = _ref_values(sim.beam.ref)
        loss1 = _normalized_loss(out1)
        out2 = autodiff.track_particles(sim, beam2)
        ref2 = _ref_values(sim.beam.ref)
        assert not np.array_equal(ref1, ref2)

        loss1.backward()
        np.testing.assert_array_equal(_ref_values(sim.beam.ref), ref2)
        grad_interleaved = float(e1.grad)

        e1.grad = None
        _normalized_loss(autodiff.track_particles(sim, beam1)).backward()
        assert float(e1.grad) == grad_interleaved
        del out2
    finally:
        sim.finalize()


def test_track_after_plain_tracking():
    """Differentiable tracking of a simulation that already tracked without gradients,
    and plain tracking after it: the beam's cotangent attributes, added after the first
    collection of lost particles, are copied by name into the lost particles."""
    from impactx import autodiff

    lattice = [
        elements.Drift(ds=0.5, nslice=2, name="d"),
        elements.Quad(ds=0.3, k=1.5, nslice=2, name="q"),
    ]
    sim = _make_sim(lattice)
    try:
        state = autodiff.beam_state(sim)
        sim.track_particles()

        autodiff.set_beam_state(sim, state)
        x = state.x.clone().requires_grad_(True)
        out = autodiff.track_particles(sim, state._replace(x=x))
        _normalized_loss(out).backward()
        assert x.grad is not None

        autodiff.set_beam_state(sim, state)
        sim.track_particles()
        for a, b in zip(autodiff.beam_state(sim), out):
            np.testing.assert_array_equal(_np(a), _np(b))
    finally:
        sim.finalize()


def _iota_period(ns=1):
    """One period of the IOTA ring of examples/iota_lattice/run_iotalattice_sdep.py,
    without its monitors: drifts, quadrupoles, sector bends with their edges (DipEdge,
    linear model), and the nonlinear insert of 18 thin NonlinearLens segments. As in
    the example, elements are shared between lattice positions."""
    drifts = dict(
        dra1=0.9125, dra2=0.135, dra3=0.725, dra4=0.145, dra5=0.3405,
        drb1=0.3205, drb2=0.14, drb3=0.1525, drb4=0.31437095,
        drc1=0.42437095, drc2=0.355, dnll=1.8,
        drd1=0.62437095, drd2=0.42, drd3=1.625, drd4=0.6305,
        dre1=0.5305, dre2=1.235, dre3=0.8075,
    )  # fmt: skip
    quads = dict(
        qa1=-8.78017699, qa2=13.24451745, qa3=-13.65151327, qa4=19.75138652,
        qb1=-10.84199727, qb2=16.24844348, qb3=-8.27411104, qb4=-7.45719247,
        qb5=14.03362243, qb6=-12.23595641, qc1=-13.18863768, qc2=11.50601829,
        qc3=-11.10445869, qd1=-6.78179218, qd2=5.19026998, qd3=-5.8586173,
        qd4=4.62460039, qe1=-4.49607687, qe2=6.66737146, qe3=-6.69148177,
    )  # fmt: skip
    el = {n: elements.Drift(name=n, ds=ds, nslice=ns) for n, ds in drifts.items()}
    el |= {n: elements.Quad(name=n, ds=0.21, k=k, nslice=ns) for n, k in quads.items()}
    for angle, rc, ds in ((30, 0.822230996255981, 0.4305191429),
                          (60, 0.772821121503940, 0.8092963858)):  # fmt: skip
        el[f"sbend{angle}"] = elements.Sbend(name=f"sbend{angle}", ds=ds, rc=rc)
        el[f"edge{angle}"] = elements.DipEdge(
            name=f"edge{angle}", psi=0.0, rc=rc, g=0.058, K2=0.5
        )

    # the nonlinear insert: 18 thin lenses, with strength and scale following beta
    length, n_lenses, tune, c, t_strength = 1.8, 18, 0.3, 0.01, 0.4
    ds = length / n_lenses
    dr = elements.Drift(name="dr", ds=ds / 2, nslice=1)
    beta_star = length / 2 / math.tan(math.pi * tune)
    nll = []
    for j in range(n_lenses):
        s = -length / 2 + ds / 2 + j * ds
        beta = beta_star * (1 + (2 * s * math.tan(math.pi * tune) / length) ** 2)
        lens = elements.NonlinearLens(
            name=f"nllens{j}",
            knll=t_strength * c**2 * ds / beta,
            cnll=c * math.sqrt(beta),
        )
        nll += [dr, lens, dr]

    before = [
        el[n]
        for n in "dra1 qa1 dra2 qa2 dra3 qa3 dra4 qa4 dra5 edge30 sbend30 edge30 "
        "drb1 qb1 drb2 qb2 drb2 qb3 drb3".split()
    ]
    after = [
        el[n]
        for n in "drb3 qb4 drb2 qb5 drb2 qb6 drb4 edge60 sbend60 edge60 drc1 qc1 "
        "drc2 qc2 drc2 qc3 drc1 edge60 sbend60 edge60 drd1 qd1 drd2 qd2 drd3 qd3 drd2 "
        "qd4 drd4 edge30 sbend30 edge30 dre1 qe1 dre2 qe2 dre3".split()
    ]
    return (
        nll + after + [el["qe3"]] + after[::-1] + [el["dnll"]] + before[::-1] + before
    )


# the beam of the IOTA example: 2.5 MeV protons
_IOTA_LAMBDAS = dict(
    lambdaX=1.865379469388e-003,
    lambdaY=2.0192133150418e-003,
    lambdaT=1.0e-3,
    lambdaPx=1.402566720991e-003,
    lambdaPy=9.57593913381e-004,
    lambdaPt=0.0,
    muxpx=0.482260919078473,
    muypy=0.762127656873158,
    mutpt=0.0,
)


def test_iota_period_gradients():
    """Gradients through one period of the IOTA ring (examples/iota_lattice), with its
    bend edges and its nonlinear insert.

    The parameter gradients of an edge that sits at four lattice positions, of a
    quadrupole and of a lens segment, and the directional derivative w.r.t. the beam
    state agree with central finite differences; the backward pass recovers the
    initial beam.
    """
    from impactx import autodiff

    lattice = _iota_period()
    sim = _make_sim(
        lattice,
        npart=16,
        species="proton",
        kin_energy_MeV=2.5,
        lambdas=_IOTA_LAMBDAS,
    )
    try:
        position = {e.name: i for i, e in reversed(list(enumerate(lattice)))}
        keys = [
            (position["edge30"], "K2"),
            (position["qa1"], "k"),
            (position["nllens9"], "knll"),
            (position["nllens9"], "cnll"),
        ]
        # pt is 0 in this beam: unit scale
        scales = (1.9e-3, 2.0e-3, 1.0e-3, 1.4e-3, 9.6e-4, 1.0)
        state0 = autodiff.beam_state(sim)

        def loss_at(state, values):
            params = {
                k: torch.tensor(v, dtype=torch.float64) for k, v in values.items()
            }
            return float(
                _normalized_loss(autodiff.track_particles(sim, state, params), scales)
            )

        state = _leaves(state0)
        params = {k: autodiff.lattice_param(sim, *k) for k in keys}
        _normalized_loss(
            autodiff.track_particles(sim, state, params), scales
        ).backward()

        # the backward pass recovers the initial beam
        atol = 1e-11 if _DOUBLE else 2e-4
        for a, b, scale in zip(autodiff.beam_state(sim), state0, scales):
            assert torch.allclose(a, b, rtol=0, atol=atol * scale)

        rtol = 1e-6 if _DOUBLE else 1e-2
        values = {k: float(p) for k, p in params.items()}
        for k in keys:
            h = (1e-6 if _DOUBLE else 1e-2) * abs(values[k])
            fd = (
                loss_at(state0, values | {k: values[k] + h})
                - loss_at(state0, values | {k: values[k] - h})
            ) / (2 * h)
            assert np.isclose(float(params[k].grad), fd, rtol=rtol, atol=0), (
                f"{k}: adjoint {float(params[k].grad)} vs FD {fd}"
            )

        rng = np.random.default_rng(7)
        direction = [
            torch.as_tensor(rng.standard_normal(len(s)), dtype=s.dtype) * scale
            for s, scale in zip(state0, scales[:5] + (0.0,))
        ]
        h = 1e-6 if _DOUBLE else 1e-2
        plus = autodiff.BeamState(
            *(s + h * d.to(s.device) for s, d in zip(state0, direction))
        )
        minus = autodiff.BeamState(
            *(s - h * d.to(s.device) for s, d in zip(state0, direction))
        )
        fd = (loss_at(plus, values) - loss_at(minus, values)) / (2 * h)
        adjoint = sum(
            float((s.grad * d.to(s.device)).sum()) for s, d in zip(state, direction)
        )
        assert np.isclose(adjoint, fd, rtol=rtol, atol=0), (
            f"state: adjoint directional derivative {adjoint} vs FD {fd}"
        )
    finally:
        sim.finalize()


def test_linearmap_gradcheck():
    """gradcheck of a LinearMap w.r.t. the state and ds; the map does not depend on
    ds, so its gradient is zero."""
    from impactx import autodiff

    sim = _make_sim([_coupled_linear_map()])
    try:
        x, y, t, px, py, pt, _ = autodiff.beam_state(sim, requires_grad=True)
        ds = autodiff.lattice_param(sim, 0, "ds", requires_grad=True)

        def f(x, y, t, px, py, pt, ds):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, {(0, "ds"): ds})
            return _normalized_loss(out)

        assert _gradcheck(f, (x, y, t, px, py, pt, ds))
        f(x, y, t, px, py, pt, ds).backward()
        assert float(ds.grad) == 0.0
    finally:
        sim.finalize()


def test_linearmap_between_quads_gradcheck():
    """Gradients pass through a LinearMap: gradcheck w.r.t. the state and the k of
    the quadrupoles before and after it."""
    from impactx import autodiff

    sim = _make_sim(
        [
            elements.Quad(ds=0.3, k=1.5, nslice=1, name="q1"),
            _coupled_linear_map(),
            elements.Quad(ds=0.3, k=-1.2, nslice=1, name="q2"),
        ]
    )
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        k1 = autodiff.lattice_param(sim, 0, "k", requires_grad=True)
        k2 = autodiff.lattice_param(sim, 2, "k", requires_grad=True)

        def f(x, y, t, px, py, pt, k1, k2):
            params = {(0, "k"): k1, (2, "k"): k2}
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, params)
            return _normalized_loss(out)

        assert _gradcheck(f, (*state[:6], k1, k2))
    finally:
        sim.finalize()


def test_linearmap_not_symplectic_raises():
    """The backward pass inverts a LinearMap with its symplectic inverse: a transport
    map that is not symplectic is rejected before tracking (track) and before the
    backward pass (track_particles_adjoint), with the beam and lattice unchanged."""
    from impactx import Map6x6, autodiff

    R = Map6x6.identity()
    R[1, 1] = 2.0
    sim = _make_sim([elements.LinearMap(R=R, ds=0.5, name="stretch")])
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        with pytest.raises(RuntimeError, match="not symplectic"):
            autodiff.track_particles(sim, state)

        sim.track_particles()  # the forward push needs no inverse
        final = [_np(s).copy() for s in autodiff.beam_state(sim)]
        impactx_pybind.add_cotangent_components(sim, False)
        with pytest.raises(RuntimeError, match="not symplectic"):
            impactx_pybind.track_particles_adjoint(sim)
        for a, b in zip(autodiff.beam_state(sim), final):
            np.testing.assert_array_equal(_np(a), b)
        element = sim.lattice[0]
        assert element.R[1, 1] == 2.0 and element.ds == 0.5  # not reversed
    finally:
        sim.finalize()


def test_linearmap_inverse_not_symplectic_raises():
    """The backward pass reverses the inverse map too, whose symplecticity check
    rounds differently: a map whose check passes, but not that of its inverse, is
    rejected before tracking, with the beam and lattice unchanged.

    A strong x-px scaling with one perturbed entry: its residual R^T J R - J is that
    of the perturbation divided by the scaling, that of the inverse map is not."""
    from impactx import Config, Map6x6, autodiff

    single = Config.precision_particles == "SINGLE"
    perturbation = 5.0e-4 if single else 5.0e-10  # tolerance 1e-4 or 1e-10
    R = Map6x6.identity()
    R[1, 1] = 100.0
    R[2, 2] = 0.01
    R[1, 3] = perturbation
    sim = _make_sim([elements.LinearMap(R=R, ds=0.5, name="squeeze")])
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        before = [_np(s).copy() for s in state]
        with pytest.raises(RuntimeError, match="not symplectic"):
            autodiff.track_particles(sim, state)
        for a, b in zip(autodiff.beam_state(sim), before):
            np.testing.assert_array_equal(_np(a), b)
        element = sim.lattice[0]
        assert element.R[1, 1] == 100.0 and element.R[1, 3] == R[1, 3]
        assert element.ds == 0.5
    finally:
        sim.finalize()


@pytest.mark.parametrize(
    "misalignment",
    [{"dx": 1e-4}, {"dy": -1e-4}, {"rotation": 0.5}],
    ids=["dx", "dy", "rotation"],
)
def test_misaligned_element_rejected(misalignment):
    """The VJPs do not cover element misalignment yet: a misaligned element is
    rejected before tracking (track) and before the backward pass
    (track_particles_adjoint), with the beam and lattice unchanged."""
    from impactx import autodiff

    lattice = [
        elements.Drift(ds=0.5, nslice=1, name="d"),
        elements.Quad(ds=0.25, k=2.0, nslice=1, name="q", **misalignment),
    ]
    sim = _make_sim(lattice)
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        with pytest.raises(
            RuntimeError, match=r"misalignment.*\n.*element 1: Quad 'q'"
        ):
            autodiff.track_particles(sim, state)

        sim.track_particles()  # the forward push covers misalignment
        final = [_np(s).copy() for s in autodiff.beam_state(sim)]
        impactx_pybind.add_cotangent_components(sim, False)
        with pytest.raises(RuntimeError, match="misalignment"):
            impactx_pybind.track_particles_adjoint(sim)
        for a, b in zip(autodiff.beam_state(sim), final):
            np.testing.assert_array_equal(_np(a), b)
        assert sim.lattice[1].ds == 0.25 and sim.lattice[1].k == 2.0  # not reversed
    finally:
        sim.finalize()


def test_negative_element_positions():
    """A parameter passed at a negative lattice position, counted from the end, gets
    the gradient of the same parameter passed at its position from the start (bitwise,
    in one simulation, see _make_sim)."""
    from impactx import autodiff

    sim = _make_sim(_drift_chrquad())
    try:
        state0 = autodiff.beam_state(sim)

        def gradients(position):
            state = _leaves(state0)
            k = autodiff.lattice_param(sim, position, "k")
            ds = autodiff.lattice_param(sim, position - 1, "ds")
            params = {(position, "k"): k, (position - 1, "ds"): ds}
            _normalized_loss(autodiff.track_particles(sim, state, params)).backward()
            return [_np(s.grad) for s in state[:6]] + [float(k.grad), float(ds.grad)]

        from_end, from_start = gradients(-1), gradients(1)
    finally:
        sim.finalize()

    for a, b in zip(from_end, from_start):
        np.testing.assert_array_equal(a, b)


def test_elements_by_name():
    """lattice_param and track take an element's name instead of its position, with
    the same gradients (bitwise, in one simulation, see _make_sim), also for an element
    at several positions. Names that do not stand for one element raise."""
    from impactx import autodiff

    q1 = elements.Quad(ds=0.3, k=1.3, nslice=2, name="q1")
    sim = _make_sim(
        [
            elements.Empty(),  # has no name
            elements.Drift(ds=0.5, nslice=1, name="d"),
            q1,
            elements.Drift(ds=0.4, nslice=1, name="d"),  # another drift, same name
            q1,  # the same quadrupole again
            elements.Quad(ds=0.2, k=-0.7, nslice=1),  # unnamed
        ]
    )
    try:
        state0 = autodiff.beam_state(sim)

        def gradients(element):
            state = _leaves(state0)
            k = autodiff.lattice_param(sim, element, "k")
            assert float(k.detach()) == q1.k
            out = autodiff.track_particles(sim, state, {(element, "k"): k})
            _normalized_loss(out).backward()
            return [_np(s.grad) for s in state[:6]] + [float(k.grad)]

        by_name = gradients("q1")
        for position in (2, 4, -2):
            for a, b in zip(by_name, gradients(position)):
                np.testing.assert_array_equal(a, b)

        # a list of parameters gives the params of track
        params = autodiff.lattice_param(sim, [("q1", "k"), (5, "k"), (1, "ds")])
        assert list(params) == [("q1", "k"), (5, "k"), (1, "ds")]
        assert [float(p.detach()) for p in params.values()] == [
            q1.k,
            sim.lattice[5].k,
            sim.lattice[1].ds,
        ]
        assert all(p.requires_grad for p in params.values())
        _normalized_loss(autodiff.track_particles(sim, state0, params)).backward()
        tol = 1e-12 if state0.x.dtype == torch.float64 else 1e-5
        np.testing.assert_allclose(float(params["q1", "k"].grad), by_name[-1], rtol=tol)
        assert autodiff.lattice_param(sim, []) == {}
        k = autodiff.lattice_param(sim, element="q1", element_param="k")
        assert float(k.detach()) == q1.k
        with pytest.raises(TypeError, match="needs the element_param"):
            autodiff.lattice_param(sim, "q1")
        for keys in (("q1", "k"), [("q1", "k", 1)], [1]):  # not a list of tuples
            with pytest.raises(TypeError, match="takes a list of"):
                autodiff.lattice_param(sim, keys)
        with pytest.raises(KeyError, match="element 'q1' has no differentiable"):
            autodiff.lattice_param(sim, [("q1", "knll")])

        # names do not need to be unique, but here they must stand for one element
        with pytest.raises(ValueError, match=r"'d' is ambiguous.*\[1, 3\]"):
            autodiff.lattice_param(sim, "d", "ds")
        k = autodiff.lattice_param(sim, "q1", "k")
        ds = autodiff.lattice_param(sim, 1, "ds")
        with pytest.raises(ValueError, match=r"'d' is ambiguous.*\[1, 3\]"):
            autodiff.track_particles(sim, state0, {("d", "ds"): ds})
        # a name is not a pattern, unlike in lattice.select
        for name in ("q", "q.", "q2", ""):
            with pytest.raises(KeyError, match="no element named"):
                autodiff.track_particles(sim, state0, {(name, "k"): k})
        with pytest.raises(ValueError, match="elements 'q1' and 4 are the same"):
            autodiff.track_particles(sim, state0, {("q1", "k"): k, (4, "k"): k})
        for position in (6, -7):
            with pytest.raises(IndexError, match="out of range"):
                autodiff.track_particles(sim, state0, {(position, "k"): k})
        with pytest.raises(TypeError):
            autodiff.lattice_param(sim, 2.5, "k")
    finally:
        sim.finalize()


def test_linearmap_R_gradients_match_torch():
    """The gradients w.r.t. the transport map R and the state equal those of the same
    map written in PyTorch: (x, px, y, py, t, pt)_out = R (x, px, y, py, t, pt)_in."""
    from impactx import autodiff

    sim = _make_sim([_coupled_linear_map()])
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        R = autodiff.lattice_param(sim, 0, "R")
        assert R.shape == (6, 6)
        weights = torch.arange(1.0, 7.0, dtype=state.x.dtype)

        def loss_of(out):  # out in (x, y, t, px, py, pt) order
            return torch.stack(
                [w * (o**2).sum() for w, o in zip(weights, out[:6])]
            ).sum()

        loss_of(autodiff.track_particles(sim, state, {(0, "R"): R})).backward()
        assert R.grad.shape == (6, 6)

        R_ref = R.detach().clone().requires_grad_(True)
        state_ref = [s.detach().clone().requires_grad_(True) for s in state[:6]]
        x, y, t, px, py, pt = state_ref
        vout = R_ref.to(x.device, x.dtype) @ torch.stack([x, px, y, py, t, pt])
        loss_of((vout[0], vout[2], vout[4], vout[1], vout[3], vout[5])).backward()

        tol = 1e-12 if x.dtype == torch.float64 else 1e-4
        for g, g_ref in zip(
            [R.grad, *[s.grad for s in state[:6]]],
            [R_ref.grad, *[s.grad for s in state_ref]],
        ):
            torch.testing.assert_close(
                g.to(g_ref.dtype), g_ref, rtol=tol, atol=tol * g_ref.abs().max().item()
            )
    finally:
        sim.finalize()


def test_linearmap_R_gradcheck_symplectic():
    """gradcheck w.r.t. a symmetric S of R = R0 exp(J S): R stays symplectic for every
    S, as the backward pass needs, and the gradients reach S through PyTorch."""
    from impactx import autodiff

    sim = _make_sim([_coupled_linear_map()])
    try:
        R0 = autodiff.lattice_param(sim, 0, "R", requires_grad=False)
        J = torch.tensor(np.kron(np.eye(3), [[0.0, 1.0], [-1.0, 0.0]]), dtype=R0.dtype)
        iu = torch.triu_indices(6, 6)
        rng = np.random.default_rng(3)
        s0 = torch.tensor(0.1 * rng.standard_normal(iu.shape[1]), dtype=R0.dtype)
        s0.requires_grad_(True)

        def R_of(s):
            upper = torch.zeros(6, 6, dtype=s.dtype).index_put((iu[0], iu[1]), s)
            S = upper + upper.T - torch.diag(upper.diagonal())
            return R0 @ torch.linalg.matrix_exp(J @ S)

        state = autodiff.beam_state(sim, requires_grad=True)

        def f(x, y, t, px, py, pt, s):
            beam = autodiff.BeamState(x, y, t, px, py, pt)
            out = autodiff.track_particles(sim, beam, {(0, "R"): R_of(s)})
            return _normalized_loss(out)

        assert _gradcheck(f, (*state[:6], s0))
    finally:
        sim.finalize()


def _mixed_lattice():
    """Two quadrupoles around a drift and a LinearMap."""
    return [
        elements.Quad(ds=0.3, k=1.5, nslice=2, name="q1"),
        elements.Drift(ds=0.4, nslice=2, name="d"),
        _coupled_linear_map(),
        elements.Quad(ds=0.3, k=-1.2, nslice=2, name="q2"),
    ]


def test_param_elements_skip_unrequested_gradients():
    """Only the lattice positions in param_elements compute parameter gradients (by
    default none); the others report zeros, and the state cotangents and the listed
    gradients are those of a run that computes all of them."""
    from impactx import autodiff

    sim = _make_sim(_mixed_lattice())
    try:
        impactx_pybind.add_cotangent_components(sim, False)
        names = impactx_pybind.adjoint_cotangent_names
        state0 = autodiff.beam_state(sim)
        ref0 = sim.beam.ref.copy()

        def backward(param_elements):
            sim.beam.set_ref_particle(ref0)
            autodiff.set_beam_state(sim, state0)
            sim.track_particles()
            ones = torch.ones_like(autodiff.beam_state(sim).x)
            autodiff._scatter(sim, names, [ones] * 6)
            grads = impactx_pybind.track_particles_adjoint(sim, param_elements)
            return grads, [_np(g).copy() for g in autodiff._gather(sim, names)]

        grads_all, cot_all = backward(list(range(len(sim.lattice))))
        grads_0, cot_0 = backward([0])
        grads_none, cot_none = backward(None)
        tol = 1e-12 if state0.x.dtype == torch.float64 else 1e-5
        np.testing.assert_allclose(grads_0[0], grads_all[0], rtol=tol)
        for g in grads_0[1:] + grads_none:
            assert not np.any(g), g
        assert np.any(grads_all[2])  # the LinearMap's R gradients were computed
        for cot in (cot_0, cot_none):
            for a, b in zip(cot, cot_all):
                np.testing.assert_allclose(a, b, rtol=tol, atol=tol * np.abs(b).max())

        with pytest.raises(IndexError, match="param_elements"):
            backward([4])
    finally:
        sim.finalize()


def test_missing_cotangents_raise():
    """The backward pass needs the cotangent components, seeded by the caller: without
    them it raises, with the beam unchanged."""
    from impactx import autodiff

    sim = _make_sim([elements.Drift(ds=0.5, nslice=1, name="d")])
    try:
        sim.track_particles()
        final = [_np(s).copy() for s in autodiff.beam_state(sim)]
        with pytest.raises(RuntimeError, match="add_cotangent_components"):
            impactx_pybind.track_particles_adjoint(sim)
        for a, b in zip(autodiff.beam_state(sim), final):
            np.testing.assert_array_equal(_np(a), b)
    finally:
        sim.finalize()


def test_requested_params_only():
    """The gradients of a quadrupole's k and of the state do not depend on which other
    parameters are passed (the others' gradients are not computed); in one simulation
    (see _make_sim)."""
    from impactx import autodiff

    sim = _make_sim(_mixed_lattice())
    try:
        state0 = autodiff.beam_state(sim)

        def gradients(all_params):
            state = _leaves(state0)
            k = autodiff.lattice_param(sim, 0, "k")
            params = {(0, "k"): k}
            if all_params:
                params.update(
                    {
                        (1, "ds"): autodiff.lattice_param(sim, 1, "ds"),
                        (2, "R"): autodiff.lattice_param(sim, 2, "R"),
                        (3, "k"): autodiff.lattice_param(sim, 3, "k"),
                    }
                )
            out = autodiff.track_particles(sim, state, params)
            torch.stack([(o**2).sum() for o in out[:6]]).sum().backward()
            return [k.grad.clone()] + [s.grad.clone() for s in state[:6]]

        only_k, everything = gradients(False), gradients(True)
    finally:
        sim.finalize()

    tol = 1e-12 if only_k[1].dtype == torch.float64 else 1e-5
    for a, b in zip(only_k, everything):
        torch.testing.assert_close(a, b, rtol=tol, atol=tol * b.abs().max().item())


@pytest.mark.parametrize("which", ["quad_k", "linearmap_R"])
def test_backward_uses_its_forward_params(which):
    """A backward pass runs with the parameter values of its own forward pass, also
    after another forward pass set other values (bitwise the same gradients), and
    leaves the parameters as it found them."""
    from impactx import autodiff

    if which == "quad_k":
        sim = _make_sim([elements.Quad(ds=0.5, k=1.0, nslice=4, name="q")], npart=64)
        key, other = (0, "k"), torch.tensor(2.0, dtype=torch.float64)
    else:
        sim = _make_sim([_coupled_linear_map()], npart=64)
        key, other = (0, "R"), torch.eye(6, dtype=torch.float64)  # symplectic
    try:
        state = autodiff.beam_state(sim, requires_grad=False)
        p0 = autodiff.lattice_param(sim, *key, requires_grad=False)

        def forward():
            x = _leaves(state)
            p = p0.clone().requires_grad_(True)
            out = autodiff.track_particles(sim, x, {key: p})
            return x, p, sum((o**2).sum() for o in out[:6])

        x, p, loss = forward()
        loss.backward()
        expected = [p.grad, *[s.grad for s in x[:6]]]

        x, p, loss = forward()
        autodiff.track_particles(sim, state, {key: other})  # another forward pass
        loss.backward()
        for g, g_ref in zip([p.grad, *[s.grad for s in x[:6]]], expected):
            assert torch.equal(g, g_ref)
        held = autodiff.lattice_param(sim, *key, requires_grad=False)
        assert torch.equal(held, other.to(held.dtype))
    finally:
        sim.finalize()


@pytest.mark.parametrize("change", ["append", "periods"])
def test_backward_rejects_changed_lattice(change):
    """Changing the lattice's elements or periods between a forward pass and its
    backward pass raises, before the backward pass changes the beam."""
    from impactx import autodiff

    sim = _make_sim([elements.Drift(ds=0.5, nslice=1, name="d")])
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        out = autodiff.track_particles(sim, state)
        final = [o.detach().clone() for o in autodiff.beam_state(sim)]
        if change == "append":
            sim.lattice.append(elements.Drift(ds=0.5, nslice=1, name="d2"))
        else:
            sim.periods = 2
        with pytest.raises(RuntimeError, match="changed its elements or periods"):
            sum((o**2).sum() for o in out[:6]).backward()
        for a, b in zip(autodiff.beam_state(sim), final):
            assert torch.equal(a, b)
    finally:
        sim.periods = 1  # ParmParse values outlive the simulation
        sim.finalize()


@pytest.mark.parametrize("bc", ["periodic", "reflecting", "absorbing"])
def test_particle_boundary_rejected(bc):
    """Particle boundary conditions other than open act in the forward pass only: the
    differentiable tracking rejects them before it starts."""
    from impactx import autodiff

    sim = _make_sim([elements.Drift(ds=0.5, nslice=1, name="d")])
    try:
        sim.particle_bc = bc
        state = autodiff.beam_state(sim, requires_grad=True)
        with pytest.raises(RuntimeError, match="particle boundary"):
            autodiff.track_particles(sim, state)
    finally:
        sim.particle_bc = "open"  # ParmParse values outlive the simulation
        sim.finalize()


def test_hooks_rejected():
    """User hooks run in the forward pass only: the differentiable tracking rejects
    them before it starts, and so does the backward pass itself."""
    from impactx import autodiff

    sim = _make_sim([elements.Drift(ds=0.5, nslice=1, name="d")])
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        sim.hook["before_slice"] = lambda sim: None
        with pytest.raises(RuntimeError, match="hooks.*before_slice"):
            autodiff.track_particles(sim, state)

        impactx_pybind.add_cotangent_components(sim, False)
        with pytest.raises(RuntimeError, match="hooks"):
            impactx_pybind.track_particles_adjoint(sim)
    finally:
        del sim.hook["before_slice"]
        sim.finalize()


def test_particle_loss_rejected():
    """The backward pass cannot recover particles lost in the forward pass: an
    aperture that loses particles raises, one that loses none leaves the gradients
    unchanged (bitwise, in one simulation, see _make_sim)."""
    from impactx import autodiff

    def lattice(aperture):
        return [
            elements.Drift(
                ds=0.5, nslice=1, name="d", aperture_x=aperture, aperture_y=aperture
            )
        ]

    def gradients(sim, state0):
        state = _leaves(state0)
        out = autodiff.track_particles(sim, state)
        torch.stack([(o**2).sum() for o in out[:6]]).sum().backward()
        return [s.grad.clone() for s in state[:6]]

    sim = _make_sim(lattice(1.0e-5))  # far inside the beam (lambdaX = 2e-4 m)
    try:
        with pytest.raises(RuntimeError, match="particles were lost"):
            gradients(sim, autodiff.beam_state(sim))
    finally:
        sim.finalize()

    sim = _make_sim(lattice(1.0))
    try:
        state0 = autodiff.beam_state(sim)
        wide = gradients(sim, state0)
        sim.lattice[0].aperture_x = 0.0  # 0: no aperture
        sim.lattice[0].aperture_y = 0.0
        without = gradients(sim, state0)
    finally:
        sim.finalize()
    for a, b in zip(wide, without):
        assert torch.equal(a, b)


def test_set_beam_state_length_checked():
    """Writing the beam state needs one value per particle."""
    from impactx import autodiff

    sim = _make_sim([elements.Drift(ds=0.5, nslice=1, name="d")])
    try:
        state = autodiff.beam_state(sim)
        with pytest.raises(ValueError, match="particles on this rank"):
            autodiff.set_beam_state(sim, state._replace(x=state.x[:-1]))
    finally:
        sim.finalize()


def test_beam_state_fields():
    """A BeamState has the coordinates and the kinetic energy of the reference
    particle: beam_state reads it, with gradients for the fields that requires_grad
    names, set_beam_state writes it, and track_particles returns the exit energy."""
    from impactx import autodiff

    lattice = [
        elements.Drift(ds=0.3, nslice=1, name="d"),
        elements.ShortRF(V=1.0e-3, freq=5.0e10, phase=-60.0, name="rf"),
    ]
    sim = _make_sim(lattice, **_ENERGY_BEAM)
    try:
        state = autodiff.beam_state(sim)
        assert isinstance(state, autodiff.BeamState)
        assert state._fields == ("x", "y", "t", "px", "py", "pt", "kin_energy_MeV")
        energy = state.kin_energy_MeV
        assert energy.shape == () and energy.dtype == torch.float64
        assert float(energy) == sim.beam.ref.kin_energy_MeV
        assert not any(s.requires_grad for s in state)

        for requires_grad, wanted in (
            (True, state._fields),
            ("kin_energy_MeV", ("kin_energy_MeV",)),
            (("x", "px"), ("x", "px")),
        ):
            beam = autodiff.beam_state(sim, requires_grad=requires_grad)
            assert [s.requires_grad for s in beam] == [
                f in wanted for f in state._fields
            ]
        with pytest.raises(ValueError, match="unknown fields.*'z'"):
            autodiff.beam_state(sim, requires_grad=("x", "z"))
        for beam in (state[:5], state.x):
            with pytest.raises(TypeError, match="the beam is a BeamState"):
                autodiff.track_particles(sim, beam)

        # the exit energy: that of the reference particle at the exit, as a 0-d tensor
        ref_exit = sim.beam.ref.copy()
        sim.track_reference(ref_exit)
        assert ref_exit.kin_energy_MeV != float(energy)  # the cavity changes it
        for kin_energy in (energy, float(energy), None):
            out = autodiff.track_particles(
                sim, state._replace(kin_energy_MeV=kin_energy)
            )
            assert out.kin_energy_MeV.shape == ()
            assert float(out.kin_energy_MeV) == ref_exit.kin_energy_MeV

        # set_beam_state writes the energy into the reference particle, unless None
        autodiff.set_beam_state(sim, state._replace(kin_energy_MeV=energy + 1.0))
        assert sim.beam.ref.kin_energy_MeV == pytest.approx(float(energy) + 1.0)
        autodiff.set_beam_state(sim, state._replace(kin_energy_MeV=None))
        assert sim.beam.ref.kin_energy_MeV == pytest.approx(float(energy) + 1.0)
        autodiff.set_beam_state(sim, state)
        assert sim.beam.ref.kin_energy_MeV == pytest.approx(float(energy))
        for a, b in zip(autodiff.beam_state(sim)[:6], state[:6]):
            assert torch.equal(a, b)
    finally:
        sim.finalize()


def test_no_grad_identity():
    """track_particles reproduces the plain, gradient-free track_particles output."""
    from impactx import autodiff

    sim = _make_sim([elements.Drift(ds=0.5, nslice=2, name="d")])
    try:
        state = autodiff.beam_state(sim)  # initial beam, no requires_grad
        out_ad = [_np(o) for o in autodiff.track_particles(sim, state)]

        # reset to the same initial beam and run the ordinary tracker directly
        autodiff.set_beam_state(sim, state)
        sim.track_particles()
        ref = autodiff.beam_state(sim)

        for a, b in zip(out_ad, ref):
            np.testing.assert_allclose(a, _np(b), rtol=1e-12, atol=1e-14)
    finally:
        sim.finalize()


_REF_FIELDS = ("s", "x", "y", "z", "t", "px", "py", "pz", "pt")


def _ref_values(ref):
    return np.array([getattr(ref, f) for f in _REF_FIELDS])


def test_backward_recovers_primal_like_back_tracking():
    """The backward pass recovers the beam with the elements' own inverse push.

    So the recovered beam agrees with plain back-tracking (reverse each element, push
    it) from the same final state, to a few ULP; this needs the reference particle of
    every slice, which the backward pass recovers on the way. An element that pushes
    with an integrator (ExactQuad) recovers it in its adjoint integrator, with the
    maps of the reversed push. Afterwards, the reference particle is the entrance one.
    """
    from impactx import autodiff

    lattice = [
        elements.ExactDrift(ds=0.4, nslice=2, name="d1"),
        elements.ChrQuad(ds=0.3, k=1.5, nslice=3, name="q"),
        elements.Sbend(ds=1.0, rc=-3.0, nslice=2, name="b"),
        elements.ExactQuad(
            ds=0.3, k=-1.2, int_order=6, mapsteps=2, nslice=2, name="eq"
        ),
        elements.Drift(ds=0.2, nslice=1, name="d2"),
    ]
    sim = _make_sim(lattice)
    try:
        ref_entrance = _ref_values(sim.beam.ref)
        ref_exit = sim.beam.ref.copy()
        sim.track_reference(ref_exit)
        state = _leaves(autodiff.beam_state(sim))
        out = autodiff.track_particles(sim, state)

        # adjoint backward pass
        torch.stack([(o**2).sum() for o in out[:6]]).sum().backward()
        recovered = autodiff.beam_state(sim)
        np.testing.assert_array_equal(_ref_values(sim.beam.ref), ref_entrance)

        # plain back-tracking from the same final state
        autodiff.set_beam_state(sim, out)
        sim.beam.set_ref_particle(ref_exit)
        for element in reversed(sim.lattice):
            element.reverse()
            for _ in range(element.nslice):
                element.push(sim.beam)
            element.reverse()

        for a, b in zip(recovered[:6], autodiff.beam_state(sim)[:6]):
            _assert_ulp_close(a, b)
    finally:
        sim.finalize()


def test_repeated_backward_restores_reference_particle():
    """Backward restores beam + reference particle at the exit, so it can run twice;
    before and after, the reference particle is the entrance one."""
    from impactx import autodiff

    sim = _make_sim(
        [
            elements.Drift(ds=0.5, nslice=1, name="d1"),
            elements.Sbend(ds=1.0, rc=3.0, nslice=2, name="b"),
            elements.Drift(ds=0.5, nslice=1, name="d2"),
        ]
    )
    try:
        ref_entrance = _ref_values(sim.beam.ref)
        ref_exit = sim.beam.ref.copy()
        sim.track_reference(ref_exit)
        # the bend moves the reference particle: a backward pass that started from
        # another reference particle than the exit one would give other gradients
        assert not np.allclose(ref_entrance, _ref_values(ref_exit))

        state = autodiff.beam_state(sim, requires_grad=True)
        h = autodiff.lattice_param(sim, 1, "curvature", requires_grad=True)
        out = autodiff.track_particles(sim, state, {(1, "curvature"): h})
        np.testing.assert_array_equal(_ref_values(sim.beam.ref), ref_entrance)

        loss = torch.stack([(o**2).sum() for o in out[:6]]).sum()
        inputs = (*state, h)
        grads = []
        for _ in range(2):
            grads.append(torch.autograd.grad(loss, inputs, retain_graph=True))
            np.testing.assert_array_equal(_ref_values(sim.beam.ref), ref_entrance)

        for a, b in zip(*grads):
            np.testing.assert_array_equal(_np(a), _np(b))
    finally:
        sim.finalize()


def test_track_keeps_entrance_reference_particle():
    """Repeated forward passes give the same outputs: track_particles() leaves the reference
    particle at the entrance, also through an RF cavity that changes its energy and a
    bend that moves it. The outputs are relative to the exit reference particle."""
    from impactx import autodiff

    lattice = [
        elements.Drift(ds=0.5, nslice=1, name="d1"),
        elements.ShortRF(V=0.5, freq=5.0e11, phase=-60.0, name="rf"),
        elements.Sbend(ds=1.0, rc=3.0, nslice=2, name="b"),
        elements.Drift(ds=0.5, nslice=1, name="d2"),
    ]
    sim = _make_sim(lattice)
    try:
        ref_entrance = _ref_values(sim.beam.ref)
        ref_exit = sim.beam.ref.copy()
        sim.track_reference(ref_exit)
        assert ref_exit.pt != sim.beam.ref.pt  # the cavity changes the energy

        state = autodiff.beam_state(sim)
        first = autodiff.track_particles(sim, state)
        np.testing.assert_array_equal(_ref_values(sim.beam.ref), ref_entrance)
        second = autodiff.track_particles(sim, state)
        for a, b in zip(first, second):
            np.testing.assert_array_equal(_np(a), _np(b))

        # the plain forward pass from the same state ends at the exit reference
        # particle, with the same outputs
        autodiff.set_beam_state(sim, state)
        sim.track_particles()
        np.testing.assert_array_equal(_ref_values(sim.beam.ref), _ref_values(ref_exit))
        for a, b in zip(first, autodiff.beam_state(sim)):
            np.testing.assert_array_equal(_np(a), _np(b))
    finally:
        sim.finalize()


def _drift_chrquad():
    """A drift and a chromatic quadrupole: k at (1, "k") couples all coordinates."""
    return [
        elements.Drift(ds=0.3, nslice=2, name="d"),
        elements.ChrQuad(ds=0.2, k=3.0, nslice=2, name="q"),
    ]


def _gradients(loss_of, *, state_grads=(True,) * 6):
    """Gradients of loss_of(outputs) w.r.t. the initial state and k of _drift_chrquad.

    state_grads: which state components require a gradient. Returns the six state
    gradients (None where not required) and the gradient of k.
    """
    from impactx import autodiff

    sim = _make_sim(_drift_chrquad())
    try:
        state = autodiff.beam_state(sim)
        for s, wanted in zip(state[:6], state_grads):
            s.requires_grad_(wanted)
        k = autodiff.lattice_param(sim, 1, "k")
        out = autodiff.track_particles(sim, state, {(1, "k"): k})
        loss_of(out).backward()
        return [s.grad for s in state[:6]], k.grad
    finally:
        sim.finalize()


def test_state_gradients_only_where_required():
    """Only the required state gradients are returned; the others and the parameter
    gradient are those of a run that requires all state gradients."""
    loss_of = lambda out: torch.stack([(o**2).sum() for o in out[:6]]).sum()  # noqa: E731
    some = (False, True, False, True, False, False)

    reference, k_reference = _gradients(loss_of)
    for state_grads in ((False,) * 6, some):
        grads, k_grad = _gradients(loss_of, state_grads=state_grads)
        assert torch.equal(k_grad, k_reference)
        for g, g_ref, wanted in zip(grads, reference, state_grads):
            if wanted:
                assert torch.equal(g, g_ref)
            else:
                assert g is None


@pytest.mark.parametrize(
    "used", [(0,), (0, 1), (0, 1, 2, 3, 4, 5)], ids=["x", "x-y", "all"]
)
def test_unused_outputs_have_zero_cotangents(used):
    """An output the loss does not use has a zero cotangent: the gradients equal
    those of the same loss with explicit zero terms of the other outputs."""

    def loss_of(out):
        return torch.stack([(out[i] ** 2).sum() for i in used]).sum()

    def loss_with_zero_terms(out):
        zero_terms = [(0.0 * out[i]).sum() for i in range(6) if i not in used]
        return torch.stack([loss_of(out), *zero_terms]).sum()

    grads, k_grad = _gradients(loss_of)
    grads_zero, k_grad_zero = _gradients(loss_with_zero_terms)
    assert torch.equal(k_grad, k_grad_zero)
    for g, g_zero in zip(grads, grads_zero):
        assert torch.equal(g, g_zero)


def test_expanded_cotangent():
    """The cotangent of out.sum() is an expanded tensor (no memory per particle); it
    seeds the backward pass like the same values in memory."""
    grads, k_grad = _gradients(lambda out: out[0].sum())
    grads_full, k_grad_full = _gradients(
        lambda out: (out[0] * torch.ones_like(out[0])).sum()
    )
    assert torch.equal(k_grad, k_grad_full)
    for g, g_full in zip(grads, grads_full):
        assert torch.equal(g, g_full)


def test_backward_independent_of_earlier_backward():
    """Each backward pass seeds all cotangents: the gradients of a loss on x alone do
    not depend on an earlier backward pass of a loss on all outputs, and gradients
    returned earlier stay unchanged (copies, not views of the beam)."""
    from impactx import autodiff

    sim = _make_sim(_drift_chrquad())
    try:
        state = autodiff.beam_state(sim, requires_grad=True)

        def gradients(loss_of):
            for s in state:
                s.grad = None
            loss_of(autodiff.track_particles(sim, state)).backward()
            return [s.grad for s in state]  # also the entrance energy

        x_only = lambda out: (out[0] ** 2).sum()  # noqa: E731
        reference = [g.clone() for g in gradients(x_only)]
        earlier = gradients(
            lambda out: torch.stack([(o**2).sum() for o in out[:6]]).sum()
        )
        earlier_values = [g.clone() for g in earlier]
        for g, g_ref in zip(gradients(x_only), reference):
            assert torch.equal(g, g_ref)
        for g, g_value in zip(earlier, earlier_values):
            assert torch.equal(g, g_value)
    finally:
        sim.finalize()


def test_shared_element_param_grad_finite_difference():
    """An element at several lattice positions is one parameter: its gradient sums them.
    The finite difference is in the same simulation (see _make_sim)."""
    from impactx import autodiff

    def lattice(k_value):
        q = elements.Quad(ds=0.3, k=k_value, nslice=2, name="q")
        return [q, elements.Drift(ds=0.5, nslice=1, name="d"), q]

    def loss_of(out):
        return _normalized_loss(out)

    k0 = 1.3
    sim = _make_sim(lattice(k0))
    try:
        assert sim.lattice[0] is sim.lattice[2]
        assert sim.lattice[0] is not sim.lattice[1]

        state = autodiff.beam_state(sim, requires_grad=True)
        k = autodiff.lattice_param(sim, 0, "k", requires_grad=True)
        loss_of(autodiff.track_particles(sim, state, {(0, "k"): k})).backward()
        grad_adjoint = float(k.grad)

        # the same physical parameter must not be passed twice
        k2 = autodiff.lattice_param(sim, 2, "k", requires_grad=True)
        with pytest.raises(ValueError, match="same element"):
            autodiff.track_particles(sim, state, {(0, "k"): k, (2, "k"): k2})

        def loss_for(k_value):
            k = torch.tensor(k_value, dtype=torch.float64)
            with torch.no_grad():
                return float(
                    loss_of(autodiff.track_particles(sim, state, {(0, "k"): k}))
                )

        eps = 1e-6 if _DOUBLE else 1e-2
        grad_fd = (loss_for(k0 + eps) - loss_for(k0 - eps)) / (2 * eps)
    finally:
        sim.finalize()

    rtol = 1e-5 if _DOUBLE else 1e-2
    assert np.isclose(grad_adjoint, grad_fd, rtol=rtol, atol=1e-10), (
        f"adjoint dL/dk={grad_adjoint} vs finite-diff={grad_fd}"
    )


def test_element_without_vjp_raises():
    """The C++ backward pass must reject elements without a VJP, before any state changes."""
    lattice = [
        elements.Drift(ds=0.5, nslice=1, name="d1"),
        elements.ExactMultipole(
            ds=0.3, k_normal=[0.0, 1.2], k_skew=[0.0, 0.0], name="qx"
        ),
    ]
    from impactx import autodiff

    cotangents = impactx_pybind.adjoint_cotangent_names

    sim = _make_sim(lattice)
    try:
        impactx_pybind.add_cotangent_components(sim, False)
        sim.track_particles()
        final = autodiff.beam_state(sim)
        ones = torch.ones_like(final[0])
        autodiff._scatter(sim, cotangents, [ones] * 6)

        # calling the C++ adjoint loop directly (no Python-side guard)
        with pytest.raises(RuntimeError, match=r"element 1: ExactMultipole 'qx'"):
            impactx_pybind.track_particles_adjoint(sim)

        # nothing was reversed: primal and cotangents are unchanged
        for a, b in zip(final, autodiff.beam_state(sim)):
            assert torch.equal(a, b)
        for g in autodiff._gather(sim, cotangents):
            assert torch.equal(g, ones)
    finally:
        sim.finalize()


def test_element_without_vjp_raises_autodiff():
    """track_particles rejects elements without a VJP before the forward pass."""
    from impactx import autodiff

    sim = _make_sim(
        [
            elements.ExactMultipole(
                ds=0.3, k_normal=[0.0, 1.2], k_skew=[0.0, 0.0], name="qx"
            )
        ]
    )
    try:
        state = autodiff.beam_state(sim, requires_grad=True)
        with pytest.raises(RuntimeError, match="ExactMultipole"):
            autodiff.track_particles(sim, state)
    finally:
        sim.finalize()


@pytest.mark.parametrize("effect", ["csr", "isr", "short_range_wakefields"])
def test_collective_effect_raises(effect):
    """The C++ backward pass rejects active collective effects, before any state changes.

    Collective effects have no VJP yet: ignoring them would differentiate another model
    than the one that was tracked.
    """
    from impactx import autodiff

    cotangents = impactx_pybind.adjoint_cotangent_names

    sim = _make_sim([elements.Drift(ds=0.5, nslice=1, name="d1")])
    try:
        impactx_pybind.add_cotangent_components(sim, False)
        sim.track_particles()
        final = autodiff.beam_state(sim)
        ones = torch.ones_like(final[0])
        autodiff._scatter(sim, cotangents, [ones] * 6)

        # the backward pass reads the run-time parameters when it starts, so the
        # effect is enabled after the forward pass (which then needs no FFT support)
        setattr(sim, effect, True)
        with pytest.raises(RuntimeError, match="collective effects"):
            impactx_pybind.track_particles_adjoint(sim)

        # nothing was reversed: primal and cotangents are unchanged
        for a, b in zip(final, autodiff.beam_state(sim)):
            assert torch.equal(a, b)
        for g in autodiff._gather(sim, cotangents):
            assert torch.equal(g, ones)
    finally:
        # a global run-time parameter: do not leak it into later tests
        setattr(sim, effect, False)
        sim.finalize()


def test_identity_elements_pass_through():
    """Empty elements and markers need no VJP: gradients match the lattice without them
    (bitwise, in one simulation, see _make_sim)."""
    from impactx import autodiff

    sim = _make_sim([elements.Drift(ds=0.5, nslice=2, name="d")])
    try:
        state0 = autodiff.beam_state(sim)

        def grads(lattice):
            sim.lattice.clear()
            sim.lattice.extend(lattice)
            state = _leaves(state0)
            out = autodiff.track_particles(sim, state)
            torch.stack([(o**2).sum() for o in out[:6]]).sum().backward()
            return [_np(s.grad).copy() for s in state[:6]]

        plain = grads([elements.Drift(ds=0.5, nslice=2, name="d")])
        marked = grads(
            [
                elements.Marker(name="m0"),
                elements.Empty(),
                elements.Drift(ds=0.5, nslice=2, name="d"),
                elements.Marker(name="m1"),
            ]
        )
    finally:
        sim.finalize()
    for a, b in zip(plain, marked):
        np.testing.assert_array_equal(a, b)


def test_adjoint_param_names_are_settable_properties():
    """Every differentiable parameter name is a settable Python property of its element.

    The autodiff glue reads and writes the parameters through these properties.
    """
    vjp_classes = {
        name: cls
        for name, cls in vars(elements).items()
        if isinstance(cls, type) and hasattr(cls, "adjoint_param_names")
    }
    assert set(vjp_classes) == {
        "ChrDrift",
        "ChrQuad",
        "ConstF",
        "DipEdge",
        "Drift",
        "ExactDrift",
        "ExactQuad",
        "LinearMap",
        "NonlinearLens",
        "Quad",
        "Sbend",
        "ShortRF",
    }

    for cls_name, cls in vjp_classes.items():
        assert len(cls.adjoint_param_names) > 0, cls_name
        assert len(cls.adjoint_param_sizes) == len(cls.adjoint_param_names), cls_name
        for param in cls.adjoint_param_names:
            attr = getattr(cls, param, None)
            assert isinstance(attr, property), f"{cls_name}.{param} is not a property"
            assert attr.fset is not None, f"{cls_name}.{param} is not settable"


_MANY_PARTICLE_CASES = {
    "Drift": (lambda: elements.Drift(ds=0.5, nslice=2, name="e"), ["ds"]),
    "ChrDrift": (lambda: elements.ChrDrift(ds=0.5, nslice=2, name="e"), ["ds"]),
    "ExactDrift": (lambda: elements.ExactDrift(ds=0.5, nslice=2, name="e"), ["ds"]),
    "Sbend": (
        lambda: elements.Sbend(ds=1.0, rc=-3.0, nslice=2, name="e"),
        ["ds", "curvature"],
    ),
    "Quad": (lambda: elements.Quad(ds=0.3, k=1.7, nslice=2, name="e"), ["ds", "k"]),
    "ChrQuad": (
        lambda: elements.ChrQuad(ds=0.3, k=-1.7, nslice=2, name="e"),
        ["ds", "k"],
    ),
    # kt^2 * betgam2 * ds^2 ~ 1: the longitudinal focusing stays physical, so the
    # loss does not dwarf the transverse gradients in the finite differences
    "ConstF": (
        lambda: elements.ConstF(ds=0.4, kx=1.2, ky=-0.8, kt=5e-4, nslice=2, name="e"),
        ["ds", "kx", "ky", "kt"],
    ),
    "ExactQuad": (
        lambda: elements.ExactQuad(
            ds=0.3, k=1.7, int_order=4, mapsteps=3, nslice=2, name="e"
        ),
        ["ds", "k"],
    ),
    "LinearMap": (lambda: _coupled_linear_map(name="e"), ["ds"]),
    "DipEdge": (
        lambda: elements.DipEdge(psi=0.1, rc=3.0, g=0.05, K2=0.5, name="e"),
        ["psi", "rc", "g", "K2"],
    ),
    "NonlinearLens": (
        lambda: elements.NonlinearLens(knll=2.0e-9, cnll=1.0e-3, name="e"),
        ["knll", "cnll"],
    ),
    "ShortRF": (
        lambda: elements.ShortRF(V=0.5, freq=5.0e11, phase=-60.0, name="e"),
        ["freq", "V", "phase"],
    ),
}


@pytest.mark.parametrize("case", sorted(_MANY_PARTICLE_CASES))
def test_many_particles_gradients(case):
    """Gradients and primal recovery with full particle tiles.

    With many particles per tile, the kernels run their full-width SIMD chunks (in a
    SIMD build) and not only the scalar remainder, as for the few-particle beams above.
    """
    from impactx import autodiff

    factory, names = _MANY_PARTICLE_CASES[case]
    sim = _make_sim([factory()], npart=1000)
    try:
        state0 = autodiff.beam_state(sim)
        ref_exit = sim.beam.ref.copy()
        sim.track_reference(ref_exit)

        def loss_of(out):
            return torch.stack([(o.double() ** 2).sum() for o in out[:6]]).sum()

        def loss_at(state, values):
            params = {(0, n): torch.tensor(v, dtype=torch.float64) for n, v in values}
            return float(loss_of(autodiff.track_particles(sim, state, params)))

        # adjoint gradients
        state = _leaves(state0)
        params = {(0, n): autodiff.lattice_param(sim, 0, n) for n in names}
        out = autodiff.track_particles(sim, state, params)
        loss_of(out).backward()

        # primal recovery: agrees with plain back-tracking, to a few ULP
        recovered = autodiff.beam_state(sim)
        autodiff.set_beam_state(sim, out)
        sim.beam.set_ref_particle(ref_exit)
        element = sim.lattice[0]
        element.reverse()
        for _ in range(element.nslice):
            element.push(sim.beam)
        element.reverse()
        for a, b in zip(recovered[:6], autodiff.beam_state(sim)[:6]):
            # ShortRF computes pt as pt + V cos(phi) - V cos(k t + phi), from terms
            # larger than most pt: compare in ULP of the largest one in the beam
            scale = float(np.abs(_np(b)).max()) if case == "ShortRF" else 0.0
            _assert_ulp_close(a, b, scale=scale)

        # parameter gradients vs. central finite differences
        values = [(n, float(params[(0, n)])) for n in names]
        for i, name in enumerate(names):
            v0 = values[i][1]
            h = 1e-6 * max(1.0, abs(v0)) if _DOUBLE else 1e-2 * abs(v0)
            plus = [(n, v + h if j == i else v) for j, (n, v) in enumerate(values)]
            minus = [(n, v - h if j == i else v) for j, (n, v) in enumerate(values)]
            fd = (loss_at(state0, plus) - loss_at(state0, minus)) / (2 * h)
            rtol = 1e-5 if _DOUBLE else 1e-2
            assert np.isclose(float(params[(0, name)].grad), fd, rtol=rtol, atol=0), (
                f"{case}.{name}: adjoint {float(params[(0, name)].grad)} vs FD {fd}"
            )

        # state gradient: directional derivative vs. central finite difference
        rng = np.random.default_rng(42)
        direction = tuple(
            torch.as_tensor(rng.standard_normal(len(s)), dtype=s.dtype, device=s.device)
            * s.std()
            for s in state0[:6]
        )
        h = 1e-4 if _DOUBLE else 1e-2
        plus = autodiff.BeamState(*(s + h * d for s, d in zip(state0, direction)))
        minus = autodiff.BeamState(*(s - h * d for s, d in zip(state0, direction)))
        fd = (loss_at(plus, values) - loss_at(minus, values)) / (2 * h)
        adjoint = sum(float((s.grad * d).sum()) for s, d in zip(state, direction))
        rtol = 1e-6 if _DOUBLE else 1e-2
        assert np.isclose(adjoint, fd, rtol=rtol, atol=0), (
            f"{case}: adjoint directional derivative {adjoint} vs FD {fd}"
        )
    finally:
        sim.finalize()


# the elements of _MANY_PARTICLE_CASES whose slices compose exactly to the element map
_EXACT_SLICE_CASES = (
    "ChrDrift",
    "ChrQuad",
    "ConstF",
    "Drift",
    "ExactDrift",
    "Quad",
    "Sbend",
)


@pytest.mark.parametrize("case", _EXACT_SLICE_CASES)
def test_many_slices_gradients(case):
    """With hundreds of slices, the gradients are those of one slice: the slices of
    these elements compose exactly to the element map. The per-slice constants of the
    VJPs hold up to the fourth power of the number of slices. Both in one simulation
    (see _make_sim)."""
    from impactx import autodiff

    factory, names = _MANY_PARTICLE_CASES[case]

    sim = _make_sim([factory()])
    try:
        state0 = autodiff.beam_state(sim)

        def gradients(nslice):
            sim.lattice[0].nslice = nslice
            state = _leaves(state0)
            params = {(0, n): autodiff.lattice_param(sim, 0, n) for n in names}
            out = autodiff.track_particles(sim, state, params)
            _normalized_loss(out).backward()
            return [_np(s.grad) for s in state[:6]] + [
                float(p.grad) for p in params.values()
            ]

        many_slices, one_slice = gradients(256), gradients(1)
    finally:
        sim.finalize()

    # the rounding errors of 256 slices, with a margin
    eps = float(torch.finfo(autodiff._particle_dtype()).eps)
    for many, one in zip(many_slices, one_slice):
        np.testing.assert_allclose(
            many, one, rtol=4096 * eps, atol=4096 * eps * np.max(np.abs(one))
        )
