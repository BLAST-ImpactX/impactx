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
"""Tests for the reverse-mode (per-element VJP / adjoint) differentiable tracking."""

import functools

import numpy as np
import pytest

from impactx import Config, ImpactX, distribution, elements, impactx_pybind

# skip the whole module unless built with ImpactX_ADJOINT and torch is importable
torch = pytest.importorskip("torch")
pytestmark = pytest.mark.skipif(
    not hasattr(impactx_pybind, "track_particles_adjoint"),
    reason="ImpactX was built without -DImpactX_ADJOINT=ON",
)


def _np(tensor):
    """A host NumPy copy of a tensor on any device (CPU, or GPU in a GPU build)."""
    return tensor.detach().cpu().numpy()


def _assert_ulp_close(actual, expected, max_ulp=4):
    """Assert agreement within a few units in the last place (ULP), per component.

    The backward pass recovers the primal with the same element code as plain
    back-tracking, but that code is inlined into a different kernel (the fused
    adjoint kernel). Compilers contract ``a*b + c`` into fused multiply-adds (FMA)
    per inlining context (GCC by default with FMA-capable targets, e.g. -march=native
    with SIMD; NVCC by default on GPU), so a few operations can round differently.
    Agreement is therefore exact up to a few ULP, not bit for bit.
    """
    a = np.asarray(_np(actual) if torch.is_tensor(actual) else actual, dtype=float)
    b = np.asarray(
        _np(expected) if torch.is_tensor(expected) else expected, dtype=float
    )
    ulp = np.spacing(np.maximum(np.abs(a), np.abs(b)))
    diff = np.abs(a - b)
    assert np.all(diff <= max_ulp * ulp), (
        f"max deviation {np.max(diff / ulp)} ULP exceeds {max_ulp} ULP"
    )


def _make_sim(lattice, *, npart=8, kin_energy_MeV=2.0e3):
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


def test_drift_gradcheck():
    """torch.autograd.gradcheck of a single Drift, w.r.t. beam state and ds."""
    from impactx import autograd as ixad

    sim = _make_sim([elements.Drift(ds=0.5, nslice=1, name="d1")])
    try:
        x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
        ds = ixad.lattice_param(sim, 0, "ds", requires_grad=True)

        def f(x, y, t, px, py, pt, ds):
            out = ixad.track(sim, x, y, t, px, py, pt, params={(0, "ds"): ds})
            # a simple scalar loss that depends on all outputs and on ds
            return torch.stack([(o**2).sum() for o in out]).sum()

        assert torch.autograd.gradcheck(
            f, (x, y, t, px, py, pt, ds), eps=1e-6, atol=1e-6, rtol=1e-3
        )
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
    from impactx import autograd as ixad

    sim = _make_sim([factory()])
    try:
        x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
        ds = ixad.lattice_param(sim, 0, "ds", requires_grad=True)

        def f(x, y, t, px, py, pt, ds):
            out = ixad.track(sim, x, y, t, px, py, pt, params={(0, "ds"): ds})
            return torch.stack([(o**2).sum() for o in out]).sum()

        assert torch.autograd.gradcheck(
            f, (x, y, t, px, py, pt, ds), eps=1e-6, atol=1e-6, rtol=1e-3
        )
    finally:
        sim.finalize()


def test_drift_param_grad_finite_difference():
    """Cross-check dL/d(ds) from the adjoint against a central finite difference."""
    from impactx import autograd as ixad

    def loss_for(ds_value):
        sim = _make_sim([elements.Drift(ds=ds_value, nslice=1, name="d1")])
        try:
            x, y, t, px, py, pt = ixad.beam_state(sim)
            out = ixad.track(sim, x, y, t, px, py, pt)
            return float(torch.stack([(o**2).sum() for o in out]).sum())
        finally:
            sim.finalize()

    ds0 = 0.5
    sim = _make_sim([elements.Drift(ds=ds0, nslice=1, name="d1")])
    try:
        x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
        ds = ixad.lattice_param(sim, 0, "ds", requires_grad=True)
        out = ixad.track(sim, x, y, t, px, py, pt, params={(0, "ds"): ds})
        loss = torch.stack([(o**2).sum() for o in out]).sum()
        loss.backward()
        grad_adjoint = float(ds.grad)
    finally:
        sim.finalize()

    eps = 1e-6
    grad_fd = (loss_for(ds0 + eps) - loss_for(ds0 - eps)) / (2 * eps)
    assert np.isclose(grad_adjoint, grad_fd, rtol=1e-4, atol=1e-8), (
        f"adjoint dL/dds={grad_adjoint} vs finite-diff={grad_fd}"
    )


def test_drift_reversibility_roundtrip():
    """The backward pass must recover the initial beam state to ~machine precision."""
    from impactx import autograd as ixad

    sim = _make_sim([elements.Drift(ds=0.7, nslice=3, name="d1")])
    try:
        x0, y0, t0, px0, py0, pt0 = ixad.beam_state(sim)
        x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
        out = ixad.track(sim, x, y, t, px, py, pt)
        # trigger the backward pass; its primal recovery walks the beam back to start
        torch.stack([o.sum() for o in out]).sum().backward()

        recovered = ixad.beam_state(sim)
        for a, b in zip((x0, y0, t0, px0, py0, pt0), recovered):
            np.testing.assert_allclose(_np(a), _np(b), rtol=1e-9, atol=1e-12)
    finally:
        sim.finalize()


def test_drift_nslice_gradcheck():
    """gradcheck with nslice>1 exercises the per-slice reverse loop + grad accumulation."""
    from impactx import autograd as ixad

    sim = _make_sim([elements.Drift(ds=0.9, nslice=4, name="d")])
    try:
        x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
        ds = ixad.lattice_param(sim, 0, "ds", requires_grad=True)

        def f(x, y, t, px, py, pt, ds):
            out = ixad.track(sim, x, y, t, px, py, pt, params={(0, "ds"): ds})
            return torch.stack([(o**2).sum() for o in out]).sum()

        assert torch.autograd.gradcheck(
            f, (x, y, t, px, py, pt, ds), eps=1e-6, atol=1e-6, rtol=1e-3
        )
    finally:
        sim.finalize()


@pytest.mark.parametrize("rc", [2.0, -2.0, 0.0], ids=["bend", "reverse", "straight"])
def test_sbend_gradcheck(rc):
    """gradcheck of a sector bend w.r.t. beam state, ds and curvature -- incl. straight.

    The map is written with the half-angle focusing functions of the bend angle
    curvature*ds, which are analytic in the curvature, so the gradient is smooth
    through the straight element (curvature 0).
    """
    from impactx import autograd as ixad

    sim = _make_sim([elements.Sbend(ds=0.5, rc=rc, nslice=1, name="b")])
    try:
        x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
        ds = ixad.lattice_param(sim, 0, "ds", requires_grad=True)
        h = ixad.lattice_param(sim, 0, "curvature", requires_grad=True)

        def f(x, y, t, px, py, pt, ds, h):
            out = ixad.track(
                sim, x, y, t, px, py, pt, params={(0, "ds"): ds, (0, "curvature"): h}
            )
            return torch.stack([(o**2).sum() for o in out]).sum()

        assert torch.autograd.gradcheck(
            f, (x, y, t, px, py, pt, ds, h), eps=1e-6, atol=1e-6, rtol=1e-3
        )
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
    from impactx import autograd as ixad

    sim = _make_sim(
        [
            elements.Drift(ds=0.5, nslice=1, name="d1"),
            elements.Sbend(ds=1.0, rc=3.0, nslice=2, name="b"),
            elements.Drift(ds=0.5, nslice=1, name="d2"),
        ]
    )
    try:
        x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
        h = ixad.lattice_param(sim, 1, "curvature", requires_grad=True)

        def f(x, y, t, px, py, pt, h):
            out = ixad.track(sim, x, y, t, px, py, pt, params={(1, "curvature"): h})
            return torch.stack([(o**2).sum() for o in out]).sum()

        assert torch.autograd.gradcheck(
            f, (x, y, t, px, py, pt, h), eps=1e-6, atol=1e-6, rtol=1e-3
        )
    finally:
        sim.finalize()


def test_constf_gradcheck():
    """gradcheck of constant focusing w.r.t. state and kx, ky, kt, ds.

    kx > 0 (focus, cos/sin) and ky < 0 (defocus, cosh/sinh) exercise both signs of
    the focusing functions of K*s^2, which ConstF::compute_constants evaluates for
    either sign without a branch, so dL/dk* is continuous across k* = 0.
    """
    from impactx import autograd as ixad

    sim = _make_sim(
        [elements.ConstF(ds=0.4, kx=0.7, ky=-0.5, kt=0.3, nslice=1, name="cf")]
    )
    try:
        x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
        ds = ixad.lattice_param(sim, 0, "ds", requires_grad=True)
        kx = ixad.lattice_param(sim, 0, "kx", requires_grad=True)
        ky = ixad.lattice_param(sim, 0, "ky", requires_grad=True)
        kt = ixad.lattice_param(sim, 0, "kt", requires_grad=True)

        def f(x, y, t, px, py, pt, ds, kx, ky, kt):
            out = ixad.track(
                sim,
                x,
                y,
                t,
                px,
                py,
                pt,
                params={(0, "ds"): ds, (0, "kx"): kx, (0, "ky"): ky, (0, "kt"): kt},
            )
            return torch.stack([(o**2).sum() for o in out]).sum()

        assert torch.autograd.gradcheck(
            f, (x, y, t, px, py, pt, ds, kx, ky, kt), eps=1e-6, atol=1e-6, rtol=1e-3
        )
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
    from impactx import autograd as ixad

    sim = _make_sim([elements.ChrQuad(ds=0.3, k=k, nslice=1, name="cq")])
    try:
        x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
        ds = ixad.lattice_param(sim, 0, "ds", requires_grad=True)
        kk = ixad.lattice_param(sim, 0, "k", requires_grad=True)

        def f(x, y, t, px, py, pt, ds, kk):
            out = ixad.track(
                sim, x, y, t, px, py, pt, params={(0, "ds"): ds, (0, "k"): kk}
            )
            return torch.stack([(o**2).sum() for o in out]).sum()

        assert torch.autograd.gradcheck(
            f, (x, y, t, px, py, pt, ds, kk), eps=1e-6, atol=1e-6, rtol=1e-3
        )
    finally:
        sim.finalize()


@pytest.mark.parametrize("k", [2.0, -2.0, 0.0], ids=["focus", "defocus", "drift"])
def test_quad_gradcheck(k):
    """gradcheck of a quadrupole w.r.t. state, ds and k -- including k=0.

    The map is written with the focusing functions of z=k*s^2, which are analytic
    in k, so the gradient is smooth across focusing, defocusing and the drift k=0.
    """
    from impactx import autograd as ixad

    sim = _make_sim([elements.Quad(ds=0.3, k=k, nslice=1, name="q")])
    try:
        x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
        ds = ixad.lattice_param(sim, 0, "ds", requires_grad=True)
        kk = ixad.lattice_param(sim, 0, "k", requires_grad=True)

        def f(x, y, t, px, py, pt, ds, kk):
            out = ixad.track(
                sim, x, y, t, px, py, pt, params={(0, "ds"): ds, (0, "k"): kk}
            )
            return torch.stack([(o**2).sum() for o in out]).sum()

        assert torch.autograd.gradcheck(
            f, (x, y, t, px, py, pt, ds, kk), eps=1e-6, atol=1e-6, rtol=1e-3
        )
    finally:
        sim.finalize()


def test_no_grad_identity():
    """autograd.track must reproduce the plain gradient-free track_particles output."""
    from impactx import autograd as ixad

    sim = _make_sim([elements.Drift(ds=0.5, nslice=2, name="d")])
    try:
        state = ixad.beam_state(sim)  # initial beam, no requires_grad
        out_ad = [_np(o) for o in ixad.track(sim, *state)]

        # reset to the same initial beam and run the ordinary tracker directly
        ixad.set_beam_state(sim, *state)
        sim.track_particles()
        ref = ixad.beam_state(sim)

        for a, b in zip(out_ad, ref):
            np.testing.assert_allclose(a, _np(b), rtol=1e-12, atol=1e-14)
    finally:
        sim.finalize()


_REF_FIELDS = ("s", "x", "y", "z", "t", "px", "py", "pz", "pt")


def _ref_values(ref):
    return np.array([getattr(ref, f) for f in _REF_FIELDS])


def test_backward_recovers_primal_like_back_tracking():
    """The backward pass recovers the beam with the elements' own inverse push.

    So the recovered beam and reference particle agree with plain back-tracking
    (reverse each element, push it) from the same final state, to a few ULP.
    """
    from impactx import autograd as ixad

    lattice = [
        elements.ExactDrift(ds=0.4, nslice=2, name="d1"),
        elements.ChrQuad(ds=0.3, k=1.5, nslice=3, name="q"),
        elements.Sbend(ds=1.0, rc=-3.0, nslice=2, name="b"),
        elements.Drift(ds=0.2, nslice=1, name="d2"),
    ]
    sim = _make_sim(lattice)
    try:
        state = ixad.beam_state(sim, requires_grad=True)
        out = ixad.track(sim, *state)
        ref_exit = sim.beam.ref.copy()

        # adjoint backward pass
        torch.stack([(o**2).sum() for o in out]).sum().backward()
        recovered = ixad.beam_state(sim)
        ref_recovered = _ref_values(sim.beam.ref)

        # plain back-tracking from the same final state
        ixad.set_beam_state(sim, *out)
        sim.beam.set_ref_particle(ref_exit)
        for element in reversed(sim.lattice):
            element.reverse()
            for _ in range(element.nslice):
                element.push(sim.beam)
            element.reverse()

        for a, b in zip(recovered, ixad.beam_state(sim)):
            _assert_ulp_close(a, b)
        _assert_ulp_close(ref_recovered, _ref_values(sim.beam.ref))
    finally:
        sim.finalize()


def test_repeated_backward_restores_reference_particle():
    """Backward restores beam + reference particle at the exit, so it can run twice."""
    from impactx import autograd as ixad

    sim = _make_sim(
        [
            elements.Drift(ds=0.5, nslice=1, name="d1"),
            elements.Sbend(ds=1.0, rc=3.0, nslice=2, name="b"),
            elements.Drift(ds=0.5, nslice=1, name="d2"),
        ]
    )
    try:
        ref_entrance = _ref_values(sim.beam.ref)
        state = ixad.beam_state(sim, requires_grad=True)
        h = ixad.lattice_param(sim, 1, "curvature", requires_grad=True)
        out = ixad.track(sim, *state, params={(1, "curvature"): h})
        ref_exit = _ref_values(sim.beam.ref)
        # the bend moves the reference particle: a stale restore is detectable
        assert not np.allclose(ref_entrance, ref_exit)

        loss = torch.stack([(o**2).sum() for o in out]).sum()
        inputs = (*state, h)
        grads = []
        for _ in range(2):
            grads.append(torch.autograd.grad(loss, inputs, retain_graph=True))
            # each backward walks the reference particle back to the entrance
            np.testing.assert_allclose(
                _ref_values(sim.beam.ref), ref_entrance, rtol=1e-12, atol=1e-12
            )

        for a, b in zip(*grads):
            np.testing.assert_array_equal(_np(a), _np(b))
    finally:
        sim.finalize()


def test_shared_element_param_grad_finite_difference():
    """An element at several lattice positions is one parameter: its gradient sums them."""
    from impactx import autograd as ixad

    def lattice(k_value):
        q = elements.Quad(ds=0.3, k=k_value, nslice=2, name="q")
        return [q, elements.Drift(ds=0.5, nslice=1, name="d"), q]

    def loss_of(out):
        return torch.stack([(o**2).sum() for o in out]).sum()

    def loss_for(k_value):
        sim = _make_sim(lattice(k_value))
        try:
            state = ixad.beam_state(sim)
            return float(loss_of(ixad.track(sim, *state)))
        finally:
            sim.finalize()

    k0 = 1.3
    sim = _make_sim(lattice(k0))
    try:
        assert sim.lattice[0] is sim.lattice[2]
        assert sim.lattice[0] is not sim.lattice[1]

        state = ixad.beam_state(sim, requires_grad=True)
        k = ixad.lattice_param(sim, 0, "k", requires_grad=True)
        loss_of(ixad.track(sim, *state, params={(0, "k"): k})).backward()
        grad_adjoint = float(k.grad)

        # the same physical parameter must not be passed twice
        k2 = ixad.lattice_param(sim, 2, "k", requires_grad=True)
        with pytest.raises(ValueError, match="same element"):
            ixad.track(sim, *state, params={(0, "k"): k, (2, "k"): k2})
    finally:
        sim.finalize()

    eps = 1e-6
    grad_fd = (loss_for(k0 + eps) - loss_for(k0 - eps)) / (2 * eps)
    assert np.isclose(grad_adjoint, grad_fd, rtol=1e-5, atol=1e-10), (
        f"adjoint dL/dk={grad_adjoint} vs finite-diff={grad_fd}"
    )


def test_element_without_vjp_raises():
    """The C++ backward pass must reject elements without a VJP, before any state changes."""
    lattice = [
        elements.Drift(ds=0.5, nslice=1, name="d1"),
        elements.ExactQuad(ds=0.3, k=1.2, name="qx"),
    ]
    from impactx import autograd as ixad

    cotangents = impactx_pybind.adjoint_cotangent_names

    sim = _make_sim(lattice)
    try:
        adj = impactx_pybind.add_cotangent_components(sim, False)
        sim.track_particles()
        final = ixad.beam_state(sim)
        ones = torch.ones_like(final[0])
        ixad._scatter(sim, cotangents, [ones] * 6)

        # calling the C++ adjoint loop directly (no Python-side guard)
        with pytest.raises(RuntimeError, match=r"element 1: ExactQuad 'qx'"):
            impactx_pybind.track_particles_adjoint(sim, adj)

        # nothing was reversed: primal and cotangents are unchanged
        for a, b in zip(final, ixad.beam_state(sim)):
            assert torch.equal(a, b)
        for g in ixad._gather(sim, cotangents):
            assert torch.equal(g, ones)
    finally:
        sim.finalize()


def test_element_without_vjp_raises_autograd():
    """autograd.track rejects elements without a VJP before the forward pass."""
    from impactx import autograd as ixad

    sim = _make_sim([elements.ExactQuad(ds=0.3, k=1.2, name="qx")])
    try:
        state = ixad.beam_state(sim, requires_grad=True)
        with pytest.raises(RuntimeError, match="ExactQuad"):
            ixad.track(sim, *state)
    finally:
        sim.finalize()


@pytest.mark.parametrize("effect", ["csr", "isr", "short_range_wakefields"])
def test_collective_effect_raises(effect):
    """The C++ backward pass rejects active collective effects, before any state changes.

    Collective effects have no VJP yet: ignoring them would differentiate another model
    than the one that was tracked.
    """
    from impactx import autograd as ixad

    cotangents = impactx_pybind.adjoint_cotangent_names

    sim = _make_sim([elements.Drift(ds=0.5, nslice=1, name="d1")])
    try:
        adj = impactx_pybind.add_cotangent_components(sim, False)
        sim.track_particles()
        final = ixad.beam_state(sim)
        ones = torch.ones_like(final[0])
        ixad._scatter(sim, cotangents, [ones] * 6)

        # the backward pass reads the run-time parameters when it starts, so the
        # effect is enabled after the forward pass (which then needs no FFT support)
        setattr(sim, effect, True)
        with pytest.raises(RuntimeError, match="collective effects"):
            impactx_pybind.track_particles_adjoint(sim, adj)

        # nothing was reversed: primal and cotangents are unchanged
        for a, b in zip(final, ixad.beam_state(sim)):
            assert torch.equal(a, b)
        for g in ixad._gather(sim, cotangents):
            assert torch.equal(g, ones)
    finally:
        # a global run-time parameter: do not leak it into later tests
        setattr(sim, effect, False)
        sim.finalize()


def test_identity_elements_pass_through():
    """Empty elements and markers need no VJP: gradients match the lattice without them."""
    from impactx import autograd as ixad

    def grads(lattice):
        sim = _make_sim(lattice)
        try:
            state = ixad.beam_state(sim, requires_grad=True)
            out = ixad.track(sim, *state)
            torch.stack([(o**2).sum() for o in out]).sum().backward()
            return [_np(s.grad).copy() for s in state]
        finally:
            sim.finalize()

    plain = grads([elements.Drift(ds=0.5, nslice=2, name="d")])
    marked = grads(
        [
            elements.Marker(name="m0"),
            elements.Empty(),
            elements.Drift(ds=0.5, nslice=2, name="d"),
            elements.Marker(name="m1"),
        ]
    )
    for a, b in zip(plain, marked):
        np.testing.assert_array_equal(a, b)


def test_adjoint_param_names_are_settable_properties():
    """Every differentiable parameter name is a settable Python property of its element.

    The autograd glue reads and writes the parameters through these properties.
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
        "Drift",
        "ExactDrift",
        "Quad",
        "Sbend",
    }

    for cls_name, cls in vjp_classes.items():
        assert len(cls.adjoint_param_names) > 0, cls_name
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
}


@pytest.mark.parametrize("case", sorted(_MANY_PARTICLE_CASES))
def test_many_particles_gradients(case):
    """Gradients and primal recovery with full particle tiles.

    With many particles per tile, the kernels run their full-width SIMD chunks (in a
    SIMD build) and not only the scalar remainder, as for the few-particle beams above.
    """
    from impactx import autograd as ixad

    factory, names = _MANY_PARTICLE_CASES[case]
    sim = _make_sim([factory()], npart=1000)
    try:
        ref_entrance = sim.beam.ref.copy()
        state0 = ixad.beam_state(sim)

        def loss_of(out):
            return torch.stack([(o**2).sum() for o in out]).sum()

        def loss_at(state, values):
            sim.beam.set_ref_particle(ref_entrance)
            params = {(0, n): torch.tensor(v, dtype=torch.float64) for n, v in values}
            return float(loss_of(ixad.track(sim, *state, params=params)))

        # adjoint gradients
        sim.beam.set_ref_particle(ref_entrance)
        state = tuple(s.clone().requires_grad_(True) for s in state0)
        params = {(0, n): ixad.lattice_param(sim, 0, n) for n in names}
        out = ixad.track(sim, *state, params=params)
        ref_exit = sim.beam.ref.copy()
        loss_of(out).backward()

        # primal recovery: agrees with plain back-tracking, to a few ULP
        recovered = ixad.beam_state(sim)
        ixad.set_beam_state(sim, *out)
        sim.beam.set_ref_particle(ref_exit)
        element = sim.lattice[0]
        element.reverse()
        for _ in range(element.nslice):
            element.push(sim.beam)
        element.reverse()
        for a, b in zip(recovered, ixad.beam_state(sim)):
            _assert_ulp_close(a, b)

        # parameter gradients vs. central finite differences
        values = [(n, float(params[(0, n)])) for n in names]
        for i, name in enumerate(names):
            v0 = values[i][1]
            h = 1e-6 * max(1.0, abs(v0))
            plus = [(n, v + h if j == i else v) for j, (n, v) in enumerate(values)]
            minus = [(n, v - h if j == i else v) for j, (n, v) in enumerate(values)]
            fd = (loss_at(state0, plus) - loss_at(state0, minus)) / (2 * h)
            assert np.isclose(float(params[(0, name)].grad), fd, rtol=1e-5, atol=0), (
                f"{case}.{name}: adjoint {float(params[(0, name)].grad)} vs FD {fd}"
            )

        # state gradient: directional derivative vs. central finite difference
        rng = np.random.default_rng(42)
        direction = tuple(
            torch.as_tensor(rng.standard_normal(len(s)), dtype=s.dtype, device=s.device)
            * s.std()
            for s in state0
        )
        h = 1e-4
        plus = tuple(s + h * d for s, d in zip(state0, direction))
        minus = tuple(s - h * d for s, d in zip(state0, direction))
        fd = (loss_at(plus, values) - loss_at(minus, values)) / (2 * h)
        adjoint = sum(float((s.grad * d).sum()) for s, d in zip(state, direction))
        assert np.isclose(adjoint, fd, rtol=1e-6, atol=0), (
            f"{case}: adjoint directional derivative {adjoint} vs FD {fd}"
        )
    finally:
        sim.finalize()


def test_generator_self_validation():
    """Symbolic VJPs match finite differences and the checked-in *_adjoint.H are current.

    This is the dev/CI guard mirroring the .pyi-stub consistency check: it runs the
    SymPy adjoint generator's validation and a no-drift diff against the committed
    headers. Skipped where SymPy is unavailable (it is a dev-only dependency).
    """
    import pathlib
    import sys

    pytest.importorskip("sympy")
    gen_dir = (
        pathlib.Path(__file__).resolve().parents[2] / "src" / "elements" / "adjoint"
    )
    sys.path.insert(0, str(gen_dir))
    try:
        import forward_maps
        import generate_adjoints
        from validate import validate_all

        assert validate_all(forward_maps.ALL_ELEMENTS), "symbolic VJP vs finite-diff"
        assert generate_adjoints.cmd_check(forward_maps.ALL_ELEMENTS) == 0, (
            "checked-in *_adjoint.H differ from the generator output; run "
            "`python src/elements/adjoint/generate_adjoints.py --write`"
        )
    finally:
        sys.path.remove(str(gen_dir))


@functools.lru_cache(maxsize=None)
def _forward_maps():
    """The SymPy forward maps of the VJP generator (src/elements/adjoint/)."""
    import importlib.util
    import pathlib
    import sys

    path = (
        pathlib.Path(__file__).resolve().parents[2]
        / "src"
        / "elements"
        / "adjoint"
        / "forward_maps.py"
    )
    name = "_impactx_adjoint_forward_maps"
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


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
def _forward_map_functions(name):
    """An element's forward map as mpmath functions of (state, params, constants)."""
    import sympy as sp

    fm = _forward_maps()
    em = fm.by_name(name)
    args = [*fm.PHASE, *(s for _, s in em.params), *em.const_syms, fm.NSLICE]
    modules = [{"quad_cosc": _mp_cosc, "quad_sinc": _mp_sinc}, "mpmath"]
    fns = {k: sp.lambdify(args, e, modules=modules) for k, e in em.forward().items()}
    return em, fns


def _ref_constants(ref):
    """Values of the reference-particle constants of the forward maps, in mpmath."""
    import mpmath as mp

    beta, gamma, pt = mp.mpf(ref.beta), mp.mpf(ref.gamma), mp.mpf(ref.pt)
    return {
        "betgam2": pt**2 - 1,
        "beta": beta,
        "gamma": gamma,
        "const1": 1 / (2 * beta**3 * gamma**2),
        "ibeta": 1 / beta,
        "ibet": 1 / beta,
        "ibetagam2": 1 / (beta * gamma) ** 2,
        "dgdk": mp.mpf(1),  # ChrQuad with unit=0 (MAD-X convention)
    }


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
)


def test_forward_map_parity_covers_all_elements():
    """Every element with a SymPy forward map has a value-parity case."""
    pytest.importorskip("sympy")
    names = {el.name for el in _forward_maps().ALL_ELEMENTS}
    assert names == {name for name, _ in _PARITY_CASES}


@pytest.mark.parametrize("reverse", [False, True], ids=["ds+", "ds-"])
@pytest.mark.parametrize(
    "name,params",
    _PARITY_CASES,
    ids=[
        name + "-" + "-".join(f"{k}={v:g}" for k, v in params.items())
        for name, params in _PARITY_CASES
    ],
)
def test_forward_map_parity(name, params, reverse):
    """The compiled push of an element agrees with its SymPy forward map.

    The VJPs are generated from the SymPy forward maps (forward_maps.py), which mirror
    the C++ pushers. Both are evaluated on the same particles: the map with 40 digits
    (mpmath), the push in the build's particle precision, for a forward and a reversed
    (ds < 0) element. Errors are in units of the precision's eps, relative to each
    coordinate's magnitude; for t relative to ds, since the t update cancels terms of
    order ds.
    """
    pytest.importorskip("sympy")
    import mpmath as mp

    from impactx import autograd as ixad

    em, fns = _forward_map_functions(name)
    element = getattr(elements, name)(name="e", nslice=1, **params)
    if reverse:
        element.reverse()
    sim = _make_sim([element], npart=16)
    try:
        before = [_np(c).astype(float) for c in ixad.beam_state(sim)]
        consts = _ref_constants(sim.beam.ref)
        # the parameter values as stored (rounded to the particle precision)
        values = [mp.mpf(getattr(element, n)) for n, _ in em.params]
        sim.track_particles()
        after = [_np(c).astype(float) for c in ixad.beam_state(sim)]
    finally:
        sim.finalize()

    single = Config.precision_particles == "SINGLE"
    eps = np.finfo(np.float32 if single else np.float64).eps
    order = ["x", "y", "t", "px", "py", "pt"]
    worst = {}
    with mp.workdps(40):
        args = values + [consts[s.name] for s in em.const_syms] + [mp.mpf(1)]
        for i in range(len(before[0])):
            state = [mp.mpf(float(c[i])) for c in before]
            for j, k in enumerate(order):
                expected = fns[k](*state, *args)
                magnitude = max(abs(expected), abs(state[j]), mp.mpf("1e-300"))
                if k == "t":
                    magnitude = max(magnitude, abs(values[0]))  # ds
                error = abs(mp.mpf(float(after[j][i])) - expected)
                worst[k] = max(worst.get(k, 0.0), float(error / magnitude) / eps)
    assert max(worst.values()) <= 16, (
        f"{name}: C++ push vs SymPy map, max error in eps per coordinate: {worst}"
    )
