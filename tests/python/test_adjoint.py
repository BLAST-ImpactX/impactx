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

import numpy as np
import pytest

from impactx import ImpactX, distribution, elements, impactx_pybind

# skip the whole module unless built with ImpactX_ADJOINT and torch is importable
torch = pytest.importorskip("torch")
pytestmark = pytest.mark.skipif(
    not hasattr(impactx_pybind, "track_particles_adjoint"),
    reason="ImpactX was built without -DImpactX_ADJOINT=ON",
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
            np.testing.assert_allclose(
                a.detach().numpy(), b.numpy(), rtol=1e-9, atol=1e-12
            )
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


def test_sbend_gradcheck():
    """gradcheck of a sector bend w.r.t. beam state, ds and bend radius rc."""
    from impactx import autograd as ixad

    sim = _make_sim([elements.Sbend(ds=0.5, rc=2.0, nslice=1, name="b")])
    try:
        x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
        ds = ixad.lattice_param(sim, 0, "ds", requires_grad=True)
        rc = ixad.lattice_param(sim, 0, "rc", requires_grad=True)

        def f(x, y, t, px, py, pt, ds, rc):
            out = ixad.track(
                sim, x, y, t, px, py, pt, params={(0, "ds"): ds, (0, "rc"): rc}
            )
            return torch.stack([(o**2).sum() for o in out]).sum()

        assert torch.autograd.gradcheck(
            f, (x, y, t, px, py, pt, ds, rc), eps=1e-6, atol=1e-6, rtol=1e-3
        )
    finally:
        sim.finalize()


def test_sbend_rc_property():
    """Sbend.rc is the settable, signed parameter; signed_rc(ref) the orbit radius."""
    sim = _make_sim([elements.Sbend(ds=1.0, rc=-3.0, nslice=1, name="b")])
    try:
        bend = sim.lattice[0]
        ref = sim.beam.ref
        assert bend.rc == -3.0
        assert bend.signed_rc(ref) == -3.0

        bend.rc = 2.5
        assert sim.lattice[0].rc == 2.5
        assert bend.signed_rc(ref) == 2.5

        with pytest.raises(TypeError):
            bend.signed_rc()
    finally:
        sim.finalize()


def test_arc_cell_gradcheck():
    """End-to-end gradcheck of a drift-bend-drift arc cell w.r.t. state and rc."""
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
        rc = ixad.lattice_param(sim, 1, "rc", requires_grad=True)

        def f(x, y, t, px, py, pt, rc):
            out = ixad.track(sim, x, y, t, px, py, pt, params={(1, "rc"): rc})
            return torch.stack([(o**2).sum() for o in out]).sum()

        assert torch.autograd.gradcheck(
            f, (x, y, t, px, py, pt, rc), eps=1e-6, atol=1e-6, rtol=1e-3
        )
    finally:
        sim.finalize()


def test_constf_gradcheck():
    """gradcheck of constant focusing w.r.t. state and kx, ky, kt, ds.

    kx > 0 (focus, cos/sin) and ky < 0 (defocus, cosh/sinh) exercise both branches
    of ConstF::compute_constants; the entire-function (cos/sinc of K*s^2) VJP
    differentiates *through* that branch, so dL/dk* is smooth across it.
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

    ChrQuad's focusing is chromatic (omega depends on the particle's delta1), so the
    VJP also carries the dL/dpt coupling through the focusing. The entire-function
    form removes ChrQuad::operator()'s focus/defocus ternaries and the oscillatory/
    hyperbolic plane swap in the longitudinal update, and cancels its 1/omega
    prefactor, so the gradient stays smooth into the k=0 drift limit.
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

    The VJP recomputes the map as entire functions cos/sinc of z=k*s^2, which are
    analytic in k, so the gradient is smooth across the focus/defocus/drift branch
    of Quad::compute_constants (differentiating through it).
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
        out_ad = [o.detach().numpy() for o in ixad.track(sim, *state)]

        # reset to the same initial beam and run the ordinary tracker directly
        ixad.set_beam_state(sim, *state)
        sim.track_particles()
        ref = ixad.beam_state(sim)

        for a, b in zip(out_ad, ref):
            np.testing.assert_allclose(a, b.numpy(), rtol=1e-12, atol=1e-14)
    finally:
        sim.finalize()


_REF_FIELDS = ("s", "x", "y", "z", "t", "px", "py", "pz", "pt")


def _ref_values(ref):
    return np.array([getattr(ref, f) for f in _REF_FIELDS])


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
        rc = ixad.lattice_param(sim, 1, "rc", requires_grad=True)
        out = ixad.track(sim, *state, params={(1, "rc"): rc})
        ref_exit = _ref_values(sim.beam.ref)
        # the bend moves the reference particle: a stale restore is detectable
        assert not np.allclose(ref_entrance, ref_exit)

        loss = torch.stack([(o**2).sum() for o in out]).sum()
        inputs = (*state, rc)
        grads = []
        for _ in range(2):
            grads.append(torch.autograd.grad(loss, inputs, retain_graph=True))
            # each backward walks the reference particle back to the entrance
            np.testing.assert_allclose(
                _ref_values(sim.beam.ref), ref_entrance, rtol=1e-12, atol=1e-12
            )

        for a, b in zip(*grads):
            np.testing.assert_array_equal(a.numpy(), b.numpy())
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


def test_identity_elements_pass_through():
    """Empty elements and markers need no VJP: gradients match the lattice without them."""
    from impactx import autograd as ixad

    def grads(lattice):
        sim = _make_sim(lattice)
        try:
            state = ixad.beam_state(sim, requires_grad=True)
            out = ixad.track(sim, *state)
            torch.stack([(o**2).sum() for o in out]).sum().backward()
            return [s.grad.detach().numpy().copy() for s in state]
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
