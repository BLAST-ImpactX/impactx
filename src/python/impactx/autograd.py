"""
Differentiable particle tracking for ImpactX, exposed to PyTorch.

This wraps the reverse-mode (per-element VJP / adjoint) C++ tracking loop as a
``torch.autograd.Function``. The forward pass is the ordinary, gradient-free
``ImpactX.track_particles()`` (so differentiable and non-differentiable runs are
bit-identical); the backward pass walks the lattice and reference particle
backward by the exact inverse maps -- no taped state -- recovering the primal in
place and accumulating gradients w.r.t. both the initial beam state and the
elements' float parameters. Only the final beam and reference particle are kept
for the backward pass, which can therefore be run more than once.

Requires ImpactX to be built with ``-DImpactX_ADJOINT=ON`` (the default) and
PyTorch to be importable.

Example
-------
>>> from impactx import autograd as ixad
>>> x, y, t, px, py, pt = ixad.beam_state(sim, requires_grad=True)
>>> k = ixad.lattice_param(sim, element_index=1, name="k", requires_grad=True)
>>> out = ixad.track(sim, x, y, t, px, py, pt, params={(1, "k"): k})
>>> loss = (out[0] ** 2).sum()  # e.g. <x^2>
>>> loss.backward()
>>> x.grad, k.grad  # dL/dx_initial, dL/dk
"""

from __future__ import annotations

import numpy as np

from . import impactx_pybind as _cxx

try:
    import torch
except ImportError as exc:  # pragma: no cover - depends on env
    torch = None
    _TORCH_IMPORT_ERROR: Exception | None = exc
else:
    _TORCH_IMPORT_ERROR = None

# phase-space component order, matching the C++ get/set_beam_state
_PS = ("x", "y", "t", "px", "py", "pt")


def _require_torch():
    if torch is None:  # pragma: no cover - depends on env
        raise RuntimeError(
            "impactx.autograd requires PyTorch to be installed in the active "
            "Python environment."
        ) from _TORCH_IMPORT_ERROR


def _require_adjoint():
    if not hasattr(_cxx, "track_particles_adjoint"):
        raise RuntimeError(
            "impactx.autograd requires ImpactX built with -DImpactX_ADJOINT=ON."
        )


def _np(tensor) -> np.ndarray:
    """Detached, contiguous float64 numpy view of a torch tensor."""
    return np.ascontiguousarray(tensor.detach().cpu().numpy(), dtype=np.float64)


def beam_state(sim, *, requires_grad: bool = False, dtype=None):
    """Return the current beam phase space as six 1-D torch tensors.

    The order matches the tracking/seeding order used internally, so these are
    the correct leaves to differentiate w.r.t. the initial beam state.
    """
    _require_torch()
    _require_adjoint()
    arrays = _cxx.get_beam_state(sim)
    dtype = dtype or torch.float64
    return tuple(
        torch.tensor(np.asarray(a), dtype=dtype, requires_grad=requires_grad)
        for a in arrays
    )


def lattice_param(
    sim, element_index: int, name: str, *, requires_grad: bool = True, dtype=None
):
    """Return a scalar torch tensor seeded with a lattice element's float parameter."""
    _require_torch()
    _require_adjoint()
    names = _cxx.lattice_adjoint_param_names(sim)[element_index]
    if name not in names:
        raise KeyError(
            f"element {element_index} has no differentiable parameter '{name}' "
            f"(available: {names})"
        )
    ordinal = names.index(name)
    value = _cxx.get_lattice_param(sim, element_index, ordinal)
    dtype = dtype or torch.float64
    return torch.tensor(float(value), dtype=dtype, requires_grad=requires_grad)


def _build_manifest(sim, params):
    """Map a {(element_index, name): tensor} dict to an ordered manifest.

    Returns (manifest, param_tensors) where manifest[slot] = (element_index,
    name, ordinal) aligns with param_tensors[slot].

    An element can occupy several lattice positions; its parameter is then one
    physical quantity and may be passed only once, at any of its positions.
    """
    names_per_elem = _cxx.lattice_adjoint_param_names(sim)
    element_ids = _cxx.lattice_element_ids(sim)
    manifest = []
    param_tensors = []
    seen = {}
    for (eidx, name), tens in (params or {}).items():
        avail = names_per_elem[eidx]
        if name not in avail:
            raise KeyError(
                f"element {eidx} has no differentiable parameter '{name}' "
                f"(available: {avail})"
            )
        key = (element_ids[eidx], name)
        if key in seen:
            raise ValueError(
                f"elements {seen[key]} and {eidx} are the same element: pass its "
                f"parameter '{name}' only once"
            )
        seen[key] = eidx
        manifest.append((int(eidx), str(name), int(avail.index(name))))
        param_tensors.append(tens)
    return manifest, param_tensors


def _validate_adjoint_lattice(sim):
    """Every element must either provide a VJP or be an identity element."""
    _cxx.validate_adjoint_lattice(sim)


if torch is not None:

    class _ReversibleTrack(torch.autograd.Function):
        """torch.autograd.Function around the ImpactX forward/adjoint tracking."""

        @staticmethod
        def forward(ctx, sim, manifest, x, y, t, px, py, pt, *param_values):
            # inject differentiable element parameters for this forward
            for slot, (eidx, _name, ordinal) in enumerate(manifest):
                _cxx.set_lattice_param(
                    sim,
                    eidx,
                    ordinal,
                    float(param_values[slot].detach().reshape(()).item()),
                )

            # write the input beam state, run the gradient-free forward tracker
            _cxx.set_beam_state(sim, _np(x), _np(y), _np(t), _np(px), _np(py), _np(pt))
            sim.track_particles()

            # read the output beam state
            out = _cxx.get_beam_state(sim)

            ctx.sim = sim
            ctx.manifest = manifest
            ctx.n_params = len(param_values)
            ctx.dtype = x.dtype
            ctx.device = x.device
            out_tensors = tuple(
                torch.tensor(np.asarray(a), dtype=x.dtype, device=x.device) for a in out
            )
            # The output tensors and the reference particle are the final state (the
            # boundary the reverse pass starts from); save them so backward can
            # restore it and re-run.
            ctx.save_for_backward(*out_tensors)
            ctx.final_ref = sim.beam.ref.copy()
            return out_tensors

        @staticmethod
        def backward(ctx, gx, gy, gt, gpx, gpy, gpt):
            sim = ctx.sim
            grads_out = [gx, gy, gt, gpx, gpy, gpt]

            # torch may pass undefined (None) cotangents for unused outputs; treat
            # them as zeros sized to the beam (all-None means nothing to do).
            present = [g for g in grads_out if g is not None]
            if not present:
                return (None, None) + (None,) * 6 + (None,) * ctx.n_params
            count = int(present[0].numel())
            seed = [
                _np(g) if g is not None else np.zeros(count, dtype=np.float64)
                for g in grads_out
            ]

            # The reverse pass recovers the primal by inverse-pushing the beam and
            # the reference particle in place, so restore both to the saved final
            # state first (keeps backward re-runnable; no per-step tape, just this
            # boundary state).
            sim.beam.set_ref_particle(ctx.final_ref)
            _cxx.set_beam_state(sim, *(_np(t) for t in ctx.saved_tensors))

            # set up + seed the cotangents with dL/d(final state)
            adj = _cxx.add_cotangent_components(sim, False)
            _cxx.seed_cotangents(sim, adj, *seed)

            # reverse-mode pass: returns per-element parameter gradients, and the
            # cotangents now hold dL/d(initial state)
            param_grads = _cxx.track_particles_adjoint(sim, adj)
            gin = _cxx.read_cotangents(sim, adj)

            grad_state = tuple(
                torch.tensor(np.asarray(a), dtype=ctx.dtype, device=ctx.device)
                for a in gin
            )
            grad_params = tuple(
                torch.tensor(
                    float(param_grads[eidx][ordinal]),
                    dtype=ctx.dtype,
                    device=ctx.device,
                )
                for (eidx, _name, ordinal) in ctx.manifest
            )
            # grads for (sim, manifest) are None; then 6 state grads, then param grads
            return (None, None, *grad_state, *grad_params)


def track(sim, x, y, t, px, py, pt, params=None):
    """Differentiably track a beam through ``sim``'s lattice.

    @param sim an :class:`ImpactX` whose lattice and beam are configured
    @param x,y,t,px,py,pt initial beam-state tensors (see :func:`beam_state`)
    @param params optional dict ``{(element_index, name): tensor}`` of element
                  float parameters to differentiate w.r.t.
    @return a 6-tuple of output beam-state tensors (x,y,t,px,py,pt)
    """
    _require_torch()
    _require_adjoint()
    _validate_adjoint_lattice(sim)
    # Add the cotangent runtime components up front (idempotent), so the beam's
    # SoA schema is fixed before the first forward track. Adding them later (e.g.
    # lazily in backward) would desynchronize the lost-particle container that
    # collect_lost_particles keeps attribute-aligned with the beam.
    _cxx.add_cotangent_components(sim, False)
    manifest, param_tensors = _build_manifest(sim, params)
    return _ReversibleTrack.apply(sim, manifest, x, y, t, px, py, pt, *param_tensors)
