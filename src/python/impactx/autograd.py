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

A ``LinearMap`` is inverted with the symplectic inverse of its transport map, so the
map must be symplectic; tracking checks this before it starts. The recovered state
is then exact up to the symplecticity of the stored map, which the check accepts to
1e-10 in double and 1e-4 in single precision.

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

from . import impactx_pybind as _cxx

try:
    import torch
except ImportError as exc:  # pragma: no cover - depends on env
    torch = None
    _TORCH_IMPORT_ERROR: Exception | None = exc
else:
    _TORCH_IMPORT_ERROR = None

# beam phase-space components, in (x, y, t, px, py, pt) order
_PS_COMPS = (
    "position_x",
    "position_y",
    "position_t",
    "momentum_x",
    "momentum_y",
    "momentum_t",
)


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


def _particle_dtype():
    """The torch dtype of the particle data."""
    from . import Config

    return torch.float64 if Config.precision_particles == "DOUBLE" else torch.float32


def _tiles(sim):
    """Yield the real components of every particle tile of the beam (this rank).

    Each component is a zero-copy view of the particle data: NumPy on CPU, CuPy on
    GPU. The tile order is the same in every call.
    """
    from . import ImpactXParIter

    beam = sim.beam
    for lev in range(beam.finest_level + 1):
        for pti in ImpactXParIter(beam, level=lev):
            yield pti.soa().to_xp().real


def _gather(sim, comps):
    """Copy particle components out of the beam, as 1-D torch tensors.

    The tensors live on the device of the particle data and do not alias it.
    """
    if not comps:
        return ()
    parts = {c: [] for c in comps}
    for real in _tiles(sim):
        for c in comps:
            parts[c].append(torch.as_tensor(real[c]))
    return tuple(
        torch.cat(parts[c]) if parts[c] else torch.empty(0, dtype=_particle_dtype())
        for c in comps
    )


def _scatter(sim, comps, values):
    """Copy 1-D tensors (in the order of :func:`_gather`) into particle components."""
    if not comps:
        return
    offset = 0
    for real in _tiles(sim):
        count = len(real[comps[0]])
        for c, value in zip(comps, values):
            # alias the particle data and copy into it, across devices and dtypes
            torch.as_tensor(real[c]).copy_(
                torch.as_tensor(value).detach()[offset : offset + count]
            )
        offset += count


def _fill(sim, comps, value):
    """Set particle components to a value in place, without allocating a tensor.

    Writes through torch, like :func:`_scatter`, so both run on the same stream.
    """
    if not comps:
        return
    for real in _tiles(sim):
        for c in comps:
            torch.as_tensor(real[c]).fill_(value)


def beam_state(sim, *, requires_grad: bool = False, dtype=None):
    """Return the current beam phase space as six 1-D torch tensors.

    The order matches the tracking/seeding order used internally, so these are
    the correct leaves to differentiate w.r.t. the initial beam state.
    """
    _require_torch()
    _require_adjoint()
    return tuple(
        t.to(dtype=dtype or t.dtype).requires_grad_(requires_grad)
        for t in _gather(sim, _PS_COMPS)
    )


def set_beam_state(sim, x, y, t, px, py, pt):
    """Write the beam phase space from six 1-D tensors or arrays (see :func:`beam_state`)."""
    _require_torch()
    _require_adjoint()
    _scatter(sim, _PS_COMPS, (x, y, t, px, py, pt))


def _adjoint_param_names(element):
    """Names of an element's differentiable float parameters, empty without a VJP."""
    return getattr(element, "adjoint_param_names", ())


def lattice_param(
    sim, element_index: int, name: str, *, requires_grad: bool = True, dtype=None
):
    """Return a scalar torch tensor seeded with a lattice element's float parameter."""
    _require_torch()
    _require_adjoint()
    element = sim.lattice[element_index]
    names = _adjoint_param_names(element)
    if name not in names:
        raise KeyError(
            f"element {element_index} has no differentiable parameter '{name}' "
            f"(available: {names})"
        )
    value = getattr(element, name)
    dtype = dtype or torch.float64
    return torch.tensor(float(value), dtype=dtype, requires_grad=requires_grad)


def _build_manifest(sim, params):
    """Map a {(element_index, name): tensor} dict to an ordered manifest.

    Returns (manifest, param_tensors) where manifest[slot] = (element_index,
    element, name, ordinal) aligns with param_tensors[slot]. ``element`` is the
    tracked lattice element itself, so setting its attribute retunes the lattice.

    An element can occupy several lattice positions; its parameter is then one
    physical quantity and may be passed only once, at any of its positions.
    """
    lattice = sim.lattice
    manifest = []
    param_tensors = []
    seen = {}
    for (eidx, name), tens in (params or {}).items():
        element = lattice[eidx]
        avail = _adjoint_param_names(element)
        if name not in avail:
            raise KeyError(
                f"element {eidx} has no differentiable parameter '{name}' "
                f"(available: {avail})"
            )
        key = (id(element), name)
        if key in seen:
            raise ValueError(
                f"elements {seen[key]} and {eidx} are the same element: pass its "
                f"parameter '{name}' only once"
            )
        seen[key] = eidx
        manifest.append((int(eidx), element, str(name), int(avail.index(name))))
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
            # set the differentiable element parameters for this forward
            for slot, (_eidx, element, name, _ordinal) in enumerate(manifest):
                setattr(element, name, float(param_values[slot].detach().reshape(())))

            # write the input beam state, run the gradient-free forward tracker
            _scatter(sim, _PS_COMPS, (x, y, t, px, py, pt))
            sim.track_particles()

            ctx.sim = sim
            ctx.manifest = manifest
            # the cotangent of an output the loss does not use arrives as None, not
            # as a tensor of zeros (backward sets it to zero in place)
            ctx.set_materialize_grads(False)
            ctx.n_params = len(param_values)
            # each parameter gradient matches its tensor's dtype and device
            ctx.param_meta = [(p.dtype, p.device) for p in param_values]
            ctx.dtype = x.dtype
            ctx.device = x.device

            # read the output beam state
            out_tensors = tuple(
                o.to(dtype=x.dtype, device=x.device) for o in _gather(sim, _PS_COMPS)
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

            # the cotangents of the outputs the loss does not use are None (zero)
            if all(g is None for g in grads_out):
                return (None, None) + (None,) * 6 + (None,) * ctx.n_params

            # The reverse pass recovers the primal by inverse-pushing the beam and
            # the reference particle in place, so restore both to the saved final
            # state first (keeps backward re-runnable; no per-step tape, just this
            # boundary state).
            sim.beam.set_ref_particle(ctx.final_ref)
            _scatter(sim, _PS_COMPS, ctx.saved_tensors)

            # set up + seed the cotangents with dL/d(final state): copy the given
            # ones, set the others to zero in place (the components still hold the
            # previous backward pass's values)
            adj = _cxx.add_cotangent_components(sim, False)
            names = _cxx.adjoint_cotangent_names
            _scatter(
                sim,
                [n for n, g in zip(names, grads_out) if g is not None],
                [g for g in grads_out if g is not None],
            )
            _fill(sim, [n for n, g in zip(names, grads_out) if g is None], 0.0)

            # reverse-mode pass: returns per-element parameter gradients, and the
            # cotangents now hold dL/d(initial state)
            param_grads = _cxx.track_particles_adjoint(sim, adj)

            # dL/d(initial state) for the state inputs that need it (inputs 2-7 of
            # forward): copies, since the next backward pass overwrites the
            # cotangent components and torch may keep a returned tensor as .grad
            wanted = ctx.needs_input_grad[2:8]
            gathered = iter(_gather(sim, [n for n, w in zip(names, wanted) if w]))
            grad_state = tuple(
                next(gathered).to(dtype=ctx.dtype, device=ctx.device) if w else None
                for w in wanted
            )
            grad_params = tuple(
                torch.tensor(
                    float(param_grads[eidx][ordinal]), dtype=dtype, device=device
                )
                for (eidx, _element, _name, ordinal), (dtype, device) in zip(
                    ctx.manifest, ctx.param_meta
                )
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
