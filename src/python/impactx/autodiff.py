"""
Differentiable particle tracking for ImpactX, exposed to PyTorch.

This wraps the reverse-mode (per-element VJP / adjoint) C++ tracking loop as a
``torch.autograd.Function``. The forward pass is the ordinary, gradient-free
``ImpactX.track_particles()`` (so differentiable and non-differentiable runs are
bit-identical); the backward pass walks the lattice and reference particle
backward by the exact inverse maps -- no taped state -- recovering the primal in
place and accumulating gradients w.r.t. both the initial beam and the elements'
float parameters. Only the final beam and reference particle are kept for the
backward pass, which can therefore be run more than once.

A beam is a :class:`BeamState`: the phase-space coordinates of its particles,
``x, y, t, px, py, pt``, and the kinetic energy ``kin_energy_MeV`` of the reference
particle they are relative to. :func:`beam_state` reads it from a simulation, and
:func:`track_particles` takes the beam at the lattice entrance and returns the one at
the exit.

The reference particle of the simulation is the one at the lattice entrance, before
and after :func:`track_particles` and its backward pass, so that repeated calls start
from the same reference particle, also through elements that change its energy (e.g.
an RF cavity). The returned beam is relative to the reference particle at the lattice
exit, and has its kinetic energy; ``ref = sim.beam.ref.copy();
sim.track_reference(ref)`` computes the rest of it.

The maps of most elements depend on the energy of the reference particle (through
beta, gamma and the magnetic rigidity), and some elements change it, e.g. a
``ShortRF`` with its ``V`` and ``phase``. The gradients of such parameters include
their effect on all later elements: the backward pass carries the cotangent of the
reference energy from the first element whose energy-changing parameters need
gradients, or from the entrance if the entrance energy needs one, to the lattice
exit, and only there. Strengths in normalized units (e.g. a ``Quad``'s ``k`` in
1/m^2) follow the reference energy; strengths in SI units (T/m) do not, so their
focusing changes with it. The exit energy can enter the loss, e.g. as the energy
gain. The beam coordinates are relative to the reference particle: a different
entrance energy moves the beam with it.

The forward pass sets the passed parameters in the lattice elements, and the entrance
energy in the reference particle, and leaves them set. Its backward pass runs
with the values of its own forward pass, also when other forward passes ran in between
(as in ``torch.autograd.gradcheck``), and leaves the parameters and the reference
particle as it found them. The other settings of the elements must not change
between a forward pass and its backward pass; the backward pass raises if the lattice
changed its elements or periods.

Differentiable tracking needs open particle boundaries, no user hooks (they run only
in the forward pass), no collective effects and no spin tracking;
:func:`track_particles` checks this before it starts, and raises if the forward pass
loses particles, e.g. at apertures, since the backward pass cannot recover them.

Elements are given by their position in the lattice or by their name, e.g.
``{("q1", "k"): k}``. Names do not need to be unique in a lattice, but a name used
here must stand for one element, which can be at several positions.

Parameters are floats, or matrices like the 6x6 transport map ``R`` of a
``LinearMap``: :func:`lattice_param` then returns, and :func:`track_particles` takes,
a tensor of the matrix's shape, and its gradient has that shape too.

A ``LinearMap`` is inverted with the symplectic inverse of its transport map, so the
map must be symplectic; tracking checks this, for the map and its inverse, before it
starts. The recovered state is then exact up to the symplecticity of the stored map,
which the check accepts to 1e-10 in double and 1e-4 in single precision. To optimize ``R``, keep it symplectic
by construction, e.g. ``R = R0 @ torch.linalg.matrix_exp(J @ S)`` with the symplectic
form ``J`` and a symmetric ``S``; the gradients then reach ``S`` through PyTorch.

Requires ImpactX to be built with ``-DImpactX_ADJOINT=ON`` (the default) and
PyTorch to be importable.

Example
-------
>>> from impactx import autodiff
>>> beam = autodiff.beam_state(sim, requires_grad=True)
>>> k = autodiff.lattice_param(sim, "q1", "k")
>>> out = autodiff.track_particles(sim, beam, {("q1", "k"): k})
>>> loss = (out.x**2).sum()
>>> loss.backward()
>>> beam.x.grad, k.grad  # dL/dx_initial, dL/dk

>>> params = autodiff.lattice_param(sim, [("q1", "k"), ("q2", "k")])  # several
>>> out = autodiff.track_particles(sim, beam, params)

>>> beam = autodiff.beam_state(sim, requires_grad="kin_energy_MeV")
>>> out = autodiff.track_particles(sim, beam, params)
>>> (out.kin_energy_MeV - beam.kin_energy_MeV).backward()  # the energy gain

>>> R = autodiff.lattice_param(sim, 2, "R")  # a LinearMap: 6x6
>>> out = autodiff.track_particles(sim, beam, {(2, "R"): R})
"""

from __future__ import annotations

import operator
from collections.abc import Iterable
from typing import NamedTuple

import numpy as np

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


class BeamState(NamedTuple):
    """A beam: the phase-space coordinates of its particles, and the kinetic energy of
    the reference particle that they are relative to.

    The coordinates are 1-D tensors, with one value per particle of the beam on this
    MPI rank. As in the particle data of ImpactX, positions are in meters and momenta
    are normalized by the reference momentum (unitless). ``kin_energy_MeV`` is a 0-d
    tensor or a float, in MeV, or None for the kinetic energy of the reference particle
    of the simulation.
    """

    x: torch.Tensor
    y: torch.Tensor
    t: torch.Tensor
    px: torch.Tensor
    py: torch.Tensor
    pt: torch.Tensor
    kin_energy_MeV: torch.Tensor | float | None = None


# the coordinates of a BeamState, in the order of _PS_COMPS
_COORDINATES = BeamState._fields[:6]


def _as_beam_state(beam):
    """A BeamState of the given one, or of a tuple or list of its fields."""
    if isinstance(beam, BeamState):
        return beam
    if isinstance(beam, (tuple, list)) and len(beam) in (6, 7):
        return BeamState(*beam)
    raise TypeError(
        f"the beam is a BeamState, with the fields {BeamState._fields}, but got "
        f"{type(beam).__name__}"
        + (f" with {len(beam)} entries" if isinstance(beam, (tuple, list)) else "")
    )


def _require_torch():
    if torch is None:  # pragma: no cover - depends on env
        raise RuntimeError(
            "impactx.autodiff requires PyTorch to be installed in the active "
            "Python environment."
        ) from _TORCH_IMPORT_ERROR


def _require_adjoint():
    if not hasattr(_cxx, "track_particles_adjoint"):
        raise RuntimeError(
            "impactx.autodiff requires ImpactX built with -DImpactX_ADJOINT=ON."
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
    """Copy 1-D tensors (in the order of :func:`_gather`) into particle components.

    Each tensor must have one value per particle of the beam on this rank.
    """
    if not comps:
        return
    tiles = list(_tiles(sim))
    count = sum(len(real[comps[0]]) for real in tiles)
    for c, value in zip(comps, values):
        if len(value) != count:
            raise ValueError(
                f"the beam has {count} particles on this rank, but the values for "
                f"{c} have {len(value)}"
            )
    offset = 0
    for real in tiles:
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


def _set_kin_energy(sim, kin_energy):
    """Set the kinetic energy of the reference particle of sim, in MeV, unless it has
    it already: setting it computes the momentum from it, which can round differently.
    """
    value = float(kin_energy)
    if value != sim.beam.ref.kin_energy_MeV:
        sim.beam.ref.set_kin_energy_MeV(value)


def beam_state(
    sim, *, requires_grad: bool | str | Iterable[str] = False, dtype=None
) -> BeamState:
    """Return the beam of ``sim`` as a :class:`BeamState` of torch tensors.

    The coordinates are copies of the particle data on this rank, on its device. The
    kinetic energy of the reference particle is a 0-d tensor on the CPU, like the
    parameters of :func:`lattice_param`.

    @param requires_grad which tensors need gradients: True or False for all of them,
                         or the names of the fields that need them, e.g.
                         "kin_energy_MeV" or ("x", "px")
    @param dtype the dtype of all tensors; by default, the precision of the particles
                 for the coordinates and float64 for the kinetic energy
    """
    _require_torch()
    _require_adjoint()
    if isinstance(requires_grad, bool):
        wanted = set(BeamState._fields) if requires_grad else set()
    else:
        wanted = (
            {requires_grad} if isinstance(requires_grad, str) else set(requires_grad)
        )
        unknown = wanted - set(BeamState._fields)
        if unknown:
            raise ValueError(
                f"requires_grad has the unknown fields {sorted(unknown)}: a BeamState "
                f"has the fields {BeamState._fields}"
            )
    coordinates = (
        c.to(dtype=dtype or c.dtype).requires_grad_(name in wanted)
        for name, c in zip(_COORDINATES, _gather(sim, _PS_COMPS))
    )
    kin_energy = torch.tensor(
        sim.beam.ref.kin_energy_MeV,
        dtype=dtype or torch.float64,
        requires_grad="kin_energy_MeV" in wanted,
    )
    return BeamState(*coordinates, kin_energy)


def set_beam_state(sim, beam):
    """Write a beam into ``sim``: its coordinates into the particles, and its kinetic
    energy, unless None, into the reference particle.

    @param beam a :class:`BeamState` of tensors or arrays (see :func:`beam_state`), or
                a tuple of its fields; its coordinates have one value per particle of
                the beam on this rank
    """
    _require_torch()
    _require_adjoint()
    beam = _as_beam_state(beam)
    _scatter(sim, _PS_COMPS, beam[:6])
    if beam.kin_energy_MeV is not None:
        _set_kin_energy(sim, beam.kin_energy_MeV)


def _adjoint_param_names(element):
    """Names of an element's differentiable parameters, empty without a VJP."""
    return getattr(element, "adjoint_param_names", ())


def _param_slots(element, name):
    """(offset, size): where a parameter's values are among the element's gradients.

    A float parameter has one value; a matrix parameter, like LinearMap's 6x6 ``R``,
    one per entry, in row-major order.
    """
    names = _adjoint_param_names(element)
    sizes = getattr(element, "adjoint_param_sizes", (1,) * len(names))
    k = names.index(name)
    return sum(sizes[:k]), sizes[k]


def _param_value(element, name):
    """A parameter's value: a float, or the entries of a matrix as a NumPy array."""
    value = getattr(element, name)
    if isinstance(value, (int, float)):
        return float(value)
    return np.array(value.to_numpy(), dtype=np.float64)  # e.g. a Map6x6


def _set_param(element, name, value):
    """Set a parameter from a tensor or an array of its shape (0-d for a float), e.g.
    from :func:`_param_value`."""
    if torch is not None and isinstance(value, torch.Tensor):
        value = value.detach().to(device="cpu", dtype=torch.float64).numpy()
    entries = np.asarray(value, dtype=np.float64)
    current = getattr(element, name)
    if isinstance(current, (int, float)):
        setattr(element, name, float(entries.reshape(())))
        return
    start = current.starting_index
    for index, v in np.ndenumerate(entries):
        current[tuple(i + start for i in index)] = float(v)
    setattr(element, name, current)


def _lattice_layout(sim):
    """What the backward pass needs unchanged from its forward pass, besides the
    parameter values: the sequence of elements and the number of periods."""
    return sim.lattice.generation, sim.periods


def _elements_by_name(lattice, keys):
    """{name: [(position, element), ...]} of the lattice elements that have a name; empty
    if none of the keys, (element position or name, parameter name), uses a name."""
    named = {}
    if not any(isinstance(element, str) for element, _ in keys):
        return named
    for position, element in enumerate(lattice):
        name = getattr(element, "name", None)
        if name is not None:
            named.setdefault(name, []).append((position, element))
    return named


def _element_position(lattice, element, named):
    """The position of an element in the lattice, counted from the start.

    @param element the element's position, where a negative one counts from the end of
                   the lattice, as in Python lists; or its name. If the element is at
                   several positions, its name gives the first one.
    @param named see _elements_by_name
    """
    if not isinstance(element, str):
        position, size = operator.index(element), len(lattice)
        if not -size <= position < size:
            raise IndexError(
                f"lattice position {position} is out of range: the lattice has {size} "
                "elements"
            )
        return position + size if position < 0 else position

    found = named.get(element)
    if not found:
        raise KeyError(f"the lattice has no element named '{element}'")
    first_position, first = found[0]
    if any(el is not first for _, el in found):
        raise ValueError(
            f"the name '{element}' is ambiguous: different elements have it, at the "
            f"lattice positions {[i for i, _ in found]}. Use the position instead."
        )
    return first_position


def lattice_param(
    sim,
    element: int | str | list[tuple[int | str, str]],
    element_param: str | None = None,
    *,
    requires_grad: bool = True,
    dtype=None,
):
    """Return a torch tensor seeded with a lattice element's parameter, or a dict of them
    for a list of parameters.

    A float parameter gives a 0-d tensor; a matrix parameter, like LinearMap's ``R``, a
    tensor of the matrix's shape (6x6).

    @param element the element's position in the lattice, or its name; or a list of
                   ``(element, element_param)`` tuples, without the next argument
    @param element_param the name of the element's parameter, e.g. "k"
    @return the tensor; for a list, the dict ``{(element, element_param): tensor}``
            that :func:`track_particles` takes as ``params``
    """
    _require_torch()
    _require_adjoint()
    if element_param is not None:
        keys = [(element, element_param)]
    elif isinstance(element, (int, str)):
        raise TypeError("lattice_param needs the element_param, e.g. 'k'")
    else:
        keys = [tuple(k) if isinstance(k, (tuple, list)) else k for k in element]
        for key in keys:
            if not isinstance(key, tuple) or len(key) != 2:
                raise TypeError(
                    "lattice_param takes a list of (element, element_param) tuples, "
                    f"but got the entry {key!r}"
                )

    lattice = sim.lattice
    named = _elements_by_name(lattice, keys)
    tensors = {}
    for given, param in keys:
        el = lattice[_element_position(lattice, given, named)]
        names = _adjoint_param_names(el)
        if param not in names:
            raise KeyError(
                f"element {given!r} has no differentiable parameter '{param}' "
                f"(available: {names})"
            )
        tensors[given, param] = torch.tensor(
            _param_value(el, param),
            dtype=dtype or torch.float64,
            requires_grad=requires_grad,
        )
    return tensors if element_param is None else tensors[keys[0]]


def _build_manifest(sim, params):
    """Map a {(element position or name, parameter name): tensor} dict to an ordered
    manifest.

    Returns (manifest, param_tensors) where manifest[slot] = (element_index,
    element, name, offset, size) aligns with param_tensors[slot]: the parameter's
    values are gradients [offset, offset + size) of the element. ``element`` is the
    tracked lattice element itself, so setting its attribute retunes the lattice.
    See _element_position for the elements; the manifest holds the position from the
    start.

    An element can occupy several lattice positions; its parameter is then one
    physical quantity and may be passed only once, at any of its positions.
    """
    lattice = sim.lattice
    manifest = []
    param_tensors = []
    seen = {}
    params = params or {}
    named = _elements_by_name(lattice, params)
    for (given, name), tens in params.items():
        # the position from the start, as the backward pass reports the gradients
        eidx = _element_position(lattice, given, named)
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
                f"elements {seen[key]!r} and {given!r} are the same element: pass its "
                f"parameter '{name}' only once"
            )
        seen[key] = given
        offset, size = _param_slots(element, name)
        if tens.numel() != size:
            raise ValueError(
                f"element {eidx} parameter '{name}' has {size} values, "
                f"got a tensor of shape {tuple(tens.shape)}"
            )
        manifest.append((int(eidx), element, str(name), offset, size))
        param_tensors.append(tens)
    return manifest, param_tensors


def _validate_adjoint(sim):
    """The simulation must be differentiable (see impactx_pybind.validate_adjoint)."""
    _cxx.validate_adjoint(sim)


if torch is not None:

    class _ReversibleTrack(torch.autograd.Function):
        """torch.autograd.Function around the ImpactX forward/adjoint tracking."""

        @staticmethod
        def forward(
            ctx,
            sim,
            manifest,
            x,
            y,
            t,
            px,
            py,
            pt,
            kin_energy,
            *param_values,
        ):
            # set the differentiable element parameters for this forward
            for slot, (_eidx, element, name, _offset, _size) in enumerate(manifest):
                _set_param(element, name, param_values[slot])
            # and the kinetic energy of the reference particle at the entrance
            if kin_energy is not None:
                _set_kin_energy(sim, kin_energy)

            # write the input beam state, run the gradient-free forward tracker; the
            # reference particle of sim stays at the entrance (see the module doc)
            entrance_ref = sim.beam.ref.copy()
            n_before = sim.beam.total_number_of_particles()
            _scatter(sim, _PS_COMPS, (x, y, t, px, py, pt))
            try:
                sim.track_particles()
                final_ref = sim.beam.ref.copy()
            finally:
                sim.beam.set_ref_particle(entrance_ref)
            n_lost = n_before - sim.beam.total_number_of_particles()
            if n_lost:
                raise RuntimeError(
                    f"Differentiable tracking: {n_lost} particles were lost in the "
                    "forward pass (e.g. at apertures), and the backward pass cannot "
                    "recover lost particles. Widen the apertures that lose particles "
                    "and add the beam again."
                )

            ctx.sim = sim
            ctx.manifest = manifest
            # the rest energy, for the derivatives of the kinetic energies by refpart.pt
            ctx.mass_MeV = entrance_ref.mass_MeV
            ctx.energy_meta = (
                (kin_energy.dtype, kin_energy.device)
                if kin_energy is not None
                else (torch.float64, torch.device("cpu"))
            )
            # the passed parameters as the elements hold them (in their precision), for
            # the backward pass: other forward passes can set other values before it
            ctx.param_values = [
                _param_value(element, name) for _, element, name, _, _ in manifest
            ]
            ctx.lattice_layout = _lattice_layout(sim)
            # the cotangent of an output the loss does not use arrives as None, not
            # as a tensor of zeros (backward sets it to zero in place)
            ctx.set_materialize_grads(False)
            ctx.n_params = len(param_values)
            # each parameter gradient matches its tensor's dtype, device and shape
            ctx.param_meta = [(p.dtype, p.device, p.shape) for p in param_values]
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
            ctx.final_ref = final_ref
            # and the kinetic energy of the reference particle at the exit
            dtype, device = ctx.energy_meta
            exit_energy = torch.tensor(
                final_ref.kin_energy_MeV, dtype=dtype, device=device
            )
            return (*out_tensors, exit_energy)

        @staticmethod
        def backward(ctx, gx, gy, gt, gpx, gpy, gpt, g_exit_energy):
            sim = ctx.sim
            grads_out = [gx, gy, gt, gpx, gpy, gpt]
            # inputs: sim, manifest, 6 coordinates, kin_energy, params
            n_before_params = 9

            # the cotangents of the outputs the loss does not use are None (zero)
            if all(g is None for g in grads_out) and g_exit_energy is None:
                return (None,) * n_before_params + (None,) * ctx.n_params

            # check before changing any state
            if _lattice_layout(sim) != ctx.lattice_layout:
                raise RuntimeError(
                    "Differentiable tracking: the lattice changed its elements or "
                    "periods between the forward pass and its backward pass. Run the "
                    "forward pass again."
                )

            # The reverse pass recovers the primal by inverse-pushing the beam and
            # the reference particle in place, so restore both to the saved final
            # state first (keeps backward re-runnable; no per-step tape, just this
            # boundary state). It walks the reference particle back to the entrance
            # up to rounding: afterwards, also on errors, the one it found (at the
            # entrance energy of the latest forward pass) replaces it.
            found_ref = sim.beam.ref.copy()
            sim.beam.set_ref_particle(ctx.final_ref)
            try:
                _scatter(sim, _PS_COMPS, ctx.saved_tensors)

                # set up + seed the cotangents with dL/d(final state): copy the given
                # ones, set the others to zero in place (the components still hold
                # the previous backward pass's values)
                _cxx.add_cotangent_components(sim, False)
                names = _cxx.adjoint_cotangent_names
                _scatter(
                    sim,
                    [n for n, g in zip(names, grads_out) if g is not None],
                    [g for g in grads_out if g is not None],
                )
                _fill(sim, [n for n, g in zip(names, grads_out) if g is None], 0.0)

                # reverse-mode pass, with the parameter values of this forward pass:
                # returns the parameter gradients of the elements whose parameters
                # were passed (the others only propagate the cotangents), and the
                # cotangents now hold dL/d(initial state). Then the parameters as the
                # lattice held them.
                held = [
                    _param_value(element, name)
                    for _, element, name, _, _ in ctx.manifest
                ]
                try:
                    for (_, element, name, _, _), value in zip(
                        ctx.manifest, ctx.param_values
                    ):
                        _set_param(element, name, value)
                    # the cotangent of the reference energy: from the elements
                    # whose energy-changing parameters need gradients, from the
                    # entrance for the gradient w.r.t. the entrance energy, and the
                    # gradient of the loss w.r.t. the exit energy
                    # (pt = -1 - kin_energy / mass_MeV)
                    energy = _cxx.ReferenceEnergyAdjoint()
                    energy.elements = sorted(
                        {
                            eidx
                            for slot, (eidx, _, _, offset, size) in enumerate(
                                ctx.manifest
                            )
                            if ctx.needs_input_grad[n_before_params + slot]
                            and set(range(offset, offset + size))
                            & set(_cxx.reference_energy_params(sim, eidx))
                        }
                    )
                    energy.entrance = ctx.needs_input_grad[8]
                    if g_exit_energy is not None:
                        energy.exit_cotangent = -ctx.mass_MeV * float(g_exit_energy)
                    param_grads = _cxx.track_particles_adjoint(
                        sim, sorted({entry[0] for entry in ctx.manifest}), energy
                    )
                finally:
                    for (_, element, name, _, _), value in zip(ctx.manifest, held):
                        _set_param(element, name, value)
            finally:
                sim.beam.set_ref_particle(found_ref)

            # dL/d(initial state) for the coordinates that need it (inputs 2-7 of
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
                    list(param_grads[eidx][offset : offset + size]),
                    dtype=dtype,
                    device=device,
                ).reshape(shape)
                for (eidx, _element, _name, offset, size), (
                    dtype,
                    device,
                    shape,
                ) in zip(ctx.manifest, ctx.param_meta)
            )
            grad_energy = None
            if energy.entrance:
                dtype, device = ctx.energy_meta
                grad_energy = torch.tensor(
                    -energy.entrance_cotangent / ctx.mass_MeV,
                    dtype=dtype,
                    device=device,
                )
            # grads for (sim, manifest) are None; then 6 state grads, the entrance
            # energy grad, then param grads
            return (None, None, *grad_state, grad_energy, *grad_params)


def track_particles(sim, beam, params=None) -> BeamState:
    """Differentiably track a beam through ``sim``'s lattice.

    @param sim an :class:`ImpactX` whose lattice and beam are configured
    @param beam the beam at the lattice entrance, a :class:`BeamState` (see
                :func:`beam_state`) or a tuple of its fields; its kinetic energy, unless
                None, is set in the reference particle of ``sim``, like a parameter
    @param params optional dict ``{(element, element_param): tensor}`` of element
                  parameters to differentiate w.r.t.; element is the element's
                  position in the lattice, where a negative one counts from the end, or
                  its name (see :func:`lattice_param`)
    @return the beam at the lattice exit, a :class:`BeamState`: its coordinates are
            relative to the reference particle at the exit, and its kinetic energy is
            that of the reference particle there, as a 0-d tensor of the dtype and
            device of the entrance energy (a float or None: float64 on the CPU)
    """
    _require_torch()
    _require_adjoint()
    beam = _as_beam_state(beam)
    kin_energy = beam.kin_energy_MeV
    if kin_energy is not None and not isinstance(kin_energy, torch.Tensor):
        kin_energy = torch.tensor(float(kin_energy), dtype=torch.float64)
    if kin_energy is not None and kin_energy.numel() != 1:
        raise ValueError(
            "kin_energy_MeV is the kinetic energy of the reference particle, one "
            f"value, got a tensor of shape {tuple(kin_energy.shape)}"
        )
    _validate_adjoint(sim)
    # Add the cotangent runtime components up front (idempotent), so the beam's
    # SoA schema is fixed before the first forward track. Adding them later (e.g.
    # lazily in backward) would desynchronize the lost-particle container that
    # collect_lost_particles keeps attribute-aligned with the beam.
    _cxx.add_cotangent_components(sim, False)
    manifest, param_tensors = _build_manifest(sim, params)
    return BeamState(
        *_ReversibleTrack.apply(sim, manifest, *beam[:6], kin_energy, *param_tensors)
    )
