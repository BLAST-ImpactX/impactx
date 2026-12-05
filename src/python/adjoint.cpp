#include "pyImpactX.H"

namespace py = pybind11;

#ifdef ImpactX_ADJOINT

#include "ImpactX.H"
#include "Lattice.H"
#include "particles/AdjointState.H"
#include "particles/Push.H"

#include <cstddef>
#include <optional>
#include <vector>

using namespace impactx;

void init_adjoint (py::module& m)
{
    py::class_<AdjointState>(m, "AdjointState",
        "Runtime-component indices of the per-particle cotangent (adjoint) storage.")
        .def_readonly("with_spin", &AdjointState::with_spin)
        .def_readonly("gx",  &AdjointState::gx)
        .def_readonly("gy",  &AdjointState::gy)
        .def_readonly("gt",  &AdjointState::gt)
        .def_readonly("gpx", &AdjointState::gpx)
        .def_readonly("gpy", &AdjointState::gpy)
        .def_readonly("gpt", &AdjointState::gpt)
        .def_readonly("gsx", &AdjointState::gsx)
        .def_readonly("gsy", &AdjointState::gsy)
        .def_readonly("gsz", &AdjointState::gsz)
    ;

    m.def("add_cotangent_components",
        [](ImpactX & sim, bool with_spin) {
            return add_cotangent_components(
                *sim.amr_data->track_particles.m_particle_container, with_spin);
        },
        py::arg("sim"), py::arg("with_spin") = false,
        "Lazily add the per-particle cotangent runtime components for the backward "
        "pass and return their component indices. Idempotent."
    );

    m.def("validate_adjoint",
        [](ImpactX const & sim) { sim.validate_adjoint(); },
        py::arg("sim"),
        "Check that the simulation can be differentiated: raise a RuntimeError if spin "
        "tracking or a collective effect is active, if the particle boundary condition "
        "is not open, if user hooks are registered (they run only in the forward "
        "pass), if a lattice element neither provides a VJP nor is an identity element "
        "(empty element, marker, beam monitor), or if the transport map of a "
        "LinearMap is not symplectic."
    );

    m.def("track_particles_adjoint",
        [](ImpactX & sim, std::optional<std::vector<int>> const & param_elements) {
            return sim.track_particles_adjoint(param_elements.value_or(std::vector<int>{}));
        },
        py::arg("sim"), py::arg("param_elements") = py::none(),
        // like track_particles: no Python callbacks run in the backward pass, and the
        // returned gradients are converted after the guard has taken the GIL back
        py::call_guard<py::gil_scoped_release>(),
        R"doc(Run the reverse-mode (VJP, adjoint) tracking loop.

Before the call, add the cotangent components to the beam with
``add_cotangent_components(sim)`` and set them, per particle, to the gradient of the
loss w.r.t. the final beam state: the components named in
``adjoint_cotangent_names`` (``adj_g_x``, ``adj_g_y``, ``adj_g_t``, ``adj_g_px``,
``adj_g_py``, ``adj_g_pt``).

The call walks the lattice and the reference particle backward with the inverse maps,
without a tape. On return, the beam and its reference particle hold the recovered
initial state (the state before the forward tracking), and the cotangent components
hold the gradient w.r.t. it.

:param sim: the simulation, holding the beam after the forward tracking
:param param_elements: lattice positions (0-based) whose parameter gradients are
    needed. ``None`` (the default) computes none, which is cheapest: the elements then
    only propagate the cotangents. For all: ``range(len(sim.lattice))``. An element at
    several lattice positions counts at all of them.
:return: one list per lattice position, in forward order: the gradients of the
    element's parameters (``adjoint_param_names``; a matrix parameter has
    ``adjoint_param_sizes`` values, in row-major order), zeros where not requested,
    empty for elements without parameters. An element at several lattice positions
    reports its summed gradient at each.

MPI: a collective call, every rank calls it. The parameter gradients are summed over
all ranks; the cotangents are those of each rank's own particles.

:raises RuntimeError: if the simulation cannot be differentiated (see
    ``validate_adjoint``), or if the cotangent components are missing
:raises IndexError: for a position outside the lattice

The beam is unchanged when the call raises.)doc"
    );

    // names of the phase-space cotangent runtime components, in (x,y,t,px,py,pt) order
    py::tuple cotangent_names(adjoint_detail::adjoint_ps_comp_names.size());
    for (std::size_t i = 0; i < adjoint_detail::adjoint_ps_comp_names.size(); ++i) {
        cotangent_names[i] = py::str(adjoint_detail::adjoint_ps_comp_names[i]);
    }
    m.attr("adjoint_cotangent_names") = cotangent_names;
}

#else // !ImpactX_ADJOINT

void init_adjoint (py::module& /*m*/) {}

#endif // ImpactX_ADJOINT
