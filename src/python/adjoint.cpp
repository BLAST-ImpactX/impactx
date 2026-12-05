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

    m.def("validate_adjoint_lattice",
        [](ImpactX & sim) { validate_adjoint_lattice(*sim.m_lattice); },
        py::arg("sim"),
        "Raise a RuntimeError listing every lattice element that neither provides a "
        "VJP (adjoint) nor is an identity element (empty element, marker, beam monitor)."
    );

    m.def("track_particles_adjoint",
        [](ImpactX & sim, AdjointState const & adj,
           std::optional<std::vector<int>> const & param_elements) {
            return sim.track_particles_adjoint(adj, param_elements);
        },
        py::arg("sim"), py::arg("adj"), py::arg("param_elements") = py::none(),
        // like track_particles: no Python callbacks run in the backward pass, and the
        // returned gradients are converted after the guard has taken the GIL back
        py::call_guard<py::gil_scoped_release>(),
        "Run the reverse-mode (VJP) tracking loop. The cotangent components must be "
        "seeded with the gradient w.r.t. the final beam state; on return they hold "
        "the gradient w.r.t. the initial beam state. Returns the per-element "
        "parameter gradients (forward lattice order; reduced over MPI ranks): of "
        "all elements, or of the lattice positions in param_elements only (the other "
        "elements report zeros and skip the parameter-gradient reduction). An "
        "element at several lattice positions reports its summed gradient at each."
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
