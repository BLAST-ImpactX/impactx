/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "pyImpactX.H"

namespace py = pybind11;

#ifdef ImpactX_ADJOINT

#include "ImpactX.H"
#include "Lattice.H"
#include "elements/All.H"
#include "elements/helper/Handle.H"
#include "elements/mixin/adjoint.H"
#include "particles/AdjointState.H"
#include "particles/Push.H"

#include <AMReX_REAL.H>

#include <pybind11/numpy.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

using namespace impactx;

namespace
{
    //! beam particle container of a simulation
    ImpactXParticleContainer & beam_pc (ImpactX & sim)
    {
        return *sim.amr_data->track_particles.m_particle_container;
    }

    //! total local particle count across levels/tiles (consistent iteration order)
    std::size_t beam_count (ImpactXParticleContainer & pc)
    {
        std::size_t n = 0;
        for (int lev = 0; lev <= pc.finestLevel(); ++lev) {
            for (ImpactXParticleContainer::iterator pti(pc, lev); pti.isValid(); ++pti) {
                n += static_cast<std::size_t>(pti.numParticles());
            }
        }
        return n;
    }

    //! gather one real component (compile-time or runtime) into a flat host buffer
    void gather_comp (ImpactXParticleContainer & pc, int comp, amrex::ParticleReal * out)
    {
        std::size_t off = 0;
        for (int lev = 0; lev <= pc.finestLevel(); ++lev) {
            for (ImpactXParticleContainer::iterator pti(pc, lev); pti.isValid(); ++pti) {
                int const np = pti.numParticles();
                auto const * AMREX_RESTRICT p = pti.GetStructOfArrays().GetRealData(comp).dataPtr();
                for (int i = 0; i < np; ++i) { out[off + i] = p[i]; }
                off += static_cast<std::size_t>(np);
            }
        }
    }

    //! scatter a flat host buffer into one real component (compile-time or runtime)
    void scatter_comp (ImpactXParticleContainer & pc, int comp, amrex::ParticleReal const * in)
    {
        std::size_t off = 0;
        for (int lev = 0; lev <= pc.finestLevel(); ++lev) {
            for (ImpactXParticleContainer::iterator pti(pc, lev); pti.isValid(); ++pti) {
                int const np = pti.numParticles();
                auto * AMREX_RESTRICT p = pti.GetStructOfArrays().GetRealData(comp).dataPtr();
                for (int i = 0; i < np; ++i) { p[i] = in[off + i]; }
                off += static_cast<std::size_t>(np);
            }
        }
    }

    using RealArray = py::array_t<amrex::ParticleReal>;
    using InRealArray = py::array_t<amrex::ParticleReal, py::array::c_style | py::array::forcecast>;

    py::tuple gather_comps (ImpactXParticleContainer & pc, std::array<int, 6> const & comps)
    {
        std::size_t const n = beam_count(pc);
        py::tuple out(6);
        for (int c = 0; c < 6; ++c) {
            RealArray arr(static_cast<py::ssize_t>(n));
            gather_comp(pc, comps[c], arr.mutable_data());
            out[c] = arr;
        }
        return out;
    }

    //! reject a differentiable-parameter ordinal outside the element's table
    template <typename T_Element>
    void check_ordinal (int ordinal)
    {
        int const n = static_cast<int>(T_Element::adjoint_param_names.size());
        if (ordinal < 0 || ordinal >= n) {
            throw std::out_of_range(
                "differentiable parameter ordinal " + std::to_string(ordinal)
                + " out of range [0, " + std::to_string(n) + ")");
        }
    }

    std::array<int, 6> const ps_comps =
        {RealSoA::x, RealSoA::y, RealSoA::t, RealSoA::px, RealSoA::py, RealSoA::pt};
} // namespace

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
        "VJP (adjoint) nor is an identity element (marker, beam monitor)."
    );

    m.def("track_particles_adjoint",
        [](ImpactX & sim, AdjointState const & adj) {
            return sim.track_particles_adjoint(adj);
        },
        py::arg("sim"), py::arg("adj"),
        "Run the reverse-mode (VJP) tracking loop. The cotangent components must be "
        "seeded with the gradient w.r.t. the final beam state; on return they hold "
        "the gradient w.r.t. the initial beam state. Returns the per-element "
        "parameter gradients (forward lattice order; reduced over MPI ranks). An "
        "element at several lattice positions reports its summed gradient at each."
    );

    m.def("set_lattice_param",
        [](ImpactX & sim, std::size_t element_index, int ordinal, amrex::ParticleReal value) {
            elements::visit([&](auto & element) {
                using E = std::decay_t<decltype(element)>;
                if constexpr (elements::mixin::has_adjoint_v<E>) {
                    check_ordinal<E>(ordinal);
                    element.set_adjoint_param(ordinal, value);
                } else {
                    throw std::runtime_error(
                        "set_lattice_param: lattice element " + std::to_string(element_index)
                        + " does not provide a VJP (adjoint).");
                }
            }, sim.m_lattice->at(element_index));
        },
        py::arg("sim"), py::arg("element_index"), py::arg("ordinal"), py::arg("value"),
        "Set the ordinal-th differentiable float parameter of a lattice element "
        "in place (so the next forward track uses it)."
    );

    m.def("get_lattice_param",
        [](ImpactX & sim, std::size_t element_index, int ordinal) -> amrex::ParticleReal {
            return elements::visit([&](auto const & element) -> amrex::ParticleReal {
                using E = std::decay_t<decltype(element)>;
                if constexpr (elements::mixin::has_adjoint_v<E>) {
                    check_ordinal<E>(ordinal);
                    return element.get_adjoint_param(ordinal);
                } else {
                    throw std::runtime_error(
                        "get_lattice_param: lattice element " + std::to_string(element_index)
                        + " does not provide a VJP (adjoint).");
                }
            }, sim.m_lattice->at(element_index));
        },
        py::arg("sim"), py::arg("element_index"), py::arg("ordinal"),
        "Get the ordinal-th differentiable float parameter of a lattice element."
    );

    m.def("get_beam_state",
        [](ImpactX & sim) { return gather_comps(beam_pc(sim), ps_comps); },
        py::arg("sim"),
        "Return (x,y,t,px,py,pt) as flat numpy arrays in the beam's tile-iteration order."
    );

    m.def("set_beam_state",
        [](ImpactX & sim, InRealArray x, InRealArray y, InRealArray t,
           InRealArray px, InRealArray py, InRealArray pt) {
            auto & pc = beam_pc(sim);
            scatter_comp(pc, RealSoA::x,  x.data());
            scatter_comp(pc, RealSoA::y,  y.data());
            scatter_comp(pc, RealSoA::t,  t.data());
            scatter_comp(pc, RealSoA::px, px.data());
            scatter_comp(pc, RealSoA::py, py.data());
            scatter_comp(pc, RealSoA::pt, pt.data());
        },
        py::arg("sim"), py::arg("x"), py::arg("y"), py::arg("t"),
        py::arg("px"), py::arg("py"), py::arg("pt"),
        "Write (x,y,t,px,py,pt) flat arrays into the beam (same order as get_beam_state)."
    );

    m.def("seed_cotangents",
        [](ImpactX & sim, AdjointState const & adj, InRealArray gx, InRealArray gy,
           InRealArray gt, InRealArray gpx, InRealArray gpy, InRealArray gpt) {
            auto & pc = beam_pc(sim);
            scatter_comp(pc, adj.gx,  gx.data());
            scatter_comp(pc, adj.gy,  gy.data());
            scatter_comp(pc, adj.gt,  gt.data());
            scatter_comp(pc, adj.gpx, gpx.data());
            scatter_comp(pc, adj.gpy, gpy.data());
            scatter_comp(pc, adj.gpt, gpt.data());
        },
        py::arg("sim"), py::arg("adj"), py::arg("gx"), py::arg("gy"), py::arg("gt"),
        py::arg("gpx"), py::arg("gpy"), py::arg("gpt"),
        "Seed the cotangent components with the gradient w.r.t. the final beam state."
    );

    m.def("read_cotangents",
        [](ImpactX & sim, AdjointState const & adj) {
            std::array<int, 6> const comps =
                {adj.gx, adj.gy, adj.gt, adj.gpx, adj.gpy, adj.gpt};
            return gather_comps(beam_pc(sim), comps);
        },
        py::arg("sim"), py::arg("adj"),
        "Read the cotangent components (gradient w.r.t. the current beam state)."
    );

    m.def("lattice_element_ids",
        [](ImpactX & sim) {
            std::vector<std::uintptr_t> ids;
            ids.reserve(sim.m_lattice->size());
            for (auto const & ev : *sim.m_lattice) {
                ids.push_back(reinterpret_cast<std::uintptr_t>(elements::address(ev)));
            }
            return ids;
        },
        py::arg("sim"),
        "Per lattice position (forward order), an id of the physical element there. "
        "Positions that share one element have equal ids."
    );

    m.def("lattice_adjoint_param_names",
        [](ImpactX & sim) {
            std::vector<std::vector<std::string>> out;
            out.reserve(sim.m_lattice->size());
            for (auto const & ev : *sim.m_lattice) {
                out.push_back(elements::visit([](auto const & element) -> std::vector<std::string> {
                    using E = std::decay_t<decltype(element)>;
                    std::vector<std::string> names;
                    if constexpr (elements::mixin::has_adjoint_v<E>) {
                        for (auto const * n : E::adjoint_param_names) {
                            names.emplace_back(n);
                        }
                    }
                    return names;
                }, ev));
            }
            return out;
        },
        py::arg("sim"),
        "Per lattice element (forward order), the names of its differentiable float "
        "parameters in grad order; an empty list marks an element without a VJP."
    );
}

#else // !ImpactX_ADJOINT

void init_adjoint (py::module& /*m*/) {}

#endif // ImpactX_ADJOINT
