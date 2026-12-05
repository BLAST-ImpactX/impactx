/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "ImpactX.H"

#ifdef ImpactX_ADJOINT

#include "initialization/Algorithms.H"
#include "particles/AdjointState.H"
#include "particles/ImpactXParticleContainer.H"
#include "particles/ParticleBoundary.H"
#include "particles/Push.H"
#include "tracking/common.H"

#include <AMReX_BLProfiler.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_REAL.H>

#include <cstddef>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>


namespace impactx
{
    void
    ImpactX::validate_adjoint () const
    {
        // spin VJP is a later phase; require it off for now
        amrex::ParmParse const pp_algo("algo");
        bool spin = false;
        pp_algo.query("spin", spin);
        if (spin) {
            throw std::runtime_error(
                "Differentiable tracking: spin tracking does not yet provide a VJP.");
        }

        // Collective effects (space charge, CSR, ISR, short-range wakefields) have no
        // adjoint yet. The forward pass would apply them, so ignoring them in the
        // backward pass would return gradients of a different model than the one that
        // was tracked. Same set as in track_particles.
        bool csr = false;
        pp_algo.query("csr", csr);
        bool isr = false;
        pp_algo.query("isr", isr);
        bool short_range_wakefields = false;
        pp_algo.query("short_range_wakefields", short_range_wakefields);
        if (get_space_charge_algo() != SpaceChargeAlgo::False || csr || isr ||
            short_range_wakefields)
        {
            throw std::runtime_error(
                "Differentiable tracking: collective effects (space charge, CSR, ISR, "
                "short-range wakefields) do not yet provide a VJP (adjoint).");
        }

        // The forward pass applies particle boundary conditions after every slice; the
        // backward pass does not invert them.
        if (particles::get_particle_boundary_condition() != particles::ParticleBC::open) {
            throw std::runtime_error(
                "Differentiable tracking: particle boundary conditions other than open "
                "(periodic, reflecting, absorbing) are not supported (algo.particle_bc).");
        }

        // User hooks run in the forward pass only: a hook that changes the beam or the
        // lattice would make the backward pass differentiate another model.
        if (!m_hook.empty()) {
            std::string names;
            for (auto const & hook : m_hook) {
                names += (names.empty() ? "" : ", ") + hook.first;
            }
            throw std::runtime_error(
                "Differentiable tracking: user hooks run only in the forward pass, "
                "remove them (" + names + ").");
        }

        validate_adjoint_lattice(*m_lattice);
    }

    std::vector<std::vector<amrex::ParticleReal>>
    ImpactX::track_particles_adjoint (std::vector<int> const & param_elements)
    {
        BL_PROFILE("ImpactX::track_particles_adjoint");

        auto & pc = *amr_data->track_particles.m_particle_container;
        Lattice & lattice = *m_lattice;

        // Fail before the backward pass modifies any state: an element without a VJP,
        // for example, would otherwise leave the beam and reference particle partially
        // reversed.
        validate_adjoint();

        // the cotangents the caller seeded with dL/d(final state)
        for (auto const & name : adjoint_detail::adjoint_ps_comp_names) {
            if (!pc.HasRealComp(name)) {
                throw std::runtime_error(
                    "track_particles_adjoint: the beam has no cotangent component "
                    + std::string(name) + ". Add the cotangent components with "
                    "add_cotangent_components and set them to the loss gradient w.r.t. "
                    "the final beam state first.");
            }
        }
        AdjointState const adj = add_cotangent_components(pc, false);  // their indices

        // Parameter-gradient accumulators, one per physical element. The same element
        // can occupy several lattice positions (shared handles), and its parameters
        // then act at every one of them: the gradient w.r.t. such a parameter is the
        // sum over all its occurrences, periods and slices.
        std::unordered_map<void const *, std::vector<amrex::ParticleReal>> grads_by_element;
        for (auto const & element_variant : lattice)
        {
            grads_by_element.try_emplace(
                elements::address(element_variant),
                static_cast<std::size_t>(n_adjoint_params(element_variant)),
                amrex::ParticleReal(0));
        }

        // The elements whose parameter gradients are needed: the others only propagate
        // the state cotangents, without the per-slice reduction. A requested element
        // counts at all its lattice positions.
        std::unordered_set<void const *> wanted;
        for (int const i : param_elements) {
            if (i < 0 || i >= static_cast<int>(lattice.size())) {
                throw std::out_of_range(
                    "track_particles_adjoint: param_elements has the position "
                    + std::to_string(i) + ", the lattice has "
                    + std::to_string(lattice.size()) + " elements");
            }
            wanted.insert(elements::address(lattice[static_cast<std::size_t>(i)]));
        }

        // no collective effects are active (checked above), so this is never called
        auto collective_kicks_adjoint = [] (
            [[maybe_unused]] elements::ElementHandle & element_variant,
            [[maybe_unused]] amrex::ParticleReal slice_ds)
        {
        };

        // Per-slice back-tracking with gradients. The shared driver traverses the
        // lattice backward and reverses each element in place, exactly as for plain
        // back-tracking, so push_adjoint takes the place of push: it recovers the
        // primal with the reversed element's own push (no taped state) and applies
        // the VJP of the forward element in the same pass. It accumulates += into the
        // element's gradients.
        auto element_push_adjoint = [&] (
            elements::ElementHandle & element_variant,
            int step,
            int period)
        {
            // identity elements (markers, beam monitors) need no VJP; every other
            // element was checked by validate_adjoint_lattice to provide one
            if (is_adjoint_identity(element_variant)) { return; }

            void const * const address = elements::address(element_variant);
            bool const param_grads = wanted.count(address) > 0;
            auto & grad = grads_by_element.at(address);
            push_adjoint(pc, adj, element_variant, grad.data(), step, period, param_grads);
        };

        // lost particles and diagnostics are forward-only book-keeping
        auto slice_diagnostics_adjoint = [] (
            [[maybe_unused]] int step,
            [[maybe_unused]] int period)
        {
        };

        // Walk the lattice backward via the shared driver (periods, elements and
        // slices all in reverse). Hooks fire on the forward pass only, so a no-op
        // hook callback suffices here. The driver reads lattice.periods itself.
        m_tracking_state.m_direction = TrackingDirection::Backward;
        try
        {
            track_lattice(
                lattice,
                pc.GetRefParticle(),
                m_tracking_state,
                false,  // collective_effects
                false,  // strang_split (unused without collective effects)
                [](std::string const &){},
                collective_kicks_adjoint,
                element_push_adjoint,
                slice_diagnostics_adjoint
            );
        }
        catch (...)
        {
            m_tracking_state.m_direction = TrackingDirection::Forward;
            throw;
        }
        m_tracking_state.m_direction = TrackingDirection::Forward;

        // sum the parameter gradients across MPI ranks (state cotangents are
        // per-particle and need no reduction); in lattice order, which all ranks share,
        // and once per physical element
        if (amrex::ParallelDescriptor::NProcs() > 1)
        {
            std::unordered_set<void const *> reduced;
            for (auto const & element_variant : lattice)
            {
                void const * const address = elements::address(element_variant);
                auto & g = grads_by_element.at(address);
                if (!g.empty() && reduced.insert(address).second) {
                    amrex::ParallelDescriptor::ReduceRealSum(g.data(),
                                                             static_cast<int>(g.size()));
                }
            }
        }

        // report per lattice position, in forward order
        std::vector<std::vector<amrex::ParticleReal>> grads;
        grads.reserve(lattice.size());
        for (auto const & element_variant : lattice)
        {
            grads.push_back(grads_by_element.at(elements::address(element_variant)));
        }
        return grads;
    }
} // namespace impactx

#endif // ImpactX_ADJOINT
