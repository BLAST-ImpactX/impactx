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
    std::vector<std::vector<amrex::ParticleReal>>
    ImpactX::track_particles_adjoint (AdjointState const & adj)
    {
        BL_PROFILE("ImpactX::track_particles_adjoint");

        auto & pc = *amr_data->track_particles.m_particle_container;
        Lattice & lattice = *m_lattice;

        // spin VJP is a later phase; require it off for now
        amrex::ParmParse const pp_algo("algo");
        bool spin = false;
        pp_algo.query("spin", spin);
        if (spin) {
            throw std::runtime_error(
                "track_particles_adjoint: spin tracking VJP is not yet implemented.");
        }

        // Collective effects (space charge, CSR, ISR) have no adjoint yet. The forward
        // pass would have applied them, so ignoring them here would return gradients of
        // a different model than the one that was tracked.
        bool csr = false;
        pp_algo.query("csr", csr);
        bool isr = false;
        pp_algo.query("isr", isr);
        if (get_space_charge_algo() != SpaceChargeAlgo::False || csr || isr) {
            throw std::runtime_error(
                "track_particles_adjoint: collective effects (space charge, CSR, ISR) "
                "do not yet provide a VJP (adjoint).");
        }

        // Fail before the backward pass modifies any state: an element without a VJP
        // would otherwise leave the beam and reference particle partially reversed.
        validate_adjoint_lattice(lattice);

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

        // no collective effects are active (checked above), so this is never called
        auto collective_kicks_adjoint = [] (
            [[maybe_unused]] elements::ElementHandle & element_variant,
            [[maybe_unused]] amrex::ParticleReal slice_ds)
        {
        };

        // Per-slice element VJP. The shared driver traverses the lattice (and the
        // reference particle) backward and inverts each element's map in place, so the
        // element arrives here reversed (-ds). The fused adjoint kernel expects a
        // forward element -- it inverse-pushes the primal and evaluates the forward
        // Jacobian J^T itself -- so we flip the element back to forward around the
        // kernel, then restore the reversed state for the driver's end-of-element
        // restore. push_adjoint accumulates += into the element's gradients.
        // No taped state: the primal is recovered in place by the inverse maps.
        auto element_push_adjoint = [&] (
            elements::ElementHandle & element_variant,
            int step,
            int period)
        {
            // identity elements (markers, beam monitors) need no VJP; every other
            // element was checked by validate_adjoint_lattice to provide one
            if (is_adjoint_identity(element_variant)) { return; }

            auto & grad = grads_by_element.at(elements::address(element_variant));

            elements::reverse(element_variant);  // -> forward (+ds)
            push_adjoint(pc, adj, element_variant, grad.data(), step, period);
            elements::reverse(element_variant);  // -> reversed (-ds)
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
