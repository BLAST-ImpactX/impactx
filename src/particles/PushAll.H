/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_PUSH_ALL_H
#define IMPACTX_PUSH_ALL_H

#include "particles/ImpactXParticleContainer.H"
#include "particles/LossFlag.H"
#include "elements/helper/Pusher.H"

#include <type_traits>

#include <AMReX_BLProfiler.H>
#include <AMReX_GpuControl.H>


namespace impactx::elements::mixin
{
    // defined in elements/mixin/beamoptic.H, which includes this header
    template<typename T_Element>
    struct ParticlePush;

    template<typename T_Pusher>
    bool can_lose_particles (T_Pusher const & pusher, bool spin);
}

namespace impactx
{
    /** Push all particles on every tile of every refinement level.
     *
     * @param[in,out] pc particle container to push
     * @param[in] element a prepared pusher, or an element that has none
     * @param[in] ref_part the reference particle, already advanced for this slice
     * @param[in] spin whether to perform spin tracking
     * @param[in] omp_parallel allow threading via OpenMP for the particle iterator loop
     * @return true if a particle was lost (always false for elements without a pusher)
     */
    template<typename T_Element>
    bool push_tiles (
        ImpactXParticleContainer & pc,
        T_Element const & element,
        RefPart & ref_part,
        bool spin,
        [[maybe_unused]] bool omp_parallel
    )
    {
        constexpr bool has_push =
            std::is_base_of_v<elements::mixin::ParticlePush<T_Element>, T_Element>;

        bool any_lost = false;
#ifdef AMREX_USE_GPU
        LossFlag const gpu_loss = pc.loss_record().start();
#endif

        int const nLevel = pc.finestLevel();
        for (int lev = 0; lev <= nLevel; ++lev)
        {
            // loop over all particle boxes
            using ParIt = ImpactXParticleContainer::iterator;
#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion() && omp_parallel) reduction(||:any_lost)
#endif
            for (ParIt pti(pc, lev); pti.isValid(); ++pti) {
                // push beam particles relative to reference particle
                //
                // Reach the tile push directly: `element` here is already prepared, and
                // going through the element's own call operator would prepare it again on
                // every tile (@see elements::mixin::BeamOptic). Elements whose push is an
                // opaque callback (Programmable) have no such base and are called plainly.
                if constexpr (has_push)
                {
#ifdef AMREX_USE_GPU
                    LossFlag const loss = gpu_loss;
#else
                    int tile_lost = 0;
                    LossFlag const loss{&tile_lost};
#endif
                    static_cast<elements::mixin::ParticlePush<T_Element> const &>(element)(
                        pti, ref_part, spin, loss);
#ifndef AMREX_USE_GPU
                    any_lost = any_lost || (tile_lost != 0);
#endif
                }
                else
                {
                    element(pti, ref_part, spin);
                }
            } // end loop over all particle boxes
        } // end mesh-refinement level loop

#ifdef AMREX_USE_GPU
        // the end of the particle iterator loop synchronized the device
        any_lost = pc.loss_record().any_lost();
#endif
        return any_lost;
    }

    /** Push all particles in a particle container.
     *
     * This element pushes first the reference particle, then all other particles.
     * All particles are pushed independently with the same logic.
     * Particles are relative to the reference particle.
     *
     * If the push loses particles, this records it on the particle container,
     * @see ImpactXParticleContainer::may_have_lost_particles.
     *
     * @param[in,out] pc particle container to push
     * @param[in,out] element the beamline element
     * @param[in] step global step for diagnostics
     * @param[in] period for periodic lattices, this is the current period (turn or cycle)
     * @param[in] omp_parallel allow threading via OpenMP for the particle iterator loop (note: if OMP backend is active)
     */
    template<typename T_Element>
    void push_all (
        ImpactXParticleContainer & pc,
        T_Element & element,
        [[maybe_unused]] int step,
        [[maybe_unused]] int period,
        [[maybe_unused]] bool omp_parallel = true
    )
    {
        // performance profiling per element
        std::string const profile_name = "impactx::push::" + std::string(T_Element::type);
        BL_PROFILE(profile_name);

        // is spin tracking enabled?
        bool spin = false;
        amrex::ParmParse pp_algo("algo");
        pp_algo.query("spin", spin);

        // preparing to access reference particle data: RefPart
        RefPart & ref_part = pc.GetRefParticle();

        // push reference particle in global coordinates
        {
            BL_PROFILE("impactx::push::RefPart");
            element(ref_part);
        }

        // Prepare the pusher exactly once for this element slice, after the
        // reference particle has been advanced and before any tile is launched. The
        // pusher is then copied into each tile's launch closure.
        //
        // Elements whose push is an opaque user callback (Programmable) have nothing to
        // prepare and keep using the element itself.
        if constexpr (elements::has_particle_pusher_v<T_Element>)
        {
            // the profiler covers the preparation only, so that the push keeps being
            // reported per element
            auto const pusher = [&] {
                BL_PROFILE("impactx::prepare");
                return elements::make_particle_pusher(element, ref_part);
            }();
            if (push_tiles(pc, pusher, ref_part, spin, omp_parallel)) {
                pc.set_may_have_lost_particles(true);
            }
        }
        else
        {
            push_tiles(pc, element, ref_part, spin, omp_parallel);

            // an opaque push, e.g. a user callback, can mark any particle lost
            pc.set_may_have_lost_particles(true);
        }
    }

} // namespace impactx

/** Suppress implicit instantiation of push_all<T> — use in element headers. */
#define IMPACTX_PUSH_EXTERN_TEMPLATE(ElementType) \
    extern template void impactx::push_all<ElementType>( \
        impactx::ImpactXParticleContainer &, \
        ElementType &, \
        int, int, bool);

/** Explicit instantiation of push_all<T> — use in element .cpp files. */
#define IMPACTX_PUSH_INSTANTIATE(ElementType) \
    template void impactx::push_all<ElementType>( \
        impactx::ImpactXParticleContainer &, \
        ElementType &, \
        int, int, bool);

#endif // IMPACTX_PUSH_ALL_H
