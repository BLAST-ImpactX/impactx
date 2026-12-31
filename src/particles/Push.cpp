/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "Push.H"
#include "elements/mixin/beamoptic.H"
#include "elements/mixin/gpuelement.H"
#include "elements/mixin/traits.H"

#include <AMReX_BLProfiler.H>

#include <type_traits>
#include <variant>


namespace impactx
{
namespace
{
    /** Can the own particle-container push of an element mark particles lost?
     *
     * Most elements push particles through @see push_all, which records on the container
     * whether a push can have marked particles lost: per slice, from the push signature
     * and the aperture of the element, @see elements::mixin::can_lose_particles.
     *
     * This covers the other elements, which push the particle container themselves, e.g.
     * through the Python callback of @see elements::Programmable. They count as able to
     * mark particles lost, unless they declare @see elements::mixin::NoParticleLoss.
     *
     * @tparam T_Element the element type, as the lattice holds it
     * @return true if the push of the element can mark particles lost without recording it
     */
    template<typename T_Element>
    constexpr bool own_push_can_lose_particles ()
    {
        using element_type = std::decay_t<T_Element>;

        constexpr bool no_loss = elements::mixin::has_no_particle_loss_v<element_type>;

        if constexpr (elements::is_element_envelope_v<element_type>)
        {
            using gpu_type = typename element_type::gpu_type;
            if constexpr (std::is_base_of_v<elements::mixin::BeamOptic<gpu_type>, gpu_type>)
            {
                static_assert(!no_loss,
                    "NoParticleLoss is for elements with their own particle-container push. "
                    "Elements that push through push_all are checked from their push.");
                return false;
            }
        }

        return !no_loss;
    }
} // namespace

    void push (
        ImpactXParticleContainer & pc,
        elements::ElementHandle & element_variant,
        int step,
        int period
    )
    {
        // here we just access the element by its respective type
        elements::visit([&pc, step, period](auto&& element)
        {
            BL_PROFILE("impactx::push");

            // push reference particle & all particles
            element(pc, step, period);

            if constexpr (own_push_can_lose_particles<decltype(element)>()) {
                pc.set_may_have_lost_particles(true);
            }
        }, element_variant);
    }

    void push (
        RefPart & ref,
        elements::ElementHandle & element_variant
    )
    {
        // here we just access the element by its respective type
        elements::visit([&ref](auto&& element)
        {
            // push reference particle in global coordinates
            BL_PROFILE("impactx::push::RefPart");
            element(ref);
        }, element_variant);
    }

} // namespace impactx
