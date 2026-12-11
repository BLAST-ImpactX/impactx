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
#ifdef ImpactX_ADJOINT
#include "Lattice.H"
#include "elements/helper/Accessors.H"
#include "elements/mixin/adjoint.H"
#include "particles/PushAdjoint.H"
#endif

#include <AMReX_BLProfiler.H>

#ifdef ImpactX_ADJOINT
#include <cstddef>
#include <stdexcept>
#include <string>
#endif
#include <type_traits>
#include <variant>
#include <vector>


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

#ifdef ImpactX_ADJOINT
    void push_adjoint (
        ImpactXParticleContainer & pc,
        AdjointState const & adj,
        elements::ElementHandle & element_variant,
        amrex::ParticleReal * grad_out,
        int step,
        int period,
        bool param_grads,
        EnergyCotangent const * energy
    )
    {
        elements::visit([&](auto & element)
        {
            BL_PROFILE("impactx::push_adjoint");
            if constexpr (elements::mixin::has_adjoint_v<decltype(element)>)
            {
                push_all_adjoint(pc, adj, element.gpu(), grad_out, step, period,
                                 param_grads, energy);
            }
            else
            {
                throw std::runtime_error(
                    "push_adjoint: this lattice element does not provide a VJP (adjoint).");
            }
        }, element_variant);
    }

    bool has_adjoint (elements::ElementHandle const & element_variant)
    {
        return elements::visit([](auto const & element) -> bool
        {
            return elements::mixin::has_adjoint_v<decltype(element)>;
        }, element_variant);
    }

    int n_adjoint_params (elements::ElementHandle const & element_variant)
    {
        return elements::visit([](auto const & element) -> int
        {
            using E = std::decay_t<decltype(element)>;
            if constexpr (elements::mixin::has_adjoint_v<E>)
            {
                return elements::mixin::adjoint_param_count_v<E>;
            }
            else
            {
                return 0;
            }
        }, element_variant);
    }

    std::vector<int> reference_energy_params (elements::ElementHandle const & element_variant)
    {
        return elements::visit([](auto const & element) -> std::vector<int>
        {
            using E = std::decay_t<decltype(element)>;
            std::vector<int> slots;
            if constexpr (elements::mixin::has_adjoint_v<E>)
            {
                using GPU = std::decay_t<decltype(element.gpu())>;
                using ChangesEnergy = elements::mixin::AdjointChangesEnergy<GPU>;
                for (int p = 0; p < elements::mixin::adjoint_param_count_v<E>; ++p)
                {
                    if (ChangesEnergy::value && ChangesEnergy::depends_on(p)) {
                        slots.push_back(p);
                    }
                }
            }
            return slots;
        }, element_variant);
    }

    bool is_adjoint_identity (elements::ElementHandle const & element_variant)
    {
        return elements::get_if<elements::Empty>(element_variant) != nullptr ||
               elements::get_if<elements::Marker>(element_variant) != nullptr ||
               elements::get_if<elements::diagnostics::BeamMonitor>(element_variant) != nullptr;
    }

    void validate_adjoint_lattice (Lattice const & lattice)
    {
        // a line of an error message: the position, type and name of an element
        auto describe = [&lattice] (std::size_t i)
        {
            std::string line = "\n  element " + std::to_string(i) + ": "
                               + elements::type(lattice[i]);
            if (elements::has_name(lattice[i])) {
                line += " '" + elements::name(lattice[i]) + "'";
            }
            return line;
        };

        std::string unsupported;
        for (std::size_t i = 0; i < lattice.size(); ++i)
        {
            auto const & element_variant = lattice[i];
            if (!has_adjoint(element_variant) && !is_adjoint_identity(element_variant))
            {
                unsupported += describe(i);
            }
        }

        if (!unsupported.empty())
        {
            throw std::runtime_error(
                "Differentiable tracking: the following lattice elements do not provide "
                "a VJP (adjoint) and are not identity elements:" + unsupported);
        }

        // elements whose VJP covers only some of their settings, e.g. models
        std::string not_covered;
        for (std::size_t i = 0; i < lattice.size(); ++i)
        {
            std::string const requirement = elements::visit(
                [](auto const & element) -> std::string
                {
                    using E = std::decay_t<decltype(element)>;
                    if constexpr (requires { element.adjoint_supported(); }) {
                        if (!element.adjoint_supported()) {
                            return E::adjoint_requirement;
                        }
                    }
                    return {};
                },
                lattice[i]);
            if (!requirement.empty())
            {
                not_covered += describe(i) + ": needs " + requirement;
            }
        }
        if (!not_covered.empty())
        {
            throw std::runtime_error(
                "Differentiable tracking: the VJP of the following lattice elements does "
                "not cover their settings:" + not_covered);
        }

        // the VJPs do not cover element misalignment (dx, dy, rotation) yet
        std::string misaligned;
        for (std::size_t i = 0; i < lattice.size(); ++i)
        {
            bool const is_misaligned = elements::visit(
                [](auto const & element)
                {
                    if constexpr (elements::mixin::has_alignment_v<decltype(element)>) {
                        return element.misaligned();
                    } else {
                        return false;
                    }
                },
                lattice[i]);
            if (is_misaligned)
            {
                misaligned += describe(i);
            }
        }
        if (!misaligned.empty())
        {
            throw std::runtime_error(
                "Differentiable tracking: the VJP of the following lattice elements does "
                "not cover their misalignment (dx, dy, rotation) yet:" + misaligned);
        }

        // the backward pass inverts each element with reverse(), which for a LinearMap
        // needs a symplectic transport map: check before the pass changes any state.
        // It also reverses the inverse map (back to the map, exactly: the symplectic
        // inverse only permutes and negates entries), whose check rounds differently.
        std::string not_symplectic;
        for (std::size_t i = 0; i < lattice.size(); ++i)
        {
            auto const * linear_map = elements::get_if<elements::LinearMap>(lattice[i]);
            if (linear_map == nullptr) { continue; }
            bool invertible = linear_map->symplectic();
            if (invertible)
            {
                elements::LinearMapGPU inverse = linear_map->gpu();
                inverse.reverse();
                invertible = inverse.symplectic();
            }
            if (!invertible)
            {
                not_symplectic += "\n  element " + std::to_string(i);
                if (elements::has_name(lattice[i])) {
                    not_symplectic += " '" + elements::name(lattice[i]) + "'";
                }
            }
        }
        if (!not_symplectic.empty())
        {
            throw std::runtime_error(
                "Differentiable tracking: the transport map of the following LinearMap "
                "elements is not symplectic, so the backward pass cannot invert them:"
                + not_symplectic);
        }
    }
#endif // ImpactX_ADJOINT

} // namespace impactx
