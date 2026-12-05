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
#include "elements/mixin/gpuelement.H"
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
#include <type_traits>
#endif
#include <variant>


namespace impactx
{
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
        bool param_grads
    )
    {
        elements::visit([&](auto & element)
        {
            BL_PROFILE("impactx::push_adjoint");
            if constexpr (elements::mixin::has_adjoint_v<decltype(element)>)
            {
                push_all_adjoint(pc, adj, element.gpu(), grad_out, step, period,
                                 param_grads);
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

    bool is_adjoint_identity (elements::ElementHandle const & element_variant)
    {
        return elements::get_if<elements::Empty>(element_variant) != nullptr ||
               elements::get_if<elements::Marker>(element_variant) != nullptr ||
               elements::get_if<elements::diagnostics::BeamMonitor>(element_variant) != nullptr;
    }

    void validate_adjoint_lattice (Lattice const & lattice)
    {
        std::string unsupported;
        for (std::size_t i = 0; i < lattice.size(); ++i)
        {
            auto const & element_variant = lattice[i];
            if (!has_adjoint(element_variant) && !is_adjoint_identity(element_variant))
            {
                unsupported += "\n  element " + std::to_string(i) + ": "
                               + elements::type(element_variant);
                if (elements::has_name(element_variant)) {
                    unsupported += " '" + elements::name(element_variant) + "'";
                }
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
                not_covered += "\n  element " + std::to_string(i) + ": "
                               + elements::type(lattice[i]);
                if (elements::has_name(lattice[i])) {
                    not_covered += " '" + elements::name(lattice[i]) + "'";
                }
                not_covered += ": needs " + requirement;
            }
        }
        if (!not_covered.empty())
        {
            throw std::runtime_error(
                "Differentiable tracking: the VJP of the following lattice elements does "
                "not cover their settings:" + not_covered);
        }

        // the backward pass inverts each element with reverse(), which for a LinearMap
        // needs a symplectic transport map: check before the pass changes any state
        std::string not_symplectic;
        for (std::size_t i = 0; i < lattice.size(); ++i)
        {
            auto const * linear_map = elements::get_if<elements::LinearMap>(lattice[i]);
            if (linear_map != nullptr && !linear_map->symplectic())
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
