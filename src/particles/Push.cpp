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
        int period
    )
    {
        elements::visit([&](auto & element)
        {
            BL_PROFILE("impactx::push_adjoint");
            if constexpr (elements::mixin::has_adjoint_v<decltype(element)>)
            {
                push_all_adjoint(pc, adj, element.gpu(), grad_out, step, period);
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
                return static_cast<int>(E::adjoint_param_names.size());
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
    }
#endif // ImpactX_ADJOINT

} // namespace impactx
