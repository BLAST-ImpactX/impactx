/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_INTEGRATORS_ADJOINT_H_
#define IMPACTX_INTEGRATORS_ADJOINT_H_

#include "particles/integrators/Integrators.H"
#include "particles/ReferenceParticle.H"

#include <AMReX_Extension.H>     // for AMREX_RESTRICT
#include <AMReX_REAL.H>          // for ParticleReal
#include <AMReX_SmallMatrix.H>   // for SmallVector

#include <type_traits>


/** The adjoints (vector-Jacobian products) of the integrators in Integrators.H.
 *
 * An integrator composes the maps of a Hamiltonian splitting, map_n o ... o map_1. Its
 * adjoint applies the VJPs of these maps in reverse order, each at the input of its map:
 * J^T g = J_1^T (... (J_n^T g)). The adjoint walks backward from the output of the
 * integration and recovers the input of each map with the inverse of the map, the map
 * with the step size -tau: the maps are exact flows of the parts of the Hamiltonian.
 * Every step of these integrators is palindromic, so this applies the maps of the
 * reversed integration (Thick::reverse() negates the step size), with the same step
 * sizes. No intermediate state is stored.
 *
 * An element that pushes with an integrator provides, next to each of its maps
 * mapK (K = 1, 2), the VJP of the map at its input:
 *
 * @code
 * template<typename T_Real>
 * AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
 * void mapK_adjoint (
 *     amrex::ParticleReal tau,                            // step size of the map
 *     amrex::SmallVector<T_Real, 6, 1> const & particle,  // INPUT phase space
 *     amrex::ParticleReal zeval,                          // INPUT value of zeval
 *     amrex::SmallVector<T_Real, 6, 1> & cot,             // in: cotangent of the output
 *                                                         // out: of the input
 *     T_Real & g_zeval,                                   // the same, for zeval
 *     T_Real & g_tau,                                     // out: cotangent of tau
 *     T_Real * grad_params,                               // parameter gradients (+=)
 *     mixin::AdjointConstants<Element> const & adjc,      // per-slice constants
 *     RefPart const & refpart) const;
 * @endcode
 *
 * The VJPs of the maps are generated from the C++ maps (src/elements/adjoint/).
 *
 * With an @c EnergyAdjoint argument, the adjoints also accumulate the derivative of the
 * integration by the reference energy, with the element's @c mapK_energy_adjoint (the
 * derivative of map K by @c refpart.pt, at its input, with the cotangents of its
 * output). Without it (@c NoEnergyAdjoint, the default), they compute exactly what they
 * compute without this option.
 *
 * The step size tau enters the maps as an input: tau_k = c_k * dz, with the
 * coefficients c_k of the integrator and the step dz = (zout - zin) / nsteps. The
 * adjoints sum the cotangents of the step sizes and of zeval into the cotangents of
 * zin and zout. The element turns these into the gradients of its parameters, e.g.
 * of ds for zout = ds / nslice.
 *
 * zeval runs backward from zout. It equals the forward value of zeval up to the
 * rounding of the sums of the step sizes.
 */
namespace impactx::integrators
{
    /** The adjoint integrators accumulate no cotangent of the reference energy. */
    struct NoEnergyAdjoint {};

    /** The adjoint integrators also accumulate the cotangent of the reference energy,
     *  with the element's derivatives of its maps by it (mapK_energy_adjoint). */
    template <typename T_Real, typename T_Adje>
    struct EnergyAdjoint
    {
        T_Real & g_energy;    //!< cotangent of the reference energy (+=)
        T_Adje const & adje;  //!< the element's per-slice constants of these derivatives
    };

namespace adjoint_detail
{
    /** The state of a backward sweep through the maps of an integration. */
    template <typename T_Real, typename T_Element, typename T_Adjc,
              typename T_Energy = NoEnergyAdjoint>
    struct BackwardSweep
    {
        amrex::SmallVector<T_Real, 6, 1> & particle;  //!< phase space: output of the next map
        amrex::SmallVector<T_Real, 6, 1> & cot;       //!< its cotangent
        amrex::ParticleReal & zeval;                  //!< zeval: output of the next map
        T_Real & g_zeval;                             //!< its cotangent
        T_Real & g_dz;                                //!< cotangent of the step size dz
        T_Real * AMREX_RESTRICT grad_params;          //!< parameter gradients (+=)
        RefPart const & refpart;                      //!< reference particle
        T_Element const & element;                    //!< element defining the maps
        T_Adjc const & adjc;                          //!< the element's per-slice constants
        T_Energy energy;                              //!< reference-energy cotangent, if any

        /** One map, backward: recover its input with its inverse, then apply its VJP.
         *
         * @tparam Map  the map: 1 or 2
         * @param tau  step size of the map
         * @param c  derivative of tau by the step size dz
         */
        template <int Map>
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void back (amrex::ParticleReal const tau, amrex::ParticleReal const c) const
        {
            static_assert(Map == 1 || Map == 2, "the maps of a two-term splitting");

            constexpr bool with_energy = !std::is_same_v<T_Energy, NoEnergyAdjoint>;
            T_Real g_tau = T_Real(amrex::ParticleReal(0));
            if constexpr (Map == 1) {
                element.map1(-tau, particle, zeval, refpart);
                if constexpr (with_energy) {
                    element.map1_energy_adjoint(
                        tau, particle, zeval, cot, g_zeval, energy.g_energy, energy.adje,
                        refpart);
                }
                element.map1_adjoint(
                    tau, particle, zeval, cot, g_zeval, g_tau, grad_params, adjc, refpart);
            } else {
                element.map2(-tau, particle, zeval, refpart);
                if constexpr (with_energy) {
                    element.map2_energy_adjoint(
                        tau, particle, zeval, cot, g_zeval, energy.g_energy, energy.adje,
                        refpart);
                }
                element.map2_adjoint(
                    tau, particle, zeval, cot, g_zeval, g_tau, grad_params, adjc, refpart);
            }
            g_dz += c * g_tau;
        }
    };

    /** The cotangents of zin and zout of an integration with dz = (zout - zin) / nsteps,
     *  from those of dz and of the initial zeval = zin. */
    template <typename T_Real>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void slice_bounds (
        T_Real const & g_zeval,
        T_Real const & g_dz,
        int const nsteps,
        T_Real & g_zin,
        T_Real & g_zout
    )
    {
        g_zout = g_dz / static_cast<amrex::ParticleReal>(nsteps);
        g_zin = g_zeval - g_zout;
    }
} // namespace adjoint_detail

   /** The adjoint of symp2_integrate_particle.
    *
    * @param[in,out] particle  in: phase space after the integration; out: before it
    * @param[in,out] cot  in: cotangent of the phase space after the integration;
    *                     out: before it
    * @param[out] g_zin  cotangent of zin
    * @param[out] g_zout  cotangent of zout
    * @param[in,out] grad_params  gradients of the element's parameters (+=)
    * @param zin  Initial value of independent variable (z-location)
    * @param zout  Final value of independent variable (z-location)
    * @param nsteps  Number of integration steps
    * @param refpart  Reference particle data
    * @param element  Element defining the maps and their VJPs
    * @param adjc  the element's per-slice constants of its VJPs
    * @param energy  @c NoEnergyAdjoint, or an @c EnergyAdjoint to also accumulate the
    *                cotangent of the reference energy
    */
    template <typename T_Real, typename T_Element, typename T_Adjc,
              typename T_Energy = NoEnergyAdjoint>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp2_integrate_particle_adjoint (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        amrex::SmallVector<T_Real, 6, 1> & cot,
        T_Real & g_zin,
        T_Real & g_zout,
        T_Real * AMREX_RESTRICT grad_params,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        RefPart const & refpart,
        T_Element const & element,
        T_Adjc const & adjc,
        T_Energy const & energy = T_Energy{}
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        amrex::ParticleReal const dz = (zout - zin) / static_cast<amrex::ParticleReal>(nsteps);
        auto const [tau1, tau2] = symp2_steps(dz);
        auto const [c1, c2] = symp2_steps(1_prt);

        amrex::ParticleReal zeval = zout;
        T_Real g_zeval = T_Real(0_prt);
        T_Real g_dz = T_Real(0_prt);
        adjoint_detail::BackwardSweep<T_Real, T_Element, T_Adjc, T_Energy> const sweep{
            particle, cot, zeval, g_zeval, g_dz, grad_params, refpart, element, adjc,
            energy};

        for (int j=0; j < nsteps; ++j)
        {
            sweep.template back<1>(tau1, c1);
            sweep.template back<2>(tau2, c2);
            sweep.template back<1>(tau1, c1);
        }
        adjoint_detail::slice_bounds(g_zeval, g_dz, nsteps, g_zin, g_zout);
    }

   /** The adjoint of symp4_integrate_particle.
    *
    * @see symp2_integrate_particle_adjoint for the parameters
    */
    template <typename T_Real, typename T_Element, typename T_Adjc,
              typename T_Energy = NoEnergyAdjoint>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp4_integrate_particle_adjoint (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        amrex::SmallVector<T_Real, 6, 1> & cot,
        T_Real & g_zin,
        T_Real & g_zout,
        T_Real * AMREX_RESTRICT grad_params,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        RefPart const & refpart,
        T_Element const & element,
        T_Adjc const & adjc,
        T_Energy const & energy = T_Energy{}
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        amrex::ParticleReal const dz = (zout - zin) / static_cast<amrex::ParticleReal>(nsteps);
        auto const [tau1, tau2, tau3, tau4] = symp4_steps(dz);
        auto const [c1, c2, c3, c4] = symp4_steps(1_prt);

        amrex::ParticleReal zeval = zout;
        T_Real g_zeval = T_Real(0_prt);
        T_Real g_dz = T_Real(0_prt);
        adjoint_detail::BackwardSweep<T_Real, T_Element, T_Adjc, T_Energy> const sweep{
            particle, cot, zeval, g_zeval, g_dz, grad_params, refpart, element, adjc,
            energy};

        for (int j=0; j < nsteps; ++j)
        {
            sweep.template back<1>(tau1, c1);
            sweep.template back<2>(tau2, c2);
            sweep.template back<1>(tau3, c3);
            sweep.template back<2>(tau4, c4);
            sweep.template back<1>(tau3, c3);
            sweep.template back<2>(tau2, c2);
            sweep.template back<1>(tau1, c1);
        }
        adjoint_detail::slice_bounds(g_zeval, g_dz, nsteps, g_zin, g_zout);
    }

   /** The adjoint of symp6_integrate_particle.
    *
    * @see symp2_integrate_particle_adjoint for the parameters
    */
    template <typename T_Real, typename T_Element, typename T_Adjc,
              typename T_Energy = NoEnergyAdjoint>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp6_integrate_particle_adjoint (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        amrex::SmallVector<T_Real, 6, 1> & cot,
        T_Real & g_zin,
        T_Real & g_zout,
        T_Real * AMREX_RESTRICT grad_params,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        RefPart const & refpart,
        T_Element const & element,
        T_Adjc const & adjc,
        T_Energy const & energy = T_Energy{}
    )
    {
        using namespace amrex::literals; // for _rt and _prt

        amrex::ParticleReal const dz = (zout - zin) / static_cast<amrex::ParticleReal>(nsteps);
        auto const [tau1, tau2, tau3, tau4, tau5, tau6, tau7, tau8] = symp6_steps(dz);
        auto const [c1, c2, c3, c4, c5, c6, c7, c8] = symp6_steps(1_prt);

        amrex::ParticleReal zeval = zout;
        T_Real g_zeval = T_Real(0_prt);
        T_Real g_dz = T_Real(0_prt);
        adjoint_detail::BackwardSweep<T_Real, T_Element, T_Adjc, T_Energy> const sweep{
            particle, cot, zeval, g_zeval, g_dz, grad_params, refpart, element, adjc,
            energy};

        for (int j=0; j < nsteps; ++j)
        {
            sweep.template back<1>(tau1, c1);
            sweep.template back<2>(tau2, c2);
            sweep.template back<1>(tau3, c3);
            sweep.template back<2>(tau4, c4);
            sweep.template back<1>(tau5, c5);
            sweep.template back<2>(tau6, c6);
            sweep.template back<1>(tau7, c7);
            sweep.template back<2>(tau8, c8);
            sweep.template back<1>(tau7, c7);
            sweep.template back<2>(tau6, c6);
            sweep.template back<1>(tau5, c5);
            sweep.template back<2>(tau4, c4);
            sweep.template back<1>(tau3, c3);
            sweep.template back<2>(tau2, c2);
            sweep.template back<1>(tau1, c1);
        }
        adjoint_detail::slice_bounds(g_zeval, g_dz, nsteps, g_zin, g_zout);
    }

   /** The adjoint of symp_integrate_particle: of the integrator of order 2, 4 or 6.
    *
    * @param[in,out] particle  in: phase space after the integration; out: before it
    * @param[in,out] cot  in: cotangent of the phase space after the integration;
    *                     out: before it
    * @param[out] g_zin  cotangent of zin
    * @param[out] g_zout  cotangent of zout
    * @param[in,out] grad_params  gradients of the element's parameters (+=)
    * @param zin  Initial value of independent variable (z-location)
    * @param zout  Final value of independent variable (z-location)
    * @param nsteps  Number of integration steps
    * @param int_order  Order of the integrator: 2, 4 or 6
    * @param refpart  Reference particle data
    * @param element  Element defining the maps and their VJPs
    * @param adjc  the element's per-slice constants of its VJPs
    * @param energy  @c NoEnergyAdjoint, or an @c EnergyAdjoint to also accumulate the
    *                cotangent of the reference energy
    */
    template <typename T_Real, typename T_Element, typename T_Adjc,
              typename T_Energy = NoEnergyAdjoint>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void symp_integrate_particle_adjoint (
        amrex::SmallVector<T_Real, 6, 1> & particle,
        amrex::SmallVector<T_Real, 6, 1> & cot,
        T_Real & g_zin,
        T_Real & g_zout,
        T_Real * AMREX_RESTRICT grad_params,
        amrex::ParticleReal const zin,
        amrex::ParticleReal const zout,
        int const nsteps,
        int const int_order,
        RefPart const & refpart,
        T_Element const & element,
        T_Adjc const & adjc,
        T_Energy const & energy = T_Energy{}
    )
    {
        if (int_order == 4) {
            symp4_integrate_particle_adjoint(
                particle, cot, g_zin, g_zout, grad_params, zin, zout, nsteps,
                refpart, element, adjc, energy);
        } else if (int_order == 6) {
            symp6_integrate_particle_adjoint(
                particle, cot, g_zin, g_zout, grad_params, zin, zout, nsteps,
                refpart, element, adjc, energy);
        } else {
            symp2_integrate_particle_adjoint(
                particle, cot, g_zin, g_zout, grad_params, zin, zout, nsteps,
                refpart, element, adjc, energy);
        }
    }

} // namespace impactx::integrators

#endif // IMPACTX_INTEGRATORS_ADJOINT_H_
