/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ADJOINT_STATE_H
#define IMPACTX_ADJOINT_STATE_H

#include "particles/ImpactXParticleContainer.H"

#include <AMReX_INT.H>
#include <AMReX_REAL.H>

#include <array>
#include <string>
#include <vector>


namespace impactx
{
    /** Per-particle cotangent (adjoint) storage for the reverse-mode AD pass.
     *
     * The cotangents of the beam phase space (and optionally spin) are stored as
     * AMReX *runtime* real components on the particle container, added on demand
     * only when gradients are computed. The gradient-free forward pass never
     * allocates them. Because they are particle attributes, they travel with the
     * particles under any sort/redistribute (the backward pass itself recovers the
     * primal in place via inverse maps and does not redistribute).
     *
     * This struct only caches the component indices (into
     * @c GetStructOfArrays().GetRealData(index)); the per-element parameter
     * gradients are reduced and returned separately by @c push_adjoint.
     */
    struct AdjointState
    {
        bool with_spin = false;
        // GetRealData() indices of the phase-space cotangent components
        int gx = -1, gy = -1, gt = -1, gpx = -1, gpy = -1, gpt = -1;
        // GetRealData() indices of the spin cotangent components (if with_spin)
        int gsx = -1, gsy = -1, gsz = -1;
    };

    /** The cotangent of the reference energy in the backward pass.
     *
     * The maps of most elements depend on the energy of the reference particle
     * (refpart.pt, through beta, gamma, the rigidity), and some elements change it (e.g.
     * ShortRF with V and phase). The gradient of a parameter that changes the reference
     * energy then includes the cotangent of the energy after the element: the sum, over
     * all later slices and all particles, of the output cotangents times the derivative
     * of the slice map by its reference energy.
     *
     * All pushes of the reference particle that have a VJP change the energy by an
     * amount that does not depend on it (d pt_out / d pt_in = 1), so this cotangent is a
     * plain sum: each particle accumulates its share in @c accumulator, and the sum is
     * taken only where an element needs it.
     */
    struct EnergyCotangent
    {
        //! this slice carries the cotangent
        bool active = false;
        //! per-particle accumulators, in the order of the tiles of the beam (+=)
        amrex::ParticleReal * accumulator = nullptr;
        //! the number of accumulators, the particles of this rank
        amrex::Long size = 0;
        //! the part of the cotangent not in the accumulators: the cotangent of the
        //! reference energy at the lattice exit (on one rank only, see MPI below)
        amrex::ParticleReal carried = 0;
        //! the element of this slice changes the reference energy with parameters whose
        //! gradients are requested: sum the cotangent and apply its reference-push VJP
        bool flush = false;
    };

    /** What the backward pass does with the cotangent of the reference energy.
     *
     * MPI: every rank passes the same request; @c exit_cotangent is the gradient of the
     * loss, counted once; @c entrance_cotangent is summed over all ranks.
     */
    struct ReferenceEnergyAdjoint
    {
        //! lattice positions (0-based) of elements whose push of the reference particle
        //! changes its energy with parameters whose gradients are requested
        std::vector<int> elements;
        //! compute the gradient w.r.t. the reference energy at the lattice entrance
        bool entrance = false;
        //! in: dL/d(refpart.pt) at the lattice exit
        amrex::ParticleReal exit_cotangent = 0;
        //! out: dL/d(refpart.pt) at the lattice entrance (if @c entrance)
        amrex::ParticleReal entrance_cotangent = 0;
    };

    namespace adjoint_detail
    {
        //! runtime-component names for the phase-space cotangents (fixed-s order)
        inline constexpr std::array<char const *, 6> adjoint_ps_comp_names =
            {"adj_g_x", "adj_g_y", "adj_g_t", "adj_g_px", "adj_g_py", "adj_g_pt"};
        //! runtime-component names for the spin cotangents
        inline constexpr std::array<char const *, 3> adjoint_spin_comp_names =
            {"adj_g_sx", "adj_g_sy", "adj_g_sz"};
    } // namespace adjoint_detail

    /** Add (lazily) the cotangent runtime components and return their indices.
     *
     * Adding a runtime component resizes the existing particle tiles (see
     * @c amrex::ParticleContainer::AddRealComp), so this is safe to call on a
     * populated container at the start of a backward pass. Idempotent: existing
     * components are reused.
     *
     * @param pc the beam particle container
     * @param with_spin also add the three spin cotangents
     * @return the cached component indices
     */
    inline AdjointState
    add_cotangent_components (ImpactXParticleContainer & pc, bool with_spin)
    {
        for (auto const & name : adjoint_detail::adjoint_ps_comp_names) {
            if (!pc.HasRealComp(name)) { pc.AddRealComp(name, 1); }
        }
        if (with_spin) {
            for (auto const & name : adjoint_detail::adjoint_spin_comp_names) {
                if (!pc.HasRealComp(name)) { pc.AddRealComp(name, 1); }
            }
        }

        AdjointState st;
        st.with_spin = with_spin;
        st.gx  = pc.GetRealCompIndex("adj_g_x");
        st.gy  = pc.GetRealCompIndex("adj_g_y");
        st.gt  = pc.GetRealCompIndex("adj_g_t");
        st.gpx = pc.GetRealCompIndex("adj_g_px");
        st.gpy = pc.GetRealCompIndex("adj_g_py");
        st.gpt = pc.GetRealCompIndex("adj_g_pt");
        if (with_spin) {
            st.gsx = pc.GetRealCompIndex("adj_g_sx");
            st.gsy = pc.GetRealCompIndex("adj_g_sy");
            st.gsz = pc.GetRealCompIndex("adj_g_sz");
        }
        return st;
    }

} // namespace impactx

#endif // IMPACTX_ADJOINT_STATE_H
