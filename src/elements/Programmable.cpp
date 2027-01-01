/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */

#include "Programmable.H"
#include "particles/PushAll.H"

#include <AMReX_BLProfiler.H>


namespace impactx::elements
{
    void
    ProgrammableGPU::operator() (
        ImpactXParticleContainer & pc,
        int step,
        int period
    ) const
    {
        if (m_push == nullptr) {
            // TODO: print if verbose mode is set
            push_all(pc, *this, step, period, m_threadsafe);
        }
        else {
            BL_PROFILE("impactx::push::Programmable");
            m_push(&pc, step, period);
        }
    }

    void
    ProgrammableGPU::operator() (
        ImpactXParticleContainer::iterator & pti,
        RefPart const & ref_part,
        bool /* spin */
    ) const
    {
        if (m_beam_particles == nullptr) {
            // TODO: only if verbose mode is set
            amrex::AllPrint() << "Programmable element - all particles: NO HOOK\n";
        }
        else {
            m_beam_particles(&pti, ref_part);
        }
    }

    void
    ProgrammableGPU::operator() (RefPart & ref_part) const
    {
        if (m_ref_particle == nullptr) {
            // TODO: only if verbose mode is set
            amrex::AllPrint() << "Programmable element - ref particles: NO HOOK\n";
        }
        else {
            m_ref_particle(&ref_part);
        }
    }

    void
    ProgrammableGPU::finalize ()
    {
        if (m_finalize != nullptr)
            m_finalize();
        // TODO: else - print if verbose mode is set
    }

} // namespace impactx
