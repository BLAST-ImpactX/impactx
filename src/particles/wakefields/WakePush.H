/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Alex Bojanich, Chad Mitchell, Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef WAKEPUSH_H
#define WAKEPUSH_H

#include "particles/ImpactXParticleContainer.H"

#include <AMReX_GpuContainers.H>
#include <AMReX_REAL.H>


namespace impactx::particles::wakefields
{
    /** Function to update particle momentum using wake force kick
     *
     * The wake is interpolated linearly to each particle position. Particles outside of the wake
     * values get the nearest end value.
     *
     * @param[inout] pc the particle species container
     * @param[in] convolved_wakefield wake functions in [V*pc/mm],
     *                                value k at wake_min + k * bin_size (at least 2 values)
     * @param[in] slice_ds slice spacing along s
     * @param[in] bin_size size of one bin in s
     * @param[in] wake_min position of the first wake value in s: the lower end of the beam for a
     *                     wake at the bin edges, half a bin above it for a wake at the bin centers
     */
    void WakePush (
        ImpactXParticleContainer & pc,
        amrex::Gpu::DeviceVector<amrex::Real> const & convolved_wakefield,
        amrex::ParticleReal slice_ds,
        amrex::Real bin_size,
        amrex::Real wake_min
    );

} // namespace impactx::particles::wakefields

#endif // WAKEPUSH_H
