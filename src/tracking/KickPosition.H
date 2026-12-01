/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_TRACKING_KICK_POSITION_H
#define IMPACTX_TRACKING_KICK_POSITION_H

#include <AMReX_REAL.H>


namespace impactx
{
    /** Where in a lattice element a collective-effect kick is applied
     *
     * The position is counted from the element entrance, in both tracking directions.
     * @see track_lattice for where the kicks of a slice are placed.
     */
    struct KickPosition
    {
        int slice = 0;   //!< slice index, 0-based, counted from the element entrance
        int nslice = 1;  //!< number of slices of the element

        /** distance of the kick from the element entrance [m] */
        amrex::ParticleReal s = 0;
    };

} // namespace impactx

#endif // IMPACTX_TRACKING_KICK_POSITION_H
