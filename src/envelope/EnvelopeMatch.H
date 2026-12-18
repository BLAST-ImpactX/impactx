/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ENVELOPE_MATCH_H
#define IMPACTX_ENVELOPE_MATCH_H

#include <AMReX_REAL.H>

#include <map>
#include <string>


namespace impactx
{
    class ImpactX;

    /** Periodic-envelope matching error of the space-charge FODO cell, and its gradient.
     *
     * Evaluates envelope::envelope_match_error from the simulation's initial envelope
     * (reference particle, covariance matrix and beam current, as init_envelope or
     * initBeamDistributionFromInputs set them in envelope tracking mode) at the quadrupole
     * strengths q1_k and q2_k.  The simulation is read, not advanced.
     *
     * mode selects the derivatives: "gradient-free" returns the error alone, the derivatives
     * NaN; "backward" adds the gradient clad generates in reverse mode, "forward" the one it
     * generates in forward mode.  Both need ImpactX built with clad (ImpactX_CLAD=ON) and
     * throw otherwise.
     *
     * @param[in] sim an initialized simulation in envelope tracking mode
     * @param[in] q1_k strength of the first quadrupole [1/m^2]
     * @param[in] q2_k strength of the second quadrupole [1/m^2]
     * @param[in] mode "gradient-free", "backward" or "forward"
     * @returns the keys "error", "derror_dq1_k" and "derror_dq2_k"
     */
    std::map<std::string, amrex::ParticleReal>
    envelope_match_fodo (
        ImpactX const & sim,
        amrex::ParticleReal q1_k,
        amrex::ParticleReal q2_k,
        std::string const & mode = "backward"
    );

} // namespace impactx

#endif // IMPACTX_ENVELOPE_MATCH_H
