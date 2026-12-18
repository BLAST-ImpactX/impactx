/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * License: BSD-3-Clause-LBNL
 */
#include "EnvelopeMatch.H"

#include "ImpactX.H"
#include "envelope/EnvelopeMatchObjective.H"
#include "initialization/AmrCoreData.H"
#include "particles/CovarianceMatrix.H"
#include "particles/ReferenceParticle.H"

#ifdef IMPACTX_CLAD
#   include <clad/Differentiator/Differentiator.h>
#endif

#include <AMReX_REAL.H>

#include <limits>
#include <map>
#include <stdexcept>
#include <string>


namespace impactx
{
    namespace
    {
        using Real = amrex::ParticleReal;

        /** The initial envelope the objective starts from. */
        struct State
        {
            CovarianceMatrix cm;
            RefPart ref;
            Real intensity;
        };
    }

    std::map<std::string, amrex::ParticleReal>
    envelope_match_fodo (
        ImpactX const & sim,
        amrex::ParticleReal q1_k,
        amrex::ParticleReal q2_k,
        std::string const & mode
    )
    {
        auto const & te = sim.amr_data->track_envelope;
        if (!te.m_ref.has_value() || !te.m_env.has_value()) {
            throw std::runtime_error(
                "envelope_match_fodo: the simulation has no initial envelope; call "
                "init_envelope, or initBeamDistributionFromInputs with algo.track = envelope, "
                "first");
        }
        State const s{te.m_env->m_env, te.m_ref.value(), te.m_env->m_beam_intensity};

        Real error = std::numeric_limits<Real>::quiet_NaN();
        Real derror_dq1_k = std::numeric_limits<Real>::quiet_NaN();
        Real derror_dq2_k = std::numeric_limits<Real>::quiet_NaN();

        if (mode == "gradient-free")
        {
            error = envelope::envelope_match_error(s.cm, s.ref, s.intensity, q1_k, q2_k);
        }
#ifdef IMPACTX_CLAD
        else if (mode == "backward")
        {
            // reverse mode: both derivatives from one sweep.  execute does not return the
            // value, so the objective is evaluated once more for it.
            error = envelope::envelope_match_error(s.cm, s.ref, s.intensity, q1_k, q2_k);
            derror_dq1_k = 0;
            derror_dq2_k = 0;
            auto grad = clad::gradient(envelope::envelope_match_error, "q1k,q2k");
            grad.execute(s.cm, s.ref, s.intensity, q1_k, q2_k, &derror_dq1_k, &derror_dq2_k);
        }
        else if (mode == "forward")
        {
            // forward mode: one pushforward per knob, each recomputing the value
            error = envelope::envelope_match_error(s.cm, s.ref, s.intensity, q1_k, q2_k);
            auto d_q1 = clad::differentiate(envelope::envelope_match_error, "q1k");
            auto d_q2 = clad::differentiate(envelope::envelope_match_error, "q2k");
            derror_dq1_k = d_q1.execute(s.cm, s.ref, s.intensity, q1_k, q2_k);
            derror_dq2_k = d_q2.execute(s.cm, s.ref, s.intensity, q1_k, q2_k);
        }
#else
        else if (mode == "backward" || mode == "forward")
        {
            throw std::runtime_error(
                "envelope_match_fodo: mode \"" + mode + "\" needs ImpactX built with clad "
                "(ImpactX_CLAD=ON)");
        }
#endif
        else
        {
            throw std::runtime_error(
                "envelope_match_fodo: unknown mode \"" + mode + "\"; use gradient-free, "
                "backward or forward");
        }

        return {
            {"error", error},
            {"derror_dq1_k", derror_dq1_k},
            {"derror_dq2_k", derror_dq2_k}
        };
    }

} // namespace impactx
