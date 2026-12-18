/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ENVELOPE_MATCH_OBJECTIVE_H
#define IMPACTX_ENVELOPE_MATCH_OBJECTIVE_H

#include "elements/Drift.H"
#include "elements/Quad.H"
#include "envelope/spacecharge/EnvelopeSpaceChargePush.H"
#include "particles/CovarianceMatrix.H"
#include "particles/ReferenceParticle.H"

#include <AMReX_Math.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>


namespace impactx::envelope
{
    /** Number of space-charge slices per element in the matching lattice. */
    inline constexpr int match_nslice = 50;

    /** Transverse Twiss (Courant-Snyder) parameters of a covariance matrix.
     *
     * Same formulas as the x/y part of
     * diagnostics::reduced_beam_characteristics(Map6x6 const &, RefPart const &):
     * dispersion-corrected second moments, rms emittance, then
     * beta = \<x^2\>_d / eps_d and alpha = -\<x px\>_d / eps_d.  Written as a plain
     * function of the matrix (no ParmParse, no string map) so it can sit inside
     * a differentiated objective.
     *
     * @param[in] cm 6x6 beam covariance matrix
     * @param[out] alpha_x, alpha_y, beta_x, beta_y Twiss parameters
     */
    inline void
    twiss_xy (
        CovarianceMatrix const & cm,
        amrex::ParticleReal & alpha_x,
        amrex::ParticleReal & alpha_y,
        amrex::ParticleReal & beta_x,
        amrex::ParticleReal & beta_y
    )
    {
        using namespace amrex::literals; // for _prt

        amrex::ParticleReal const nan = std::numeric_limits<amrex::ParticleReal>::quiet_NaN();

        amrex::ParticleReal const pt_ms = cm(6,6);

        // horizontal plane
        amrex::ParticleReal const disp_x = (pt_ms > 0.0_prt) ? (-cm(1,6) / pt_ms) : 0.0_prt;
        amrex::ParticleReal const disp_px = (pt_ms > 0.0_prt) ? (-cm(2,6) / pt_ms) : 0.0_prt;
        amrex::ParticleReal const x_msd = cm(1,1) - pt_ms * disp_x * disp_x;
        amrex::ParticleReal const px_msd = cm(2,2) - pt_ms * disp_px * disp_px;
        amrex::ParticleReal const xpx_d = cm(1,2) - pt_ms * disp_x * disp_px;
        amrex::ParticleReal const e2_xd = x_msd * px_msd - xpx_d * xpx_d;
        amrex::ParticleReal const emittance_xd = (e2_xd < 0.0_prt) ? 0.0_prt : std::sqrt(e2_xd);

        // vertical plane
        amrex::ParticleReal const disp_y = (pt_ms > 0.0_prt) ? (-cm(3,6) / pt_ms) : 0.0_prt;
        amrex::ParticleReal const disp_py = (pt_ms > 0.0_prt) ? (-cm(4,6) / pt_ms) : 0.0_prt;
        amrex::ParticleReal const y_msd = cm(3,3) - pt_ms * disp_y * disp_y;
        amrex::ParticleReal const py_msd = cm(4,4) - pt_ms * disp_py * disp_py;
        amrex::ParticleReal const ypy_d = cm(3,4) - pt_ms * disp_y * disp_py;
        amrex::ParticleReal const e2_yd = y_msd * py_msd - ypy_d * ypy_d;
        amrex::ParticleReal const emittance_yd = (e2_yd < 0.0_prt) ? 0.0_prt : std::sqrt(e2_yd);

        beta_x = (emittance_xd > 0.0_prt) ? x_msd / emittance_xd : nan;
        beta_y = (emittance_yd > 0.0_prt) ? y_msd / emittance_yd : nan;
        alpha_x = (emittance_xd > 0.0_prt) ? -xpx_d / emittance_xd : nan;
        alpha_y = (emittance_yd > 0.0_prt) ? -ypy_d / emittance_yd : nan;
    }

    /** Push the covariance matrix through one slice of an element's linear map.
     *
     * Same as the element's LinearTransport mixin, elem(cm, ref), but called
     * through the public transport_map so that no CRTP downcast of the mixin's
     * this pointer is involved (clad cannot yet differentiate through
     * *static_cast<T_Element const*>(this)).
     *
     * @param[in] element beamline element providing transport_map(ref)
     * @param[inout] cm covariance matrix
     * @param[in] ref reference particle at the slice entrance
     */
    template <typename T_Element>
    inline void
    linear_push (
        T_Element const & element,
        CovarianceMatrix & cm,
        RefPart const & ref
    )
    {
        auto const R = element.transport_map(ref);
        cm = R * cm * R.transpose();
    }

    /** Push the beam envelope through one slice of a drift or quadrupole.
     *
     * A 2D space-charge kick over the slice length, then the reference
     * particle and the covariance matrix through the element's map.
     *
     * @param[in] element beamline element providing ds(), nslice(),
     *            operator()(RefPart &) and transport_map(ref)
     * @param[inout] cm covariance matrix
     * @param[inout] ref reference particle
     * @param[in] intensity beam current [A] for the 2D space-charge model
     */
    template <typename T_Element>
    inline void
    slice_step (
        T_Element const & element,
        CovarianceMatrix & cm,
        RefPart & ref,
        amrex::ParticleReal intensity
    )
    {
        spacecharge::space_charge2D_push(ref, cm, intensity, element.ds() / element.nslice());
        element(ref);
        linear_push(element, cm, ref);
    }

    /** Periodic-envelope matching error of the space-charge FODO cell.
     *
     * Tracks the beam envelope through drift(7.44 cm) - quad(6.10 cm, q1k) -
     * drift(14.88 cm) - quad(6.10 cm, q2k) - drift(7.44 cm), each element cut into
     * match_nslice slices with a 2D space-charge kick before every slice, and
     * returns the squared L2 distance between the initial and final
     * (alpha_x, alpha_y, beta_x, beta_y).  This is the lattice of
     * examples/fodo_space_charge.  The example's published quadrupole setting,
     * q1k = -q2k = -103.12574100336 1/m^2, lies near the minimum but not at
     * it: there the error is about 2e-4 and the gradient about (-1.5e-3, 7.4e-4),
     * and gradient-based and gradient-free optimizers converge near (-103.03, 102.83).
     *
     * The state is taken by value and nothing global is read, so the function
     * can be differentiated with respect to any of its scalar arguments.
     *
     * @param[in] cm initial 6x6 beam covariance matrix
     * @param[in] ref initial reference particle
     * @param[in] intensity beam current [A] for the 2D space-charge model
     * @param[in] q1k strength of the first quadrupole [1/m^2]
     * @param[in] q2k strength of the second quadrupole [1/m^2]
     * @returns sum of squared differences of initial and final alpha_x, alpha_y, beta_x, beta_y
     */
    inline amrex::ParticleReal
    envelope_match_error (
        CovarianceMatrix cm,
        RefPart ref,
        amrex::ParticleReal intensity,
        amrex::ParticleReal q1k,
        amrex::ParticleReal q2k
    )
    {
        using namespace amrex::literals; // for _prt
        using amrex::Math::powi;

        int const nslice = match_nslice;

        elements::DriftGPU const dr1(7.44e-2_prt, 0, 0, 0, 0, 0, nslice);
        elements::QuadGPU const q1(6.10e-2_prt, q1k, 0, 0, 0, 0, 0, nslice);
        elements::DriftGPU const dr2(14.88e-2_prt, 0, 0, 0, 0, 0, nslice);
        elements::QuadGPU const q2(6.10e-2_prt, q2k, 0, 0, 0, 0, 0, nslice);

        // goal: a periodic envelope, i.e. the initial Twiss parameters
        amrex::ParticleReal alpha_x_goal;
        amrex::ParticleReal alpha_y_goal;
        amrex::ParticleReal beta_x_goal;
        amrex::ParticleReal beta_y_goal;
        twiss_xy(cm, alpha_x_goal, alpha_y_goal, beta_x_goal, beta_y_goal);

        for (int i = 0; i < nslice; ++i) {
            slice_step(dr1, cm, ref, intensity);
        }
        for (int i = 0; i < nslice; ++i) {
            slice_step(q1, cm, ref, intensity);
        }
        for (int i = 0; i < nslice; ++i) {
            slice_step(dr2, cm, ref, intensity);
        }
        for (int i = 0; i < nslice; ++i) {
            slice_step(q2, cm, ref, intensity);
        }
        for (int i = 0; i < nslice; ++i) {
            slice_step(dr1, cm, ref, intensity);
        }

        amrex::ParticleReal alpha_x;
        amrex::ParticleReal alpha_y;
        amrex::ParticleReal beta_x;
        amrex::ParticleReal beta_y;
        twiss_xy(cm, alpha_x, alpha_y, beta_x, beta_y);

        return powi<2>(alpha_x - alpha_x_goal)
             + powi<2>(alpha_y - alpha_y_goal)
             + powi<2>(beta_x - beta_x_goal)
             + powi<2>(beta_y - beta_y_goal);
    }

} // namespace impactx::envelope

#endif // IMPACTX_ENVELOPE_MATCH_OBJECTIVE_H
