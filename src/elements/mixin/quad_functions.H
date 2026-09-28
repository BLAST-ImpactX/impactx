/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ELEMENTS_QUAD_FUNCTIONS_H
#define IMPACTX_ELEMENTS_QUAD_FUNCTIONS_H

#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>


namespace impactx::elements
{
    /** Entire "cosine-like" function  C(z) = cos(sqrt(z))  for z >= 0, and
     *  cosh(sqrt(-z)) for z < 0. C is analytic (entire) in z with C(0) = 1.
     *
     *  Used to write the focusing/defocusing quadrupole transfer map as a single
     *  branch in the curvature argument z = K * s^2 (K > 0 focusing, K < 0
     *  defocusing, K = 0 drift), which makes the map and its derivative w.r.t. the
     *  quadrupole strength smooth through z = 0 (a drift). The sign branch below is
     *  on z, which is an element-level constant (same for all particles), so it is
     *  evaluated once per element in compute_constants(), not per particle.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::ParticleReal quad_cosc (amrex::ParticleReal z)
    {
        using namespace amrex::literals;
        using std::cos; using std::cosh; using std::sqrt; using std::abs;
        if (abs(z) < 1.0e-3_prt) {
            // cos(sqrt(z)) = 1 - z/2 + z^2/24 - z^3/720 + z^4/40320
            return 1.0_prt - z * (1.0_prt/2.0_prt - z * (1.0_prt/24.0_prt
                 - z * (1.0_prt/720.0_prt - z * (1.0_prt/40320.0_prt))));
        }
        return (z > 0.0_prt) ? cos(sqrt(z)) : cosh(sqrt(-z));
    }

    /** Entire "sinc-like" function  Sc(z) = sin(sqrt(z))/sqrt(z) for z >= 0, and
     *  sinh(sqrt(-z))/sqrt(-z) for z < 0. Entire in z with Sc(0) = 1.
     *  Note: s * Sc(K s^2) = sin(sqrt(K) s)/sqrt(K) is the off-diagonal map element.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::ParticleReal quad_sinc (amrex::ParticleReal z)
    {
        using namespace amrex::literals;
        using std::sin; using std::sinh; using std::sqrt; using std::abs;
        if (abs(z) < 1.0e-3_prt) {
            // sin(sqrt(z))/sqrt(z) = 1 - z/6 + z^2/120 - z^3/5040 + z^4/362880
            return 1.0_prt - z * (1.0_prt/6.0_prt - z * (1.0_prt/120.0_prt
                 - z * (1.0_prt/5040.0_prt - z * (1.0_prt/362880.0_prt))));
        }
        if (z > 0.0_prt) { amrex::ParticleReal const w = sqrt(z);  return sin(w) / w; }
        amrex::ParticleReal const w = sqrt(-z);
        return sinh(w) / w;
    }

    /** Derivative Sc'(z) of the sinc-like function. Equal to (C(z) - Sc(z)) / (2 z),
     *  an entire function with Sc'(0) = -1/6 (a removable singularity, handled by the
     *  series below). Used in the quadrupole VJP for the strength/length gradients.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::ParticleReal quad_dsinc (amrex::ParticleReal z)
    {
        using namespace amrex::literals;
        using std::abs;
        if (abs(z) < 1.0e-3_prt) {
            // -1/6 + z/60 - z^2/1680 + z^3/90720
            return -1.0_prt/6.0_prt + z * (1.0_prt/60.0_prt - z * (1.0_prt/1680.0_prt
                 - z * (1.0_prt/90720.0_prt)));
        }
        return (quad_cosc(z) - quad_sinc(z)) / (2.0_prt * z);
    }

} // namespace impactx::elements

#endif // IMPACTX_ELEMENTS_QUAD_FUNCTIONS_H
