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
#include <AMReX_SIMD.H>

#include <cmath>
#include <type_traits>


namespace impactx::elements
{
namespace quad_functions_detail
{
    //! Taylor series of C(z) = cos(sqrt(z)) around z = 0
    template<typename T_Real>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T_Real cosc_series (T_Real const & z)
    {
        using namespace amrex::literals;
        // cos(sqrt(z)) = 1 - z/2 + z^2/24 - z^3/720 + z^4/40320
        return 1.0_prt - z * (1.0_prt/2.0_prt - z * (1.0_prt/24.0_prt
             - z * (1.0_prt/720.0_prt - z * (1.0_prt/40320.0_prt))));
    }

    //! Taylor series of Sc(z) = sin(sqrt(z))/sqrt(z) around z = 0
    template<typename T_Real>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T_Real sinc_series (T_Real const & z)
    {
        using namespace amrex::literals;
        // sin(sqrt(z))/sqrt(z) = 1 - z/6 + z^2/120 - z^3/5040 + z^4/362880
        return 1.0_prt - z * (1.0_prt/6.0_prt - z * (1.0_prt/120.0_prt
             - z * (1.0_prt/5040.0_prt - z * (1.0_prt/362880.0_prt))));
    }

    //! Taylor series of Sc'(z) around z = 0
    template<typename T_Real>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T_Real dsinc_series (T_Real const & z)
    {
        using namespace amrex::literals;
        // -1/6 + z/60 - z^2/1680 + z^3/90720
        return -1.0_prt/6.0_prt + z * (1.0_prt/60.0_prt - z * (1.0_prt/1680.0_prt
             - z * (1.0_prt/90720.0_prt)));
    }

    //! below this |z|, the series replace the closed forms (removable singularity)
    inline constexpr amrex::ParticleReal series_threshold = amrex::ParticleReal(1.0e-3);
} // namespace quad_functions_detail

    /** Entire "cosine-like" function  C(z) = cos(sqrt(z))  for z >= 0, and
     *  cosh(sqrt(-z)) for z < 0. C is analytic (entire) in z with C(0) = 1.
     *
     *  Used to write the focusing/defocusing quadrupole transfer map as a single
     *  branch in the curvature argument z = K * s^2 (K > 0 focusing, K < 0
     *  defocusing, K = 0 drift), which makes the map and its derivative w.r.t. the
     *  quadrupole strength smooth through z = 0 (a drift).
     *
     *  @tparam T_Real a scalar (branches) or a SIMD vector (per-lane selects)
     */
    template<typename T_Real>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T_Real quad_cosc (T_Real const & z)
    {
        using namespace amrex::literals;
        using namespace quad_functions_detail;
        using std::cos; using std::cosh; using std::sqrt; using std::abs;

        if constexpr (std::is_floating_point_v<T_Real>)
        {
            if (abs(z) < series_threshold) { return cosc_series(z); }
            return (z > 0.0_prt) ? cos(sqrt(z)) : cosh(sqrt(-z));
        }
        else
        {
#ifdef AMREX_USE_SIMD
            // every lane evaluates finite candidates, then selects its own
            T_Real const w = sqrt(abs(z));
            T_Real r = cosh(w);
            amrex::simd::stdx::where(z > 0.0_prt, r) = cos(w);
            amrex::simd::stdx::where(abs(z) < series_threshold, r) = cosc_series(z);
            return r;
#endif
        }
    }

    /** Entire "sinc-like" function  Sc(z) = sin(sqrt(z))/sqrt(z) for z >= 0, and
     *  sinh(sqrt(-z))/sqrt(-z) for z < 0. Entire in z with Sc(0) = 1.
     *  Note: s * Sc(K s^2) = sin(sqrt(K) s)/sqrt(K) is the off-diagonal map element.
     *
     *  @tparam T_Real a scalar (branches) or a SIMD vector (per-lane selects)
     */
    template<typename T_Real>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T_Real quad_sinc (T_Real const & z)
    {
        using namespace amrex::literals;
        using namespace quad_functions_detail;
        using std::sin; using std::sinh; using std::sqrt; using std::abs;

        if constexpr (std::is_floating_point_v<T_Real>)
        {
            if (abs(z) < series_threshold) { return sinc_series(z); }
            if (z > 0.0_prt) { T_Real const w = sqrt(z);  return sin(w) / w; }
            T_Real const w = sqrt(-z);
            return sinh(w) / w;
        }
        else
        {
#ifdef AMREX_USE_SIMD
            // every lane evaluates finite candidates, then selects its own:
            // the series lanes divide by 1 instead of by a vanishing sqrt(|z|)
            auto const series = abs(z) < series_threshold;
            T_Real w = sqrt(abs(z));
            amrex::simd::stdx::where(series, w) = 1.0_prt;
            T_Real r = sinh(w) / w;
            amrex::simd::stdx::where(z > 0.0_prt, r) = sin(w) / w;
            amrex::simd::stdx::where(series, r) = sinc_series(z);
            return r;
#endif
        }
    }

    /** Derivative Sc'(z) of the sinc-like function. Equal to (C(z) - Sc(z)) / (2 z),
     *  an entire function with Sc'(0) = -1/6 (a removable singularity, handled by the
     *  series below). Used in the quadrupole VJP for the strength/length gradients.
     *
     *  @tparam T_Real a scalar (branches) or a SIMD vector (per-lane selects)
     */
    template<typename T_Real>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T_Real quad_dsinc (T_Real const & z)
    {
        using namespace amrex::literals;
        using namespace quad_functions_detail;
        using std::abs;

        if constexpr (std::is_floating_point_v<T_Real>)
        {
            if (abs(z) < series_threshold) { return dsinc_series(z); }
            return (quad_cosc(z) - quad_sinc(z)) / (2.0_prt * z);
        }
        else
        {
#ifdef AMREX_USE_SIMD
            // the series lanes evaluate the closed form at z = 1 (finite), then select
            auto const series = abs(z) < series_threshold;
            T_Real z_safe = z;
            amrex::simd::stdx::where(series, z_safe) = 1.0_prt;
            T_Real r = (quad_cosc(z_safe) - quad_sinc(z_safe)) / (2.0_prt * z_safe);
            amrex::simd::stdx::where(series, r) = dsinc_series(z);
            return r;
#endif
        }
    }

} // namespace impactx::elements

#endif // IMPACTX_ELEMENTS_QUAD_FUNCTIONS_H
