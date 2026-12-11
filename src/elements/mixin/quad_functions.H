/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ELEMENTS_QUAD_FUNCTIONS_H
#define IMPACTX_ELEMENTS_QUAD_FUNCTIONS_H

#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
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

    /** Below this |z|, the series replace the closed forms (removable singularity).
     *
     * In single precision, the series are used up to |z| = 1/4, where their first
     * omitted terms are below 4e-9 relative. The closed forms divide a small sine there,
     * which the fast-math sine of CUDA computes with an absolute error of about 2e-7,
     * a relative error of 2e-7/sqrt(|z|).
     *
     * @tparam T_Scalar the floating-point type of z (of a lane, for SIMD)
     */
    template<typename T_Scalar>
    inline constexpr T_Scalar series_threshold =
        std::is_same_v<T_Scalar, float> ? T_Scalar(0.25) : T_Scalar(1.0e-3);
} // namespace quad_functions_detail

    /** The entire focusing functions of one argument z, evaluated together.
     *
     * - C(z)  = cos(sqrt(z)) for z >= 0, cosh(sqrt(-z)) for z < 0; C(0) = 1
     * - S(z)  = sin(sqrt(z))/sqrt(z) for z >= 0, sinh(sqrt(-z))/sqrt(-z) for z < 0;
     *           S(0) = 1. Note: s * S(K s^2) = sin(sqrt(K) s)/sqrt(K) is the
     *           off-diagonal map element.
     * - dS(z) = S'(z) = (C(z) - S(z)) / (2 z); dS(0) = -1/6
     *
     * All three are analytic (entire) in z. They write the focusing/defocusing
     * quadrupole transfer map as a single branch in the curvature argument
     * z = K * s^2 (K > 0 focusing, K < 0 defocusing, K = 0 drift), which makes the map
     * and its derivatives w.r.t. the quadrupole strength smooth through z = 0 (a drift).
     * Near z = 0, Taylor series replace the closed forms (removable singularities).
     * The map of one plane with strength K over a length s is
     *
     *     [[C, s S], [-K s S, C]]   with C, S of z = K s^2,
     *
     * valid for either sign of s. The double-angle values follow from those at z:
     * S(4z) = S(z) C(z) and 1 - C(4z) = 2 z S(z)^2.
     *
     * Evaluated together because they share one sqrt(|z|) and one trigonometric (or
     * hyperbolic) sine/cosine pair, and dS reuses C and S.
     *
     * @tparam T_Real a scalar (branches) or a SIMD vector (per-lane selects)
     */
    template<typename T_Real>
    struct QuadFunctions
    {
        T_Real C;   //!< C(z)
        T_Real S;   //!< S(z)
        T_Real dS;  //!< S'(z)
    };

    /** Evaluate the focusing functions C, S and S' of one argument, @see QuadFunctions
     *
     * @tparam T_Real a scalar (branches) or a SIMD vector (per-lane selects)
     * @param z the curvature argument, K * s^2
     */
    template<typename T_Real>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    QuadFunctions<T_Real> quad_functions (T_Real const & z)
    {
        using namespace amrex::literals;
        using namespace quad_functions_detail;
        using std::cos; using std::cosh; using std::sin; using std::sinh;
        using std::sqrt; using std::abs;

        if constexpr (std::is_floating_point_v<T_Real>)
        {
            if (abs(z) < series_threshold<T_Real>) {
                return {cosc_series(z), sinc_series(z), dsinc_series(z)};
            }
            T_Real const w = sqrt(abs(z));
            T_Real c, s;
            if (z > 0.0_prt) {
                auto const [sin_w, cos_w] = amrex::Math::sincos(w);
                c = cos_w;
                s = sin_w;
            } else {
                c = cosh(w);
                s = sinh(w);
            }
            T_Real const S = s / w;
            return {c, S, (c - S) / (2.0_prt * z)};
        }
        else
        {
#ifdef AMREX_USE_SIMD
            using amrex::simd::stdx::all_of;
            using amrex::simd::stdx::any_of;
            using amrex::simd::stdx::none_of;
            using amrex::simd::stdx::where;

            // every lane evaluates finite candidates, then selects its own: the series
            // lanes divide by 1 instead of by a vanishing sqrt(|z|) or z
            auto const series = abs(z) < series_threshold<typename T_Real::value_type>;
            auto const focusing = z > 0.0_prt;
            T_Real w = sqrt(abs(z));
            where(series, w) = 1.0_prt;

            // z usually has the same sign in all lanes (the sign of a focusing
            // strength), so only one of the two function pairs is evaluated then
            T_Real c, s;
            if (all_of(focusing)) {
                c = cos(w);
                s = sin(w);
            } else if (none_of(focusing)) {
                c = cosh(w);
                s = sinh(w);
            } else {
                c = cosh(w);
                where(focusing, c) = cos(w);
                s = sinh(w);
                where(focusing, s) = sin(w);
            }
            T_Real z_safe = z;
            where(series, z_safe) = 1.0_prt;

            QuadFunctions<T_Real> f{c, s / w, T_Real(0.0_prt)};
            f.dS = (f.C - f.S) / (2.0_prt * z_safe);
            if (any_of(series)) {
                where(series, f.C) = cosc_series(z);
                where(series, f.S) = sinc_series(z);
                where(series, f.dS) = dsinc_series(z);
            }
            return f;
#endif
        }
    }

} // namespace impactx::elements

#endif // IMPACTX_ELEMENTS_QUAD_FUNCTIONS_H
