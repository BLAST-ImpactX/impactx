/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * The algorithms in this file are ported from the Xfields package
 * (https://github.com/xsuite/xfields), Copyright (c) CERN, 2021-2023:
 *   - xfields/fieldmaps/bigaussian_src/faddeeva_cernlib.h
 *   - xfields/fieldmaps/bigaussian_src/bigaussian.h (Bassetti-Erskine only)
 *   - xfields/fieldmaps/bigaussian_src/compute_gx_gy.h
 *   - xfields/beam_elements/beambeam_src/beambeam3d_ref_frame_changes.h
 *   - xfields/beam_elements/beambeam_src/beambeam3d_transport_sigmas.h
 *
 * Authors: Peter Kicsiny
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ELEMENTS_HELPER_BEAMBEAMGAUSSIAN_H
#define IMPACTX_ELEMENTS_HELPER_BEAMBEAMGAUSSIAN_H

#include <ablastr/constant.H>

#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>

#include <cmath>
#include <limits>


/** Helper functions for the 6D weak-strong Gaussian beam-beam element.
 *
 * All arithmetic is done in double precision, independent of amrex::ParticleReal,
 * because the Faddeeva function evaluation requires it.
 */
namespace impactx::elements::bb3d_detail
{
    constexpr double PI               = ablastr::constant::math::pi;
    constexpr double SQRT_PI          = 1.7724538509055160273;
    constexpr double TWO_OVER_SQRT_PI = 1.1283791670955125739;
    constexpr double EPSILON_0        = ablastr::constant::SI::epsilon_0_v<double>;

    // CERNLIB / Gautschi parameters, same values as Xfields
    // (target accuracy < 0.5e-10 in the absolute error)
    constexpr double FADDEEVA_X_LIMIT     = 5.33;
    constexpr double FADDEEVA_Y_LIMIT     = 4.29;
    constexpr double FADDEEVA_H0          = 1.6;
    constexpr int    FADDEEVA_NU_0        = 10;
    constexpr int    FADDEEVA_NU_1        = 21;
    constexpr int    FADDEEVA_N0          = 7;
    constexpr int    FADDEEVA_N1          = 23;
    constexpr int    FADDEEVA_CONT_FRAC_K = 9;

    /** sign function with sign(0) = +1 (as the Xfields mysign macro) */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    double mysign (double const a)
    {
        return double((a >= 0.0) - (a < 0.0));
    }

    /** x^n for small non-negative integer n (square-and-multiply)
     *
     * Note: Xfields uses an unrolled power_n; results can differ in the last bit.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    double power_n (double x, int n)
    {
        double r = 1.0;
        while (n > 0) {
            if (n & 1) { r *= x; }
            x *= x;
            n >>= 1;
        }
        return r;
    }

    /** Faddeeva function w(z), z = x + i y, for z in the first quadrant (x, y >= 0)
     *
     * Based on W. Gautschi, SIAM J. Numer. Anal. 7(1), 187-198 (1970), in the
     * formulation of the CERNLIB C335 routine (K. Koelbig) as used in Xfields.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void faddeeva_w_q1 (
        double const x, double const y,
        double* AMREX_RESTRICT out_x, double* AMREX_RESTRICT out_y)
    {
        double inv_h2 = 1.0;
        double y_plus_h = y;
        double temp, Rx, Ry, Sx, Sy, Wx, Wy, h2_n, nn;

        int nu = FADDEEVA_CONT_FRAC_K;
        int N  = 0;
        int n  = 0;

        Ry = Sx = Sy = h2_n = 0.0;

        // inside the rectangle R_0: truncated Taylor sum; outside: continued fraction
        bool use_taylor_sum = (y < FADDEEVA_Y_LIMIT) && (x < FADDEEVA_X_LIMIT);

        if (use_taylor_sum)
        {
            // g(z) = sqrt(1 - (x/x0)^2) * (1 - y/y0)
            temp  = x * (1.0 / FADDEEVA_X_LIMIT);
            temp  = (1.0 + temp) * (1.0 - temp);
            temp  = std::sqrt(temp);
            temp *= 1.0 - y * (1.0 / FADDEEVA_Y_LIMIT);

            nu = FADDEEVA_NU_0 + static_cast<int>(FADDEEVA_NU_1 * temp);
            N  = FADDEEVA_N0   + static_cast<int>(FADDEEVA_N1   * temp);
            h2_n      = FADDEEVA_H0 * temp;    // h(z) = h_0 * g(z)
            y_plus_h += h2_n;                  // y + h(z)
            h2_n     *= 2.0;                   // 2 h(z)
            inv_h2    = 1.0 / h2_n;
            h2_n      = power_n(h2_n, N - 1);  // (2 h(z))^(N-1)
        }

        // if h(z) is practically 0, skip the Taylor series and use the continued fraction
        use_taylor_sum = use_taylor_sum && (h2_n > std::numeric_limits<double>::epsilon());

        Rx = 0.0;
        n  = nu;
        nn = static_cast<double>(n);

        // z outside R_0: continued fraction; inside R_0: first iterations until n == N
        for ( ; n > N; --n, nn -= 1.0)
        {
            Wx   = y_plus_h + nn * Rx;
            Wy   = x - nn * Ry;
            temp = 1.0 / (Wx * Wx + Wy * Wy);
            Rx   = 0.5 * Wx * temp;
            Ry   = 0.5 * Wy * temp;
        }

        // remaining N iterations sum up the Taylor expansion (only inside R_0)
        for ( ; n > 0; --n, nn -= 1.0)
        {
            Wx   = y_plus_h + nn * Rx;
            Wy   = x - nn * Ry;
            temp = 1.0 / (Wx * Wx + Wy * Wy);
            Rx   = 0.5 * Wx * temp;
            Ry   = 0.5 * Wy * temp;

            Wx    = h2_n + Sx;
            h2_n *= inv_h2;
            Sx    = Rx * Wx - Ry * Sy;
            Sy    = Ry * Wx + Rx * Sy;
        }

        if (use_taylor_sum) {
            *out_x = TWO_OVER_SQRT_PI * Sx;
            *out_y = TWO_OVER_SQRT_PI * Sy;
        } else {
            *out_x = TWO_OVER_SQRT_PI * Rx;
            *out_y = TWO_OVER_SQRT_PI * Ry;
        }
    }

    /** Faddeeva function w(z) for arbitrary z = x + i y
     *
     * Evaluates in the first quadrant and maps the result to Q2, Q3, Q4.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void faddeeva_w (
        double x, double y,
        double* AMREX_RESTRICT out_x, double* AMREX_RESTRICT out_y)
    {
        double const sign_x = mysign(x);
        double const sign_y = mysign(y);
        double Wx, Wy;

        x *= sign_x;
        y *= sign_y;

        faddeeva_w_q1(x, y, &Wx, &Wy);

        if (sign_y < 0.0)  // quadrants Q3 and Q4
        {
            double const exp_factor = 2.0 * std::exp((y - x) * (y + x));
            auto const [sin_arg, cos_arg] = amrex::Math::sincos(2.0 * x * y);
            Wx = exp_factor * cos_arg - Wx;
            Wy = exp_factor * sin_arg + Wy;
        }

        *out_x = Wx;
        *out_y = sign_x * Wy;  // quadrants Q2 and Q3
    }

    /** Normalized 2D Gaussian density [1/m^2] (port of xfields get_charge_density)
     *
     * Used for the luminosity: the overlap with a slice of N particles is N * density.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    double gaussian_density (
        double const x, double const y, double const sigma_x, double const sigma_y)
    {
        return std::exp(-0.5 * x * x / (sigma_x * sigma_x) - 0.5 * y * y / (sigma_y * sigma_y))
               / (2.0 * PI * sigma_x * sigma_y);
    }

    /** Transverse electric field of a round 2D Gaussian, per unit charge [V/m/C] */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void get_transv_field_gauss_round (
        double const sigma, double const Delta_x, double const Delta_y,
        double const x, double const y,
        double* AMREX_RESTRICT Ex, double* AMREX_RESTRICT Ey)
    {
        double const r2 = (x - Delta_x) * (x - Delta_x) + (y - Delta_y) * (y - Delta_y);
        double const inv_sig2 = 1.0 / (sigma * sigma);
        double const r2_sig2  = r2 * inv_sig2;

        double temp;
        if (r2_sig2 < 1e-10) {
            temp = inv_sig2 / (4.0 * PI * EPSILON_0);  // linearised
        } else {
            temp = inv_sig2 * (1.0 - std::exp(-0.5 * r2_sig2)) / (2.0 * PI * EPSILON_0 * r2_sig2);
        }

        *Ex = temp * (x - Delta_x);
        *Ey = temp * (y - Delta_y);
    }

    /** Transverse electric field of an elliptic 2D Gaussian, per unit charge [V/m/C]
     *
     * Bassetti-Erskine formula, CERN-ISR-TH/80-06. Evaluated in the first quadrant,
     * signs restored a posteriori (numerically more stable, see SLAC-PUB-5582).
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void get_transv_field_gauss_ellip (
        double const sigma_x, double const sigma_y,
        double const Delta_x, double const Delta_y,
        double const x, double const y,
        double* AMREX_RESTRICT Ex_out, double* AMREX_RESTRICT Ey_out)
    {
        double const abx = std::abs(x - Delta_x);
        double const aby = std::abs(y - Delta_y);

        double Ex, Ey;
        double w_eta_re, w_eta_im, w_zeta_re, w_zeta_im;

        if (sigma_x > sigma_y)
        {
            double const S = std::sqrt(2.0 * (sigma_x * sigma_x - sigma_y * sigma_y));
            double const factBE = 1.0 / (2.0 * EPSILON_0 * SQRT_PI * S);

            faddeeva_w(abx / S, aby / S, &w_zeta_re, &w_zeta_im);
            faddeeva_w(sigma_y / sigma_x * abx / S, sigma_x / sigma_y * aby / S,
                       &w_eta_re, &w_eta_im);

            double const expBE = std::exp(-abx * abx / (2.0 * sigma_x * sigma_x)
                                          - aby * aby / (2.0 * sigma_y * sigma_y));

            Ex = factBE * (w_zeta_im - w_eta_im * expBE);
            Ey = factBE * (w_zeta_re - w_eta_re * expBE);
        }
        else if (sigma_x < sigma_y)
        {
            double const S = std::sqrt(2.0 * (sigma_y * sigma_y - sigma_x * sigma_x));
            double const factBE = 1.0 / (2.0 * EPSILON_0 * SQRT_PI * S);

            faddeeva_w(aby / S, abx / S, &w_zeta_re, &w_zeta_im);
            faddeeva_w(sigma_x / sigma_y * aby / S, sigma_y / sigma_x * abx / S,
                       &w_eta_re, &w_eta_im);

            double const expBE = std::exp(-aby * aby / (2.0 * sigma_y * sigma_y)
                                          - abx * abx / (2.0 * sigma_x * sigma_x));

            Ey = factBE * (w_zeta_im - w_eta_im * expBE);
            Ex = factBE * (w_zeta_re - w_eta_re * expBE);
        }
        else
        {
            // round beam: handled by get_transv_field_gauss_round
            Ex = Ey = 0.0;
        }

        if ((x - Delta_x) < 0) { Ex = -Ex; }
        if ((y - Delta_y) < 0) { Ey = -Ey; }

        *Ex_out = Ex;
        *Ey_out = Ey;
    }

    /** Transverse field of a 2D Gaussian centered at the origin, per unit charge [V/m/C]
     *
     * Uses the round-beam expression if |sigma_x - sigma_y| < min_sigma_diff,
     * otherwise Bassetti-Erskine.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void get_Ex_Ey_gauss (
        double const x, double const y,
        double const sigma_x, double const sigma_y,
        double const min_sigma_diff,
        double* AMREX_RESTRICT Ex, double* AMREX_RESTRICT Ey)
    {
        if (std::abs(sigma_x - sigma_y) < min_sigma_diff) {
            double const sigma = 0.5 * (sigma_x + sigma_y);
            get_transv_field_gauss_round(sigma, 0.0, 0.0, x, y, Ex, Ey);
        } else {
            get_transv_field_gauss_ellip(sigma_x, sigma_y, 0.0, 0.0, x, y, Ex, Ey);
        }
    }

    /** Derivatives of the potential w.r.t. the beam variances
     *
     * Gx = -d(phi)/d(Sigma_11), Gy = -d(phi)/d(Sigma_33), with phi the potential of the
     * unit-charge 2D Gaussian (E = -grad(phi)), normalized so that it does not depend on
     * the beam size far from the beam (phi -> -ln(r) / (2 pi epsilon_0)). Because a Gaussian
     * obeys the heat equation in its variances, this equals Gx = 1/2 dEx/dx, Gy = 1/2 dEy/dy.
     * Needed for the longitudinal kick, where the beam size changes with the collision point.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void compute_Gx_Gy (
        double const x, double const y,
        double const sigma_x, double const sigma_y,
        double const min_sigma_diff,
        double const Ex, double const Ey,
        double* AMREX_RESTRICT Gx_ptr, double* AMREX_RESTRICT Gy_ptr)
    {
        double Gx, Gy;

        if (std::abs(sigma_x - sigma_y) < min_sigma_diff)
        {
            double const sigma = 0.5 * (sigma_x + sigma_y);
            double const r2 = x * x + y * y;
            if (r2 < 1e-14) {
                Gx = 1.0 / (8.0 * PI * EPSILON_0 * sigma * sigma);
                Gy = Gx;
            } else {
                double const g = 1.0 / (2.0 * PI * EPSILON_0 * sigma * sigma)
                                 * std::exp(-r2 / (2.0 * sigma * sigma));
                Gx = 1.0 / (2.0 * r2) * (y * Ey - x * Ex + g * x * x);
                Gy = 1.0 / (2.0 * r2) * (x * Ex - y * Ey + g * y * y);
            }
        }
        else
        {
            double const Sig_11 = sigma_x * sigma_x;
            double const Sig_33 = sigma_y * sigma_y;
            double const e = std::exp(-x * x / (2.0 * Sig_11) - y * y / (2.0 * Sig_33));
            double const inv = 1.0 / (2.0 * (Sig_11 - Sig_33));

            double const k = 1.0 / (2.0 * PI * EPSILON_0);

            Gx = -inv * (x * Ex + y * Ey + k * (sigma_y / sigma_x * e - 1.0));
            Gy =  inv * (x * Ex + y * Ey + k * (sigma_x / sigma_y * e - 1.0));
        }

        *Gx_ptr = Gx;
        *Gy_ptr = Gy;
    }

    /** Lorentz boost into the head-on frame (Hirata, Leunissen et al.)
     *
     * phi: half crossing angle, alpha: crossing plane (0: x-z, pi/2: y-z).
     * As in Xfields, (zeta, pzeta) are passed as (sigma, delta), which is
     * exact only for beta0 -> 1.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void boost_coordinates (
        double const sphi, double const cphi, double const tphi,
        double const salpha, double const calpha,
        double* AMREX_RESTRICT x_star,  double* AMREX_RESTRICT px_star,
        double* AMREX_RESTRICT y_star,  double* AMREX_RESTRICT py_star,
        double* AMREX_RESTRICT sigma_star, double* AMREX_RESTRICT delta_star)
    {
        double const x     = *x_star;
        double const px    = *px_star;
        double const y     = *y_star;
        double const py    = *py_star;
        double const sigma = *sigma_star;
        double const delta = *delta_star;

        double const h = delta + 1.0 - std::sqrt((1.0 + delta) * (1.0 + delta) - px * px - py * py);

        // momenta
        double const px_st    = px / cphi - h * calpha * tphi / cphi;
        double const py_st    = py / cphi - h * salpha * tphi / cphi;
        double const delta_st = delta - px * calpha * tphi - py * salpha * tphi + h * tphi * tphi;

        double const pz_st = std::sqrt((1.0 + delta_st) * (1.0 + delta_st)
                                       - px_st * px_st - py_st * py_st);

        double const hx_st     = px_st / pz_st;
        double const hy_st     = py_st / pz_st;
        double const hsigma_st = 1.0 - (delta_st + 1.0) / pz_st;

        // positions
        double const L11 = 1.0 + hx_st * calpha * sphi;
        double const L12 = hx_st * salpha * sphi;
        double const L13 = calpha * tphi;

        double const L21 = hy_st * calpha * sphi;
        double const L22 = 1.0 + hy_st * salpha * sphi;
        double const L23 = salpha * tphi;

        double const L31 = hsigma_st * calpha * sphi;
        double const L32 = hsigma_st * salpha * sphi;
        double const L33 = 1.0 / cphi;

        *x_star     = L11 * x + L12 * y + L13 * sigma;
        *y_star     = L21 * x + L22 * y + L23 * sigma;
        *sigma_star = L31 * x + L32 * y + L33 * sigma;
        *px_star    = px_st;
        *py_star    = py_st;
        *delta_star = delta_st;
    }

    /** Inverse Lorentz boost: head-on frame -> lab frame */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void boost_coordinates_inv (
        double const sphi, double const cphi, double const tphi,
        double const salpha, double const calpha,
        double* AMREX_RESTRICT x,  double* AMREX_RESTRICT px,
        double* AMREX_RESTRICT y,  double* AMREX_RESTRICT py,
        double* AMREX_RESTRICT sigma, double* AMREX_RESTRICT delta)
    {
        double const x_st     = *x;
        double const px_st    = *px;
        double const y_st     = *y;
        double const py_st    = *py;
        double const sigma_st = *sigma;
        double const delta_st = *delta;

        double const pz_st = std::sqrt((1.0 + delta_st) * (1.0 + delta_st)
                                       - px_st * px_st - py_st * py_st);
        double const hx_st     = px_st / pz_st;
        double const hy_st     = py_st / pz_st;
        double const hsigma_st = 1.0 - (delta_st + 1.0) / pz_st;

        double const Det_L = 1.0 / cphi
                             + (hx_st * calpha + hy_st * salpha - hsigma_st * sphi) * tphi;

        double const Linv_11 =
            (1.0 / cphi + salpha * tphi * (hy_st - hsigma_st * salpha * sphi)) / Det_L;
        double const Linv_12 = (salpha * tphi * (hsigma_st * calpha * sphi - hx_st)) / Det_L;
        double const Linv_13 = -tphi * (calpha - hx_st * salpha * salpha * sphi
                                        + hy_st * calpha * salpha * sphi) / Det_L;

        double const Linv_21 = (calpha * tphi * (-hy_st + hsigma_st * salpha * sphi)) / Det_L;
        double const Linv_22 =
            (1.0 / cphi + calpha * tphi * (hx_st - hsigma_st * calpha * sphi)) / Det_L;
        double const Linv_23 = -tphi * (salpha - hy_st * calpha * calpha * sphi
                                        + hx_st * calpha * salpha * sphi) / Det_L;

        double const Linv_31 = -hsigma_st * calpha * sphi / Det_L;
        double const Linv_32 = -hsigma_st * salpha * sphi / Det_L;
        double const Linv_33 = (1.0 + hx_st * calpha * sphi + hy_st * salpha * sphi) / Det_L;

        double const x_i     = Linv_11 * x_st + Linv_12 * y_st + Linv_13 * sigma_st;
        double const y_i     = Linv_21 * x_st + Linv_22 * y_st + Linv_23 * sigma_st;
        double const sigma_i = Linv_31 * x_st + Linv_32 * y_st + Linv_33 * sigma_st;

        double const h = (delta_st + 1.0 - pz_st) * cphi * cphi;

        double const px_i = px_st * cphi + h * calpha * tphi;
        double const py_i = py_st * cphi + h * salpha * tphi;

        double const delta_i = delta_st + px_i * calpha * tphi + py_i * salpha * tphi
                               - h * tphi * tphi;

        *x     = x_i;
        *px    = px_i;
        *y     = y_i;
        *py    = py_i;
        *sigma = sigma_i;
        *delta = delta_i;
    }

    /** Propagate the strong-slice 4x4 transverse Sigma matrix to the collision point
     *  and uncouple it.
     *
     * The boosted-frame Sigma matrix is drifted by S. The rotation angle theta
     * that diagonalizes the transverse beam shape is computed, giving
     * Sig_11_hat, Sig_33_hat in the rotated (uncoupled) frame. The derivatives
     * of all outputs w.r.t. S are returned as well; the longitudinal kick needs them.
     *
     * handle_singularities = 1 treats the (nearly) round limit T -> 0
     * with the expansions from L.H.A. Leunissen et al., PRST-AB 3, 124002 (2000).
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void Sigmas_propagate (
        double const Sig_11_0, double const Sig_12_0, double const Sig_13_0, double const Sig_14_0,
        double const Sig_22_0, double const Sig_23_0, double const Sig_24_0,
        double const Sig_33_0, double const Sig_34_0, double const Sig_44_0,
        double const S, double const threshold_singular, int const handle_singularities,
        double* AMREX_RESTRICT Sig_11_hat_ptr,    double* AMREX_RESTRICT Sig_33_hat_ptr,
        double* AMREX_RESTRICT costheta_ptr,      double* AMREX_RESTRICT sintheta_ptr,
        double* AMREX_RESTRICT dS_Sig_11_hat_ptr, double* AMREX_RESTRICT dS_Sig_33_hat_ptr,
        double* AMREX_RESTRICT dS_costheta_ptr,   double* AMREX_RESTRICT dS_sintheta_ptr)
    {
        // drift of the Sigma matrix by S
        double const Sig_11 = Sig_11_0 + 2.0 * Sig_12_0 * S + Sig_22_0 * S * S;
        double const Sig_33 = Sig_33_0 + 2.0 * Sig_34_0 * S + Sig_44_0 * S * S;
        double const Sig_13 = Sig_13_0 + (Sig_14_0 + Sig_23_0) * S + Sig_24_0 * S * S;

        double const Sig_12 = Sig_12_0 + Sig_22_0 * S;
        double const Sig_14 = Sig_14_0 + Sig_24_0 * S;
        double const Sig_22 = Sig_22_0;
        double const Sig_23 = Sig_23_0 + Sig_24_0 * S;
        double const Sig_24 = Sig_24_0;
        double const Sig_34 = Sig_34_0 + Sig_44_0 * S;
        double const Sig_44 = Sig_44_0;

        double const R = Sig_11 - Sig_33;
        double const W = Sig_11 + Sig_33;
        double const T = R * R + 4.0 * Sig_13 * Sig_13;

        // derivatives w.r.t. S
        double const dS_R      = 2.0 * (Sig_12_0 - Sig_34_0) + 2.0 * S * (Sig_22_0 - Sig_44_0);
        double const dS_W      = 2.0 * (Sig_12_0 + Sig_34_0) + 2.0 * S * (Sig_22_0 + Sig_44_0);
        double const dS_Sig_13 = Sig_14_0 + Sig_23_0 + 2.0 * Sig_24_0 * S;
        double const dS_T      = 2.0 * R * dS_R + 8.0 * Sig_13 * dS_Sig_13;

        double Sig_11_hat, Sig_33_hat, costheta, sintheta;
        double dS_Sig_11_hat, dS_Sig_33_hat, dS_costheta, dS_sintheta;
        double cos2theta, dS_cos2theta;

        double const signR = mysign(R);

        if (T < threshold_singular && handle_singularities)
        {
            // round beam at the collision point (Sig_11 == Sig_33, Sig_13 == 0)
            double const a = Sig_12 - Sig_34;
            double const b = Sig_22 - Sig_44;
            double const c = Sig_14 + Sig_23;
            double const d = Sig_24;

            double const sqrt_a2_c2 = std::sqrt(a * a + c * c);

            if (sqrt_a2_c2 * sqrt_a2_c2 * sqrt_a2_c2 < threshold_singular)
            {
                // equivalent to: |c| < threshold_singular and |a| < threshold_singular
                if (std::abs(d) > threshold_singular) {
                    cos2theta = std::abs(b) / std::sqrt(b * b + 4.0 * d * d);
                } else {
                    cos2theta = 1.0;  // decoupled beam
                }

                costheta = std::sqrt(0.5 * (1.0 + cos2theta));
                sintheta = mysign(b) * mysign(d) * std::sqrt(0.5 * (1.0 - cos2theta));

                dS_costheta = 0.0;
                dS_sintheta = 0.0;

                Sig_11_hat = 0.5 * W;
                Sig_33_hat = 0.5 * W;

                dS_Sig_11_hat = 0.5 * dS_W;
                dS_Sig_33_hat = 0.5 * dS_W;
            }
            else
            {
                cos2theta = std::abs(2.0 * a) / (2.0 * sqrt_a2_c2);
                costheta  = std::sqrt(0.5 * (1.0 + cos2theta));
                sintheta  = mysign(a) * mysign(c) * std::sqrt(0.5 * (1.0 - cos2theta));

                double const sqrt_a2_c2_cubed = sqrt_a2_c2 * sqrt_a2_c2 * sqrt_a2_c2;
                dS_cos2theta = mysign(a) * (0.5 * b / sqrt_a2_c2
                               - a * (a * b + 2.0 * c * d) / (2.0 * sqrt_a2_c2_cubed));

                dS_costheta = 1.0 / (4.0 * costheta) * dS_cos2theta;
                if (std::abs(sintheta) > threshold_singular) {
                    // equivalent to: |c| > threshold_singular
                    dS_sintheta = -1.0 / (4.0 * sintheta) * dS_cos2theta;
                } else {
                    dS_sintheta = d / (2.0 * a);
                }

                Sig_11_hat = 0.5 * W;
                Sig_33_hat = 0.5 * W;

                dS_Sig_11_hat = 0.5 * dS_W + mysign(a) * sqrt_a2_c2;
                dS_Sig_33_hat = 0.5 * dS_W - mysign(a) * sqrt_a2_c2;
            }
        }
        else
        {
            // regular case
            double const sqrtT = std::sqrt(T);
            cos2theta = signR * R / sqrtT;
            costheta  = std::sqrt(0.5 * (1.0 + cos2theta));
            sintheta  = signR * mysign(Sig_13) * std::sqrt(0.5 * (1.0 - cos2theta));

            Sig_11_hat = 0.5 * (W + signR * sqrtT);
            Sig_33_hat = 0.5 * (W - signR * sqrtT);

            dS_cos2theta = signR * (dS_R / sqrtT - R / (2.0 * sqrtT * sqrtT * sqrtT) * dS_T);
            dS_costheta  = 1.0 / (4.0 * costheta) * dS_cos2theta;

            if (std::abs(sintheta) < threshold_singular && handle_singularities) {
                // equivalent to: |Sig_13| < threshold_singular
                dS_sintheta = (Sig_14 + Sig_23) / R;
            } else {
                dS_sintheta = -1.0 / (4.0 * sintheta) * dS_cos2theta;
            }

            dS_Sig_11_hat = 0.5 * (dS_W + signR * 0.5 / sqrtT * dS_T);
            dS_Sig_33_hat = 0.5 * (dS_W - signR * 0.5 / sqrtT * dS_T);
        }

        *Sig_11_hat_ptr    = Sig_11_hat;
        *Sig_33_hat_ptr    = Sig_33_hat;
        *costheta_ptr      = costheta;
        *sintheta_ptr      = sintheta;
        *dS_Sig_11_hat_ptr = dS_Sig_11_hat;
        *dS_Sig_33_hat_ptr = dS_Sig_33_hat;
        *dS_costheta_ptr   = dS_costheta;
        *dS_sintheta_ptr   = dS_sintheta;
    }

    /** Layout of the flat per-slice table of the strong beam (boosted frame):
     *  table[slot * nslices + i_slice]
     */
    enum Slot : int {
        NPART = 0,  //! number of particles in the slice
        XC, PXC, YC, PYC, ZC,  //! slice centroid
        S11, S12, S13, S14, S22, S23, S24, S33, S34, S44,  //! 4x4 transverse moments
        NSLOT
    };

} // namespace impactx::elements::bb3d_detail

#endif // IMPACTX_ELEMENTS_HELPER_BEAMBEAMGAUSSIAN_H
