/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * The slicing methods are ported from the TempSlicer of the Xfields package
 * (https://github.com/xsuite/xfields, xfields/beam_elements/temp_slicer.py),
 * Copyright (c) CERN.
 *
 * Authors: Peter Kicsiny
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ELEMENTS_HELPER_GAUSSIANSLICER_H
#define IMPACTX_ELEMENTS_HELPER_GAUSSIANSLICER_H

#include <AMReX_Enum.H>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>


namespace impactx::elements
{
    /** Methods to cut a Gaussian bunch into longitudinal slices, @see gaussian_slicing */
    AMREX_ENUM(SlicingMode,
        unibin,     //! uniform bin width
        unicharge,  //! uniform charge per slice
        shatilov    //! iterative mix of uniform bin and uniform charge (D. Shatilov)
    );

    /** Longitudinal slicing of a Gaussian bunch, in units of the rms bunch length
     *
     * All arrays are ordered from the head (positive z) to the tail.
     */
    struct GaussianSlices
    {
        std::vector<double> centers;  //! slice centers [sigma_z]
        std::vector<double> weights;  //! fraction of the bunch intensity per slice, sums to 1
        std::vector<double> edges;  //! n_slices + 1 bin edges [sigma_z]
    };

namespace bb3d_detail
{
    /** Inverse error function, double precision
     *
     * Initial guess by M. Giles, "Approximating the erfinv function" (GPU Computing Gems,
     * 2011), refined by Newton steps on std::erf.
     *
     * @param y argument in (-1, 1)
     * @return x with erf(x) = y
     */
    inline double erfinv (double const y)
    {
        if (y <= -1.0 || y >= 1.0) {
            if (y == -1.0) { return -HUGE_VAL; }
            if (y == 1.0) { return HUGE_VAL; }
            throw std::domain_error("erfinv: argument must be in [-1, 1]");
        }
        if (y == 0.0) { return 0.0; }

        double w = -std::log((1.0 - y) * (1.0 + y));
        double p;
        if (w < 5.0) {
            w = w - 2.5;
            p = 2.81022636e-08;
            p = 3.43273939e-07 + p * w;
            p = -3.5233877e-06 + p * w;
            p = -4.39150654e-06 + p * w;
            p = 0.00021858087 + p * w;
            p = -0.00125372503 + p * w;
            p = -0.00417768164 + p * w;
            p = 0.246640727 + p * w;
            p = 1.50140941 + p * w;
        } else {
            w = std::sqrt(w) - 3.0;
            p = -0.000200214257;
            p = 0.000100950558 + p * w;
            p = 0.00134934322 + p * w;
            p = -0.00367342844 + p * w;
            p = 0.00573950773 + p * w;
            p = -0.0076224613 + p * w;
            p = 0.00943887047 + p * w;
            p = 1.00167406 + p * w;
            p = 2.83297682 + p * w;
        }
        double x = p * y;

        // Newton refinement: f(x) = erf(x) - y, f'(x) = 2/sqrt(pi) exp(-x^2)
        constexpr double two_over_sqrt_pi = 1.1283791670955125739;
        for (int i = 0; i < 3; ++i) {
            double const dx = (std::erf(x) - y) / (two_over_sqrt_pi * std::exp(-x * x));
            x -= dx;
            if (std::abs(dx) <= 1e-16 * std::abs(x)) { break; }
        }
        return x;
    }

    /** Normalized Gaussian density, z in units of sigma_z */
    inline double rho (double const z)
    {
        constexpr double sqrt_2pi = 2.5066282746310005024;
        return std::exp(-0.5 * z * z) / sqrt_2pi;
    }

    /** Mirror the half-filled arrays of unicharge/shatilov, as in TempSlicer */
    inline GaussianSlices mirror_half (
        std::vector<double> z, std::vector<double> w, std::vector<double> l, int const n_slices)
    {
        int const half = (n_slices + 1) / 2;
        // z[half:] = -z[n-half-1::-1], w[half:] = w[n-half-1::-1], l[half:] = -l[n-half::-1]
        for (int i = half; i < n_slices; ++i) {
            z[i] = -z[n_slices - 1 - i];
            w[i] = w[n_slices - 1 - i];
        }
        for (int i = half; i <= n_slices; ++i) {
            l[i] = -l[n_slices - i];
        }
        // edges ordered from head to tail
        std::vector<double> edges(l.rbegin(), l.rend());
        return {std::move(z), std::move(w), std::move(edges)};
    }

    /** Uniform-charge slicing (port of TempSlicer.unicharge) */
    inline GaussianSlices unicharge_slices (int const n_slices)
    {
        std::size_t const n = n_slices;
        std::vector<double> z(n, 0.0), w(n, 0.0), l(n + 1, 0.0);
        int const half = (n_slices + 1) / 2;
        bool const n_odd = n_slices % 2;

        for (int j = 0; j < half; ++j) { w[j] = 1.0 / n_slices; }
        l[0] = -5.0;  // leftmost bin edge
        double w_k_sum = 0.0;  // integral of the Gaussian up to l_k
        double rho_upper = 0.0;

        // from the bottom end toward the middle of the Gaussian
        for (int j = 0; j < half; ++j) {
            w_k_sum += 2.0 * w[j];
            if (n_odd && j == half - 1) {
                z[j] = 0.0;  // center bin
            } else {
                double const rho_lower = rho_upper;
                double const l_upper = std::sqrt(2.0) * erfinv(w_k_sum - 1.0);
                l[j + 1] = l_upper;
                rho_upper = rho(l_upper);
                z[j] = (rho_upper - rho_lower) / w[j];  // center of charge
            }
        }
        return mirror_half(std::move(z), std::move(w), std::move(l), n_slices);
    }

    /** Uniform-bin slicing (port of TempSlicer.unibin)
     *
     * Slice centers are uniformly spaced in +-5 erf(sqrt(n/6)) sigma_z, weights are
     * proportional to the Gaussian density at the centers. One slice is placed at z = 0
     * with the full intensity (TempSlicer is not defined for one slice in this mode).
     */
    inline GaussianSlices unibin_slices (int const n_slices)
    {
        if (n_slices == 1) {
            return {{0.0}, {1.0}, {5.0, -5.0}};
        }
        int const m = (n_slices % 2) ? 0 : 1;
        constexpr double N = 5.0;  // slices extend from -N sigma to +N sigma
        double const scale = N * std::erf(std::sqrt(n_slices / 6.0)) / (n_slices - 1);

        std::vector<double> z, w;
        for (int k = n_slices / 2; k > -(n_slices / 2) - (1 - m); --k) {
            z.push_back((2 * k - m) * scale);
        }
        double w_sum = 0.0;
        for (double const zk : z) {
            w.push_back(std::exp(-0.5 * zk * zk));
            w_sum += w.back();
        }
        for (double & wk : w) { wk /= w_sum; }

        double const dz = z[0] - z[1];
        std::vector<double> edges;
        for (double const zk : z) { edges.push_back(zk + 0.5 * dz); }
        edges.push_back(z.back() - 0.5 * dz);
        return {std::move(z), std::move(w), std::move(edges)};
    }

    /** Iterative slicing between uniform bin and uniform charge (port of TempSlicer.shatilov) */
    inline GaussianSlices shatilov_slices (int const n_slices)
    {
        std::size_t const n = n_slices;
        std::vector<double> z(n, 0.0), w(n, 0.0), l(n + 1, 0.0);
        int const half = (n_slices + 1) / 2;
        bool const n_odd = n_slices % 2;

        for (int j = 0; j < half; ++j) { w[j] = 1.0 / n_slices; }
        l[0] = -5.0;  // leftmost bin edge
        int const k_max = std::min(1000, 20 * n_slices);  // iterations

        for (int i = 0; i <= k_max; ++i) {
            double w_k_sum = 0.0;
            double rho_upper = 0.0;

            for (int j = 0; j < half; ++j) {
                w_k_sum += 2.0 * w[j];
                if (n_odd && j == half - 1) {
                    z[j] = 0.0;  // center bin
                } else {
                    double const rho_lower = rho_upper;
                    double const l_upper = std::sqrt(2.0) * erfinv(w_k_sum - 1.0);
                    l[j + 1] = l_upper;
                    rho_upper = rho(l_upper);
                    z[j] = (rho_upper - rho_lower) / w[j];  // center of charge
                }
                if (i < k_max) {
                    w[j] = std::exp(-0.25 * z[j] * z[j]);
                }
            }

            // renormalize the weights
            if (i < k_max) {
                double w_int = 0.0;
                for (int j = 0; j < half; ++j) { w_int += w[j]; }
                w_int = 2.0 * w_int - (n_odd ? w[half - 1] : 0.0);
                for (int j = 0; j < half; ++j) { w[j] /= w_int; }
            }
        }
        return mirror_half(std::move(z), std::move(w), std::move(l), n_slices);
    }

} // namespace bb3d_detail

    /** Slice a Gaussian bunch longitudinally (port of the Xfields TempSlicer)
     *
     * @param n_slices number of slices (positive)
     * @param mode slicing method
     * @return slice centers, weights and edges in units of sigma_z, head first
     */
    inline GaussianSlices gaussian_slicing (int const n_slices, SlicingMode const mode)
    {
        if (n_slices < 1) {
            throw std::invalid_argument("gaussian_slicing: n_slices must be a positive integer");
        }
        switch (mode) {
            case SlicingMode::unibin: return bb3d_detail::unibin_slices(n_slices);
            case SlicingMode::unicharge: return bb3d_detail::unicharge_slices(n_slices);
            case SlicingMode::shatilov: return bb3d_detail::shatilov_slices(n_slices);
        }
        throw std::invalid_argument("gaussian_slicing: unknown slicing mode");
    }

} // namespace impactx::elements

#endif // IMPACTX_ELEMENTS_HELPER_GAUSSIANSLICER_H
