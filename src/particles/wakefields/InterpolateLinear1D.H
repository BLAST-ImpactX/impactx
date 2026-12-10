/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_PARTICLES_WAKEFIELDS_INTERPOLATE_LINEAR_1D_H
#define IMPACTX_PARTICLES_WAKEFIELDS_INTERPOLATE_LINEAR_1D_H

#include <AMReX_Algorithm.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>


namespace impactx::particles::wakefields
{
    /** Values of a linear interpolation outside of the tabulated values */
    enum class BoundaryCondition
    {
        ZeroGradient,  //!< the nearest end value
        ZeroValue  //!< zero
    };

    /** Linear weights of a position on equidistant 1D values
     *
     * Value k of values belongs to the position x_first + k / inv_dx. The position x lies between
     * the values k and k + 1: value k gets the weight 1 - w and value k + 1 the weight w.
     * Positions outside of the values are moved to the nearest end value.
     *
     * Linear interpolation (InterpolateLinear1D) and linear deposition use these weights.
     *
     * @param[in] x position
     * @param[in] num_values number of values, at least two
     * @param[in] x_first position of the first value
     * @param[in] inv_dx inverse of the distance between two values
     * @param[out] k index of the value at or below x
     * @param[out] w weight of the value k + 1, in [0, 1]
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void LinearWeights1D (
        amrex::Real x,
        int num_values,
        amrex::Real x_first,
        amrex::Real inv_dx,
        int & k,
        amrex::Real & w
    )
    {
        using namespace amrex::literals;

        amrex::Real const v = (x - x_first) * inv_dx;
        k = amrex::Clamp(static_cast<int>(amrex::Math::floor(v)), 0, num_values - 2);
        w = amrex::Clamp(v - static_cast<amrex::Real>(k), 0_rt, 1_rt);
    }

    /** Interpolate equidistant 1D values linearly to a position
     *
     * Value k of values belongs to the position x_first + k / inv_dx. Positions outside of the
     * values get the value of the boundary condition.
     *
     * @tparam BC value outside of the values: the nearest end value (ZeroGradient) or zero
     *            (ZeroValue)
     * @param[in] x position to interpolate to
     * @param[in] values equidistant values, at least two
     * @param[in] num_values number of values
     * @param[in] x_first position of the first value
     * @param[in] inv_dx inverse of the distance between two values
     * @return value at x
     */
    template <BoundaryCondition BC = BoundaryCondition::ZeroGradient>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real InterpolateLinear1D (
        amrex::Real x,
        amrex::Real const * values,
        int num_values,
        amrex::Real x_first,
        amrex::Real inv_dx
    )
    {
        using namespace amrex::literals;

        if constexpr (BC == BoundaryCondition::ZeroValue) {
            amrex::Real const v = (x - x_first) * inv_dx;
            if (v < 0_rt || v > static_cast<amrex::Real>(num_values - 1)) { return 0_rt; }
        }

        int k = 0;
        amrex::Real w = 0_rt;
        LinearWeights1D(x, num_values, x_first, inv_dx, k, w);

        return (1_rt - w) * values[k] + w * values[k + 1];
    }

    /** Interpolate tabulated 1D values linearly to a position
     *
     * Value k of values belongs to positions[k]. Positions outside of the table get the value
     * of the boundary condition.
     *
     * @tparam BC value outside of the table: the nearest end value (ZeroGradient) or zero
     *            (ZeroValue)
     * @param[in] x position to interpolate to
     * @param[in] positions strictly increasing positions of the values, at least two
     * @param[in] values values at the positions
     * @param[in] num_values number of positions and values
     * @return value at x
     */
    template <BoundaryCondition BC = BoundaryCondition::ZeroGradient>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real InterpolateLinear1D (
        amrex::Real x,
        amrex::Real const * positions,
        amrex::Real const * values,
        int num_values
    )
    {
        using namespace amrex::literals;

        if constexpr (BC == BoundaryCondition::ZeroValue) {
            if (x < positions[0] || x > positions[num_values - 1]) { return 0_rt; }
        }

        // the interval positions[k] <= x < positions[k + 1], with k in [0, num_values - 2]
        int const k = amrex::bisect(positions, 0, num_values - 1, x);
        amrex::Real const w = amrex::Clamp(
            (x - positions[k]) / (positions[k + 1] - positions[k]), 0_rt, 1_rt);

        return (1_rt - w) * values[k] + w * values[k + 1];
    }

} // namespace impactx::particles::wakefields

#endif // IMPACTX_PARTICLES_WAKEFIELDS_INTERPOLATE_LINEAR_1D_H
