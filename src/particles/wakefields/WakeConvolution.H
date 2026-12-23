/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Alex Bojanich, Chad Mitchell, Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef WAKE_CONVOLUTION_H
#define WAKE_CONVOLUTION_H

#include "particles/ImpactXParticleContainer.H"
#include "InterpolateLinear1D.H"

#include <AMReX_GpuContainers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>


namespace impactx::particles::wakefields
{
    // Constants
    constexpr amrex::Real Z0 = 377;  //!< Free space impedance [Ohm]

    /** Wake function constant [unitless]
     *
     * Used in eq. (21) of:
     * K. L.F. Bane, "Short-Range Dipole Wakefields in Accelerating Structures for the NLC," SLAC-PUB-9663, 2003
     */
    constexpr amrex::Real alpha_1 = static_cast<amrex::Real>(0.4648);

    /** Step Function (Heavy-Side)
     *
     * @param s value along s [m]
     * @return returns 1 if s>0, else 0
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real
    unit_step (amrex::Real s)
    {
        using namespace amrex::literals;

        return s >= 0_rt ? 1_rt : 0_rt;
    }

    /** Alpha Function
     *
     * Eq. (21) in:
     * K. L.F. Bane, "Short-Range Dipole Wakefields in Accelerating Structures for the NLC," SLAC-PUB-9663, 2003
     *
     * @param s value along s [m]
     * @return value of alpha(s) in Eq. (21) of Bane, 2003
     */
    amrex::Real alpha (amrex::Real s);

    /** Resistive Wall Wake Function (transverse)
     *
     * Eq. (17) in:
     * K. L.F. Bane, "Short-Range Dipole Wakefields in Accelerating Structures for the NLC," SLAC-PUB-9663, 2003
     *
     * @param[in] s value along s [m]
     * @param[in] a iris radius [m]
     * @param[in] g gap [m]
     * @param[in] L period length [m]
     * @return transverse wake field [V/m/pC/mm]
     */
    amrex::Real w_t_rf (
        amrex::Real s,
        amrex::Real a,
        amrex::Real g,
        amrex::Real L
    );

    /** Resistive Wall Wake Function (longitudinal)
     *
     * Eq. (18) in:
     * K. L.F. Bane, "Short-Range Dipole Wakefields in Accelerating Structures for the NLC," SLAC-PUB-9663, 2003
     *
     * @param[in] s value along s [m]
     * @param[in] a iris radius [m]
     * @param[in] g gap [m]
     * @param[in] L period length [m]
     * @return longitudinal wake field [V/m/pC/mm]
     */
    amrex::Real w_l_rf (
        amrex::Real s,
        amrex::Real a,
        amrex::Real g,
        amrex::Real L
    );

    /** Interpolated User-Defined Wake Function
     *
     * The values are tabulated at the separations i * dz, @see elements::mixin::ShortRangeWake
     *
     * @param[in] s separation between source and test particle [m]
     * @param[in] wake_data tabulated single-particle wake function supplied by user [V/(C*m)],
     *                      positive where it decelerates a trailing particle
     * @param[in] n_data number of tabulated values in wake_data, at least two
     * @param[in] dz spacing of the tabulated values [m]
     * @return value wake function [V/(C*m)], zero outside the tabulated range
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real
    w_user (
        amrex::Real s,
        amrex::Real const * wake_data,
        int const n_data,
        amrex::Real const dz
    )
    {
        using namespace amrex::literals;

        // outside the tabulated range the wake function is not defined: it is taken as zero
        if (s < 0_rt || s > static_cast<amrex::Real>(n_data - 1) * dz) { return 0_rt; }

        return InterpolateLinear1D(s, wake_data, n_data, 0_rt, 1_rt / dz);
    }

    /** CSR Wake Function
     *
     * Kernel of the 1D ultrarelativistic steady-state CSR force, Eq. (19) in:
     * E.L. Saldin et al., "On the coherent radiation of an electron bunch moving in an arc of a circle",
     * NIMA Volume 398, Issues 2–3, Pages 373-394, 21 October (1997)
     * https://doi.org/10.1016/S0168-9002(97)00822-X
     *
     * The longitudinal force on a test particle is the convolution of this kernel with the slope
     * d lambda / ds' of the line density of the source particles. The kernel between a source and
     * a test particle of one elementary charge each is -kappa (s - s')^(-1/3), with
     * kappa = 2 q_e^2 / (4 pi epsilon_0 3^(1/3) R^(2/3)), for a source behind the test particle,
     * and zero for a source ahead of it. It is averaged over [s - bin_size/2, s + bin_size/2].
     *
     * @param[in] s separation s - s' of the test particle and the source along the direction of
     *              motion [m], positive for a source behind the test particle
     * @param[in] R bend radius [m]
     * @param[in] bin_size longitudinal bin size [m]
     * @return kernel averaged over the bin [V*C]=[J]
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real
    w_l_csr (
        amrex::Real s,
        amrex::Real R,
        amrex::Real const bin_size
    )
    {
        using namespace amrex::literals;
        using amrex::Math::powi;

        amrex::Real const rc = powi<2>(ablastr::constant::SI::q_e) / (4_rt * ablastr::constant::math::pi * ablastr::constant::SI::epsilon_0 * ablastr::constant::SI::m_e * powi<2>(ablastr::constant::SI::c));
        constexpr amrex::Real inv_three_pow_third = 0.6933612743506348;  // 3^(-1/3)
        amrex::Real const kappa = (2_rt * rc * ablastr::constant::SI::m_e * powi<2>(ablastr::constant::SI::c)) * inv_three_pow_third / std::pow(R, 2_rt/3_rt);

        return -3_rt/2_rt * kappa / bin_size * (unit_step(s + bin_size / 2_rt) * std::pow(std::abs(s + bin_size / 2_rt), 2_rt/3_rt) - unit_step(s - bin_size / 2_rt) * std::pow(std::abs(s - bin_size / 2_rt), 2_rt/3_rt));
    }

    /** Perform FFT-based convolution
     *
     * @param[in] beam_profile_slope derivative of the line density along s that the wake function
     *                               acts on [1/m^2]: for the CSR wake function w_l_csr, between
     *                               two elementary charges, (q/e)^2 times the derivative of the
     *                               number density of particles with the charge q; for a
     *                               user-tabulated wake function, the line density itself
     * @param[in] wake_func wake function along s [J] (before convolution) [N] (after convolution)
     * @param[in] delta_t size of a bin in wake_func [m]
     * @return FFT convolution of beam_profile_slope & wake_func (N = len(beam_profile_slope) = len(wake_func)/2)
     */
    amrex::Gpu::DeviceVector<amrex::Real>
    convolve_fft (
        amrex::Gpu::DeviceVector<amrex::Real> const & beam_profile_slope,
        amrex::Gpu::DeviceVector<amrex::Real> const & wake_func,
        amrex::Real delta_t
    );

} // namespace impactx::particles::wakefields

#endif // WAKE_CONVOLUTION_H
