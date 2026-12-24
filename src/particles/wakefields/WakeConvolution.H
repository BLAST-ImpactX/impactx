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

    /** Root-finding for finite-gamma steady-state CSR calculation
     *
     * This function evaluates the root of Eq. (33) of:
     * E.L. Saldin et al., "On the coherent radiation of an electron bunch moving in an arc of a circle",
     * NiMA Volume 398, Issues 2–3, Pages 373-394, 21 October (1997)
     * https://doi.org/10.1016/S0168-9002(97)00822-X
     *
     * @param[in] zeta scaled separation between source and test particle [dimensionless]
     * @return root u
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real u_csr_root_caseB (
        amrex::Real zeta
    )
    {
        using namespace amrex::literals;
        using amrex::Math::powi;

        // The root is u = 2^(2/3) * (a - b), with a^3 = radical + 3 * zeta, b^3 = radical - 3 * zeta
        // and a * b = 2^(2/3). Both b^3 for large zeta and a - b for small zeta subtract nearly
        // equal numbers. This form avoids both, with a - b = (a^3 - b^3) / (a^2 + a * b + b^2).
        amrex::Real const radical = std::sqrt(4_rt + 9_rt * powi<2>(zeta));
        amrex::Real const ab = std::pow(2_rt, 2_rt / 3_rt);
        amrex::Real const a = std::pow(radical + 3_rt * zeta, 1_rt / 3_rt);
        amrex::Real const b = ab / a;

        return 6_rt * ab * zeta / (powi<2>(a) + ab + powi<2>(b));
    }

    /** Interpolated User-Defined Wake Function
     *
     * The values are tabulated at the separations wake_separation,
     * @see elements::mixin::ShortRangeWake
     *
     * @param[in] s separation between source and test particle [m]
     * @param[in] wake_separation strictly increasing separations of the tabulated values [m]
     * @param[in] wake_data tabulated single-particle wake function supplied by user [V/(C*m)],
     *                      positive where it decelerates a trailing particle
     * @param[in] n_data number of tabulated values in wake_separation and wake_data, at least two
     * @return value wake function [V/(C*m)], interpolated linearly between the tabulated
     *         values and zero outside the tabulated range
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real
    w_user (
        amrex::Real s,
        amrex::Real const * wake_separation,
        amrex::Real const * wake_data,
        int const n_data
    )
    {
        // outside the tabulated range the wake function is not defined: it is taken as zero
        return InterpolateLinear1D<BoundaryCondition::ZeroValue>(s, wake_separation, wake_data, n_data);
    }

    /** CSR Wake Function (Steady-State, Ultrarelativistic Model)
     *
     * The wake between a source and a test particle of one elementary charge each.
     *
     * Eq. (19) in:
     * E.L. Saldin et al., "On the coherent radiation of an electron bunch moving in an arc of a circle",
     * NiMA Volume 398, Issues 2–3, Pages 373-394, 21 October (1997)
     * https://doi.org/10.1016/S0168-9002(97)00822-X
     *
     * @param[in] s separation between source point and observation point [m]
     * @param[in] R bend radius [m]
     * @param[in] bin_size longitudinal bin size [m]
     * @return integrated single-particle wake function in [V*C]=[J]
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
        amrex::Real const kappa = (2_rt * rc * ablastr::constant::SI::m_e * powi<2>(ablastr::constant::SI::c)) / std::pow(3_rt, 1_rt/3_rt) / std::pow(R, 2_rt/3_rt);

        return -3_rt/2_rt * kappa / bin_size * (unit_step(s + bin_size / 2_rt) * std::pow(std::abs(s + bin_size / 2_rt), 2_rt/3_rt) - unit_step(s - bin_size / 2_rt) * std::pow(std::abs(s - bin_size / 2_rt), 2_rt/3_rt));
    }

    /** CSR Wake Function (Steady-State, Model for Finite Gamma)
     *
     * The wake between a source and a test particle of one elementary charge each, integrated over
     * the separations s - bin_size/2 to s + bin_size/2. Zero for negative separations.
     *
     * Unlike w_l_csr, this is not divided by bin_size, and it acts on the line density and not on
     * its derivative.
     *
     * The finite-gamma steady-state integrated CSR wake function from Eq. (15b) of:
     *
     * C. Mitchell, J. Qiang, R. Ryne, "A fast method for computing 1-D wakefields due to coherent synchrotron radiation",
     * NiMA Volume 715, Pages 119-125, 1 July (2013)
     * https://doi.org/10.1016/j.nima.2013.03.013
     *
     * @param[in] s separation between source point and observation point [m]
     * @param[in] R bend radius [m]
     * @param[in] gamma design value of relativistic gamma
     * @param[in] bin_size longitudinal bin size [m]
     * @return integrated single-particle wake function in [V*C]=[J], positive where it decelerates
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real
    w_l_csr_caseB (
        amrex::Real s,
        amrex::Real R,
        amrex::Real gamma,
        amrex::Real const bin_size
    )
    {
        using namespace amrex::literals;
        using amrex::Math::powi;

        amrex::Real const rc = powi<2>(ablastr::constant::SI::q_e) / (4_rt * ablastr::constant::math::pi * ablastr::constant::SI::epsilon_0 * ablastr::constant::SI::m_e * powi<2>(ablastr::constant::SI::c));
        amrex::Real const Erest = ablastr::constant::SI::m_e * powi<2>(ablastr::constant::SI::c);

        amrex::Real const s1 = s - bin_size / 2_rt;
        amrex::Real const s2 = s + bin_size / 2_rt;

        amrex::Real const zeta1 = (s1 > 0_rt)? s1 * powi<3>(gamma) / R : 0_rt;
        amrex::Real const zeta2 = (s2 > 0_rt)? s2 * powi<3>(gamma) / R : 0_rt;
        amrex::Real const u1 = u_csr_root_caseB(zeta1);
        amrex::Real const u2 = u_csr_root_caseB(zeta2);

        amrex::Real Icsr1_dimensionless = -4_rt * u1 * (powi<2>(u1)+8_rt) / ((powi<2>(u1)+4_rt)*(powi<2>(u1)+12_rt));
        amrex::Real Icsr2_dimensionless = -4_rt * u2 * (powi<2>(u2)+8_rt) / ((powi<2>(u2)+4_rt)*(powi<2>(u2)+12_rt));

        return (gamma * Erest * rc / R) * (Icsr1_dimensionless - Icsr2_dimensionless);
    }

    /** Perform FFT-based convolution
     *
     * @param[in] beam_profile_slope derivative of the line density along s that the wake function
     *                               acts on [1/m^2]: for the CSR wake function w_l_csr, between
     *                               two elementary charges, (q/e)^2 times the derivative of the
     *                               number density of particles with the charge q; for
     *                               w_l_csr_caseB and a user-tabulated wake function, the line
     *                               density itself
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
