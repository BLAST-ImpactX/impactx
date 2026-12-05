/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Chad Mitchell, Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_CHRQUAD_H
#define IMPACTX_CHRQUAD_H

#include "particles/ImpactXParticleContainer.H"
#include "mixin/gpuelement.H"
#include "mixin/adjoint.H"
#include "mixin/alignment.H"
#include "mixin/pipeaperture.H"
#include "mixin/beamoptic.H"
#include "mixin/thick.H"
#include "mixin/lineartransport.H"
#include "mixin/quad_functions.H"
#include "mixin/spintransport.H"
#include "mixin/nofinalize.H"

#include <AMReX_Extension.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>
#include <AMReX_SIMD.H>

#include <array>
#include <cmath>
#include <stdexcept>
#include <type_traits>

namespace impactx::elements
{
    struct ChrQuadGPU
    : public mixin::BeamOptic<ChrQuadGPU>,
      public mixin::LinearTransport<ChrQuadGPU>,
      public mixin::Thick,
      public mixin::Alignment,
      public mixin::PipeAperture,
      public mixin::SpinTransport,
      public mixin::NoFinalize,
#ifdef ImpactX_ADJOINT
      // on GPU, summing the parameter gradients in the fused backward kernel is faster
      // than a separate reduction in single precision; in double precision, the sums
      // add registers to this heavy kernel and lower its occupancy, which is slower
      public mixin::Adjoint<ChrQuadGPU, std::is_same_v<amrex::ParticleReal, float>
                                        ? mixin::AdjointReduction::fused
                                        : mixin::AdjointReduction::separate>,
#endif
      public amrex::simd::Vectorized<amrex::simd::native_simd_size_particlereal>
    {
        static constexpr auto type = "ChrQuad";
        using PType = ImpactXParticleContainer::ParticleType;

        static constexpr int DEFAULT_unit = 0;

        /** A Quadrupole magnet with chromatic focusing
         *
         * The Hamiltonian is expanded through second order in the
         * transverse variables (x,px,y,py), with the exact pt dependence retained.
         *
         * @param ds Segment length in m.
         * @param k  Quadrupole strength in m^(-2) (MADX convention)
         *           = (gradient in T/m) / (rigidity in T-m)
         *        OR Quadrupole strength in T/m (MaryLie convention)
         *           k > 0 horizontal focusing
         *           k < 0 horizontal defocusing
         * @param unit  Unit specification
         *           unit = 0 MADX convention (default)
         *           unit = 1 MaryLie convention
         * @param dx horizontal translation error in m
         * @param dy vertical translation error in m
         * @param rotation_degree rotation error in the transverse plane [degrees]
         * @param aperture_x horizontal half-aperture in m
         * @param aperture_y vertical half-aperture in m
         * @param nslice number of slices used for the application of space charge
         */
        ChrQuadGPU (
            amrex::ParticleReal ds,
            amrex::ParticleReal k,
            int unit = DEFAULT_unit,
            amrex::ParticleReal dx = DEFAULT_dx,
            amrex::ParticleReal dy = DEFAULT_dy,
            amrex::ParticleReal rotation_degree = DEFAULT_rotation_degree,
            amrex::ParticleReal aperture_x = DEFAULT_aperture_x,
            amrex::ParticleReal aperture_y = DEFAULT_aperture_y,
            int nslice = DEFAULT_nslice
        )
        : Thick(ds, nslice),
          Alignment(dx, dy, rotation_degree),
          PipeAperture(aperture_x, aperture_y),
          m_k(k), m_unit(unit)
        {
        }

        /** Reverse the element (negate ds) */
        void reverse () { Thick::reverse(); }

        /** Push all particles */
        using BeamOptic::operator();

        /** Compute and cache the constants for the push.
         *
         * In particular, used to pre-compute and cache variables that are
         * independent of the individually tracked particle.
         *
         * @param refpart reference particle
         */
        void compute_constants (RefPart const & refpart)
        {
            using namespace amrex::literals; // for _rt and _prt
            using amrex::Math::powi;

            Alignment::compute_constants(refpart);

            // length of the current slice
            m_slice_ds = m_ds / nslice();

            // access reference particle values to find beta
            m_beta = refpart.beta();

            // normalize quad units to MAD-X convention if needed
            m_g = m_unit == 1 ? m_k / refpart.rigidity_Tm() : m_k;
        }

        /** This is a chrquad functor, so that a variable of this type can be used like a chrquad function.
         *
         * @param x particle position in x
         * @param y particle position in y
         * @param t particle position in t
         * @param px particle momentum in x
         * @param py particle momentum in y
         * @param pt particle momentum in t
         * @param idcpu particle global index
         * @param refpart reference particle (unused)
         */
        template<typename T_Real=amrex::ParticleReal, typename T_IdCpu=uint64_t>
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void operator() (
            T_Real & AMREX_RESTRICT x,
            T_Real & AMREX_RESTRICT y,
            T_Real & AMREX_RESTRICT t,
            T_Real & AMREX_RESTRICT px,
            T_Real & AMREX_RESTRICT py,
            T_Real const & AMREX_RESTRICT pt,
            [[maybe_unused]] T_IdCpu const & AMREX_RESTRICT idcpu,
            [[maybe_unused]] RefPart const & AMREX_RESTRICT refpart
        ) const
        {
            using namespace amrex::literals; // for _rt and _prt
            using amrex::Math::powi;
            using namespace std; // for cmath(float)

            // access input values
            T_Real const xin = x;
            T_Real const yin = y;
            T_Real const tin = t;
            T_Real const pxin = px;
            T_Real const pyin = py;

            // compute particle momentum deviation delta + 1
            T_Real const delta1 = sqrt(1_prt - 2_prt * pt / m_beta + powi<2>(pt));
            T_Real const inv_delta1 = 1_prt / delta1;
            T_Real const delta = delta1 - 1_prt;

            // Chromatic focusing strengths of the x and y planes, m_g/delta1 and
            // -m_g/delta1 (> 0 focusing, < 0 defocusing, 0 drift), and the focusing
            // functions C, S of z = strength * slice_ds^2 of each plane (see
            // quad_functions). The strength depends on the particle's delta1, so
            // unlike in our linear Quad, the map cannot be cached in compute_constants.
            T_Real const kx = m_g * inv_delta1;
            T_Real const ky = -kx;
            T_Real const zx = kx * powi<2>(m_slice_ds);
            T_Real const zy = ky * powi<2>(m_slice_ds);
            auto const fx = quad_functions(zx);
            auto const fy = quad_functions(zy);

            // advance transverse position and momentum
            x  = fx.C * xin + m_slice_ds * fx.S * inv_delta1 * pxin;
            px = -m_g * m_slice_ds * fx.S * xin + fx.C * pxin;
            y  = fy.C * yin + m_slice_ds * fy.S * inv_delta1 * pyin;
            py = m_g * m_slice_ds * fy.S * yin + fy.C * pyin;

            // the corresponding symplectic update to t
            T_Real const term = pt + delta / m_beta;
            T_Real const t0 = tin - term * m_slice_ds * inv_delta1;

            // Per plane, the t update needs the focusing functions at 4z (double the
            // phase advance), from those at z: S(4z) = S C and 1 - C(4z) = 2 z S^2.
            // The strengths times delta1^2 are m_g*delta1 (x) and -m_g*delta1 (y).
            T_Real const s4x = fx.S * fx.C;
            T_Real const s4y = fy.S * fy.C;
            T_Real const dtx = 2_prt * zx * powi<2>(fx.S) * xin * pxin * delta1
                - m_slice_ds * powi<2>(pxin) * (1_prt + s4x)
                - m_slice_ds * powi<2>(xin) * m_g * delta1 * (1_prt - s4x);
            T_Real const dty = 2_prt * zy * powi<2>(fy.S) * yin * pyin * delta1
                - m_slice_ds * powi<2>(pyin) * (1_prt + s4y)
                + m_slice_ds * powi<2>(yin) * m_g * delta1 * (1_prt - s4y);
            t = t0 + (-1_prt + m_beta * pt) / (4_prt * m_beta) * powi<3>(inv_delta1)
                     * (dtx + dty);
            // pt is unchanged
        }

        /** This pushes the reference particle.
         *
         * @param[in,out] refpart reference particle
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void operator() (RefPart & AMREX_RESTRICT refpart) const
        {
            using namespace amrex::literals;  // for _rt and _prt
            using amrex::Math::powi;

            // assign input reference particle values
            amrex::ParticleReal const x = refpart.x;
            amrex::ParticleReal const px = refpart.px;
            amrex::ParticleReal const y = refpart.y;
            amrex::ParticleReal const py = refpart.py;
            amrex::ParticleReal const z = refpart.z;
            amrex::ParticleReal const pz = refpart.pz;
            amrex::ParticleReal const t = refpart.t;
            amrex::ParticleReal const pt = refpart.pt;
            amrex::ParticleReal const s = refpart.s;

            // length of the current slice
            amrex::ParticleReal const slice_ds = m_ds / nslice();

            // assign intermediate parameter
            amrex::ParticleReal const step = slice_ds / std::sqrt(powi<2>(pt) - 1.0_prt);

            // advance position and momentum (straight element)
            refpart.x = x + step * px;
            refpart.y = y + step * py;
            refpart.z = z + step * pz;
            refpart.t = t - step * pt;

            // advance integrated path length
            refpart.s = s + slice_ds;
        }

        /** This operator pushes the particle spin.
         *
         * @param x particle position in x
         * @param y particle position in y
         * @param t particle position in t
         * @param px particle momentum in x
         * @param py particle momentum in y
         * @param pt particle momentum in t
         * @param sx particle spin x-component
         * @param sy particle spin y-component
         * @param sz particle spin z-component
         * @param idcpu particle global index
         * @param refpart reference particle
         */
        template<typename T_Real=amrex::ParticleReal, typename T_IdCpu=uint64_t>
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void spin_and_phasespace_push (
            T_Real & AMREX_RESTRICT x,
            T_Real & AMREX_RESTRICT y,
            T_Real & AMREX_RESTRICT t,
            T_Real & AMREX_RESTRICT px,
            T_Real & AMREX_RESTRICT py,
            T_Real const & AMREX_RESTRICT pt,
            T_Real & AMREX_RESTRICT sx,
            T_Real & AMREX_RESTRICT sy,
            T_Real & AMREX_RESTRICT sz,
            T_IdCpu const & AMREX_RESTRICT idcpu,
            RefPart const & AMREX_RESTRICT refpart
        ) const
        {
            using namespace amrex::literals;  // for _rt and _prt
            using amrex::Math::powi;
            using namespace std;  // for cmath(float)

            // compute particle momentum deviation delta + 1
            T_Real const delta1 = sqrt(1_prt - 2_prt * pt / m_beta + powi<2>(pt));
            T_Real const inv_delta1 = 1_prt / delta1;

            // compute particle relativistic gamma
            T_Real const gamma = refpart.gamma() * (1_prt - m_beta * pt);
            T_Real const gyro_const = 1_prt + refpart.gyromagnetic_anomaly * gamma;

            // chromatic focusing strengths and focusing functions of the x and y
            // planes, see operator()
            T_Real const kx = m_g * inv_delta1;
            T_Real const ky = -kx;
            T_Real const zx = kx * powi<2>(m_slice_ds);
            T_Real const zy = ky * powi<2>(m_slice_ds);
            auto const fx = quad_functions(zx);
            auto const fy = quad_functions(zy);

            // the axis-angle vector
            T_Real const lambdax = gyro_const * (
                py * inv_delta1 * (1_prt - fy.C) + y * ky * m_slice_ds * fy.S);
            T_Real const lambday = -gyro_const * (
                px * inv_delta1 * (1_prt - fx.C) + x * kx * m_slice_ds * fx.S);
            T_Real const lambdaz = 0_prt;

            // push the spin vector using the generator just determined
            rotate_spin(lambdax, lambday, lambdaz, sx, sy, sz);

            // phase space push
            (*this)(x, y, t, px, py, pt, idcpu, refpart);
        }

        /** This pushes the covariance matrix. */
        using LinearTransport::operator();

        /** This function returns the linear transport map.
         *
         * @param[in] refpart reference particle
         * @returns 6x6 transport matrix
         */
        AMREX_GPU_HOST AMREX_FORCE_INLINE
        Map6x6
        transport_map (RefPart const & AMREX_RESTRICT refpart) const
        {
            using namespace amrex::literals; // for _rt and _prt
            using amrex::Math::powi;

            // length of the current slice
            amrex::ParticleReal const slice_ds = m_ds / nslice();

            // access reference particle values to find beta*gamma^2
            amrex::ParticleReal const pt_ref = refpart.pt;
            amrex::ParticleReal const betgam2 = powi<2>(pt_ref) - 1_prt;

            // normalize quad units to MAD-X convention if needed
            amrex::ParticleReal const g = m_unit == 1 ? m_k / refpart.rigidity_Tm() : m_k;

            // focusing functions of the x and y planes (strengths g and -g)
            amrex::ParticleReal const zx = g * powi<2>(slice_ds);
            amrex::ParticleReal const zy = -g * powi<2>(slice_ds);
            auto const fx = quad_functions(zx);
            auto const fy = quad_functions(zy);

            // initialize linear map matrix elements
            Map6x6 R = Map6x6::Identity();

            R(1,1) = fx.C;
            R(1,2) = slice_ds * fx.S;
            R(2,1) = -g * slice_ds * fx.S;
            R(2,2) = fx.C;
            R(3,3) = fy.C;
            R(3,4) = slice_ds * fy.S;
            R(4,3) = g * slice_ds * fy.S;
            R(4,4) = fy.C;
            R(5,6) = slice_ds / betgam2;

            // apply the transverse rotation (roll) alignment error
            return rotate_aligned_map(R);
        }

        amrex::ParticleReal m_k; //! quadrupole strength in 1/m^2 (or T/m)
        int m_unit; //! unit specification for quad strength

#ifdef ImpactX_ADJOINT
        /** Differentiable float parameters, in grad_* order (autograd glue). */
        static constexpr std::array<char const *, 2> adjoint_param_names = {"ds", "k"};
        IMPACTX_DECLARE_ADJOINT_MEMBERS(ChrQuadGPU)
#endif // ImpactX_ADJOINT

      private:
        // constants that are independent of the individually tracked particle,
        // see: compute_constants() to refresh
        amrex::ParticleReal m_slice_ds;  //! m_ds / nslice();
        amrex::ParticleReal m_beta;
        amrex::ParticleReal m_g;
    };

    /** ChrQuad: GPU state plus common host-only metadata */
    using ChrQuad = Element<ChrQuadGPU>;

} // namespace impactx

// auto-generated per-element VJP definitions (guarded by ImpactX_ADJOINT inside)
#include "ChrQuad_adjoint.H"

IMPACTX_PUSH_EXTERN_TEMPLATE(impactx::elements::ChrQuadGPU)

#endif // IMPACTX_CHRQUAD_H
