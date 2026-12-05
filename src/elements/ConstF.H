/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Chad Mitchell, Axel Huebl, Kyrre Sjobak
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_CONSTF_H
#define IMPACTX_CONSTF_H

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

namespace impactx::elements
{
    struct ConstFGPU
    : public mixin::BeamOptic<ConstFGPU>,
      public mixin::LinearTransport<ConstFGPU>,
      public mixin::Thick,
      public mixin::Alignment,
      public mixin::PipeAperture,
      public mixin::SpinTransport,
      public mixin::NoFinalize,
#ifdef ImpactX_ADJOINT
      // a light kernel: on GPU, summing the parameter gradients in the fused
      // backward kernel is faster than a separate reduction
      public mixin::Adjoint<ConstFGPU, mixin::AdjointReduction::fused>,
#endif
      public amrex::simd::Vectorized<amrex::simd::native_simd_size_particlereal>
    {
        static constexpr auto type = "ConstF";
        using PType = ImpactXParticleContainer::ParticleType;

        /** A linear Constant Focusing element
         *
         * @param ds Segment length in m.
         * @param kx Focusing strength for x in 1/m.
         * @param ky Focusing strength for y in 1/m.
         * @param kt Focusing strength for t in 1/m.
         * @param dx horizontal translation error in m
         * @param dy vertical translation error in m
         * @param rotation_degree rotation error in the transverse plane [degrees]
         * @param aperture_x horizontal half-aperture in m
         * @param aperture_y vertical half-aperture in m
         * @param nslice number of slices used for the application of space charge
         */
        ConstFGPU (
            amrex::ParticleReal ds,
            amrex::ParticleReal kx,
            amrex::ParticleReal ky,
            amrex::ParticleReal kt,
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
          m_kx(kx), m_ky(ky), m_kt(kt)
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
            amrex::ParticleReal const slice_ds = m_ds / nslice();

            // find beta*gamma^2
            amrex::ParticleReal const betgam2 = powi<2>(refpart.pt) - 1.0_prt;

            if (m_kt < 0_prt)
            {
                throw std::invalid_argument(std::string(type) + ": must have kt >= 0!");
            }

            // Note: The convention here is m_kx[1/m] = sign(k)*sqrt(abs(k))
            // while k[1/m^2] = m_kx*abs(m_kx) is in the usual quadrupole-like convention.
            // Each plane is the harmonic block [[C, s*S], [-k*s*S, C]] with the
            // focusing functions C, S of z = k * s^2 (k > 0 focusing, k < 0
            // defocusing, k = 0 drift; see quad_functions), with s = slice_ds.
            amrex::ParticleReal const kx2 = m_kx * std::abs(m_kx);
            amrex::ParticleReal const ky2 = m_ky * std::abs(m_ky);
            amrex::ParticleReal const kt2 = powi<2>(m_kt);
            auto const fx = quad_functions(kx2 * powi<2>(slice_ds));
            auto const fy = quad_functions(ky2 * powi<2>(slice_ds));
            auto const ft = quad_functions(kt2 * powi<2>(slice_ds));

            m_cos_kxds = fx.C;
            m_const_x  = -kx2 * slice_ds * fx.S;
            m_sincx    = slice_ds * fx.S;

            m_cos_kyds = fy.C;
            m_const_y  = -ky2 * slice_ds * fy.S;
            m_sincy    = slice_ds * fy.S;

            m_cos_ktds = ft.C;
            // In SP, this O(beta*gamma^2) coefficient pairs with the inverse-scaled term below.
            m_const_t = -kt2 * betgam2 * slice_ds * ft.S;
            // In SP, the longitudinal (t, pt) block is the numerically sensitive part of ConstF.
            m_const_pt = slice_ds * ft.S / betgam2;
        }

        /** This pushes a single particle, relative to the reference particle
         *
         * The @see compute_constants method must be called before pushing particles through this operator.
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
            T_Real & AMREX_RESTRICT pt,
            [[maybe_unused]] T_IdCpu const & AMREX_RESTRICT idcpu,
            [[maybe_unused]] RefPart const & AMREX_RESTRICT refpart
        ) const
        {
            using namespace amrex::literals; // for _rt and _prt

            // initialize output values
            T_Real xout = x;
            T_Real yout = y;
            T_Real tout = t;
            T_Real pxout = px;
            T_Real pyout = py;
            T_Real ptout = pt;

            // advance position and momentum
            xout = m_cos_kxds * x + m_sincx    * px;
            pxout = m_const_x * x + m_cos_kxds * px;

            yout = m_cos_kyds * y + m_sincy    * py;
            pyout = m_const_y * y + m_cos_kyds * py;

            tout = m_cos_ktds * t + m_const_pt * pt;
            ptout = m_const_t * t + m_cos_ktds * pt;

            // assign updated values
            x = xout;
            y = yout;
            t = tout;
            px = pxout;
            py = pyout;
            pt = ptout;
        }

        /** This pushes the reference particle.
         *
         * @param[in,out] refpart reference particle
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void operator() (RefPart & AMREX_RESTRICT refpart) const {

            using namespace amrex::literals; // for _rt and _prt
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
            refpart.x = x + step*px;
            refpart.y = y + step*py;
            refpart.z = z + step*pz;
            refpart.t = t - step*pt;

            // advance integrated path length
            refpart.s = s + slice_ds;

        }

        /** This operator pushes the particle spin and phase space.
         *
         * Note: the spin is unaffected by this element.
         *
         * @param x particle position in x
         * @param y particle position in y
         * @param t particle position in t
         * @param px particle momentum in x
         * @param py particle momentum in y
         * @param pt particle momentum in t
         * @param sx particle spin x-component (unused)
         * @param sy particle spin y-component (unused)
         * @param sz particle spin z-component (unused)
         * @param idcpu particle global index
         * @param refpart reference particle (unused)
         */
        template<typename T_Real=amrex::ParticleReal, typename T_IdCpu=uint64_t>
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void spin_and_phasespace_push (
            T_Real & AMREX_RESTRICT x,
            T_Real & AMREX_RESTRICT y,
            T_Real & AMREX_RESTRICT t,
            T_Real & AMREX_RESTRICT px,
            T_Real & AMREX_RESTRICT py,
            T_Real & AMREX_RESTRICT pt,
            [[maybe_unused]] T_Real const & AMREX_RESTRICT sx,
            [[maybe_unused]] T_Real const & AMREX_RESTRICT sy,
            [[maybe_unused]] T_Real const & AMREX_RESTRICT sz,
            T_IdCpu const & AMREX_RESTRICT idcpu,
            RefPart const & AMREX_RESTRICT refpart
        ) const
        {
            // spin is unaffected

            // phase space push
            (*this)(x, y, t, px, py, pt, idcpu, refpart);
        }

        /** This pushes the covariance matrix. */
        using LinearTransport::operator();

        /** This function returns the linear transport map.
         *
         * @returns 6x6 transport matrix
         */
        AMREX_GPU_HOST AMREX_FORCE_INLINE
        Map6x6
        transport_map ([[maybe_unused]] RefPart const & AMREX_RESTRICT refpart) const
        {
            using namespace amrex::literals; // for _rt and _prt
            using amrex::Math::powi;

            // length of the current slice
            amrex::ParticleReal const slice_ds = m_ds / nslice();

            // find beta*gamma^2
            amrex::ParticleReal const betgam2 = powi<2>(refpart.pt) - 1.0_prt;

            if (m_kt < 0_prt) {
                throw std::invalid_argument(std::string(type) + ": must have kt >= 0!");
            }

            // focusing functions of each plane, see compute_constants()
            amrex::ParticleReal const kx2 = m_kx * std::abs(m_kx);
            amrex::ParticleReal const ky2 = m_ky * std::abs(m_ky);
            amrex::ParticleReal const kt2 = powi<2>(m_kt);
            auto const fx = quad_functions(kx2 * powi<2>(slice_ds));
            auto const fy = quad_functions(ky2 * powi<2>(slice_ds));
            auto const ft = quad_functions(kt2 * powi<2>(slice_ds));

            // assign linear map matrix elements
            Map6x6 R = Map6x6::Identity();

            R(1,1) = fx.C;
            R(1,2) = slice_ds * fx.S;
            R(2,1) = -kx2 * slice_ds * fx.S;
            R(2,2) = fx.C;

            R(3,3) = fy.C;
            R(3,4) = slice_ds * fy.S;
            R(4,3) = -ky2 * slice_ds * fy.S;
            R(4,4) = fy.C;

            R(5,5) = ft.C;
            R(5,6) = slice_ds * ft.S / betgam2;
            R(6,5) = -kt2 * betgam2 * slice_ds * ft.S;
            R(6,6) = ft.C;

            // apply the transverse rotation (roll) alignment error
            return rotate_aligned_map(R);
        }

        amrex::ParticleReal m_kx; //! focusing x strength in 1/m
        amrex::ParticleReal m_ky; //! focusing y strength in 1/m
        amrex::ParticleReal m_kt; //! focusing t strength in 1/m

#ifdef ImpactX_ADJOINT
        /** Differentiable float parameters, in grad_* order (autograd glue). */
        static constexpr std::array<char const *, 4> adjoint_param_names = {"ds", "kx", "ky", "kt"};
        IMPACTX_DECLARE_ADJOINT_MEMBERS(ConstFGPU)
#endif // ImpactX_ADJOINT

      private:
        // constants that are independent of the individually tracked particle,
        // see: compute_constants() to refresh
        amrex::ParticleReal m_sincx, m_sincy;
        amrex::ParticleReal m_const_x, m_const_y, m_const_t, m_const_pt;
        amrex::ParticleReal m_cos_kxds, m_cos_kyds, m_cos_ktds;
    };

    /** ConstF: GPU state plus common host-only metadata */
    using ConstF = Element<ConstFGPU>;

} // namespace impactx

// auto-generated per-element VJP definitions (guarded by ImpactX_ADJOINT inside)
#include "ConstF_adjoint.H"

IMPACTX_PUSH_EXTERN_TEMPLATE(impactx::elements::ConstFGPU)

#endif // IMPACTX_CONSTF_H
