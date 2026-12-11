/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Chad Mitchell, Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_SBEND_H
#define IMPACTX_SBEND_H

#include "particles/ImpactXParticleContainer.H"
#include "mixin/gpuelement.H"
#include "mixin/adjoint.H"
#include "mixin/alignment.H"
#include "mixin/pipeaperture.H"
#include "mixin/beamoptic.H"
#include "mixin/thick.H"
#include "mixin/nofinalize.H"
#include "mixin/lineartransport.H"
#include "mixin/quad_functions.H"
#include "mixin/spintransport.H"
#include "mixin/synchrotronradiation.H"

#include <AMReX_Extension.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>
#include <AMReX_SIMD.H>

#include <array>
#include <cmath>

namespace impactx::elements
{
    struct SbendGPU
    : public mixin::BeamOptic<SbendGPU>,
      public mixin::LinearTransport<SbendGPU>,
      public mixin::Thick,
      public mixin::Alignment,
      public mixin::PipeAperture,
      public mixin::SpinTransport,
      public mixin::SynchrotronRadiation,
      public mixin::NoFinalize
#ifdef ImpactX_ADJOINT
      // a light kernel: on GPU, summing the parameter gradients in the fused
      // backward kernel is faster than a separate reduction
      , public mixin::Adjoint<SbendGPU, mixin::AdjointReduction::fused>
#endif
      // At least on Intel AVX512, there is a small overhead to vectorize this element in DP, and no benefit in SP, see
      // https://github.com/BLAST-ImpactX/impactx/pull/1002
      // public amrex::simd::Vectorized<amrex::simd::native_simd_size_particlereal>
    {
        static constexpr auto type = "Sbend";
        using PType = ImpactXParticleContainer::ParticleType;

        /** An ideal sector bend
         *
         * @param ds Segment length in m.
         * @param rc Signed radius of curvature in m; 0 is a straight element.
         *           The element stores the signed curvature 1/rc (0 when straight).
         * @param dx horizontal translation error in m
         * @param dy vertical translation error in m
         * @param rotation_degree rotation error in the transverse plane [degrees]
         * @param aperture_x horizontal half-aperture in m
         * @param aperture_y vertical half-aperture in m
         * @param nslice number of slices used for the application of space charge
         */
        SbendGPU (
            amrex::ParticleReal ds,
            amrex::ParticleReal rc,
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
          m_curvature(inverse_or_zero(rc))
        {
        }

        /** 1/x, and 0 for x = 0
         *
         * Converts between the signed radius of curvature rc and the signed curvature
         * 1/rc, in either direction: a straight element has rc = 0 and curvature 0.
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        static amrex::ParticleReal
        inverse_or_zero (amrex::ParticleReal x)
        {
            using namespace amrex::literals; // for _rt and _prt

            return x == 0_prt ? 0_prt : 1_prt / x;
        }

        /** Signed radius of curvature of the reference orbit in m, 0 if straight */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        amrex::ParticleReal
        rc ([[maybe_unused]] RefPart const & refpart) const
        {
            // TODO: as in ExactSbend
            // return m_B != 0_prt ? refpart.rigidity_Tm() / m_B : m_ds / m_phi;
            return inverse_or_zero(m_curvature);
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

            // access reference particle values
            amrex::ParticleReal const ibet = 1.0_prt / refpart.beta();
            amrex::ParticleReal const ibetagam2 = 1_prt / powi<2>(refpart.beta_gamma());

            // bend angle of the slice, from the signed curvature h (0: straight)
            amrex::ParticleReal const h = m_curvature;
            amrex::ParticleReal const theta = h * slice_ds;

            // Focusing functions of the half angle (see quad_functions): with
            // z = theta^2, C(z/4) = cos(theta/2) and S(z/4) = sin(theta/2)/(theta/2).
            // They give sinc = sin(theta)/theta and vers = (1 - cos(theta))/theta^2,
            // which are smooth through the straight element (theta = 0).
            auto const half = quad_functions(powi<2>(theta) / 4_prt);
            amrex::ParticleReal const sinc = half.S * half.C;
            amrex::ParticleReal const vers = powi<2>(half.S) / 2_prt;

            // nonvanishing linear matrix elements (h = 0 is a drift)
            m_R11 = 1_prt - powi<2>(theta) * vers;
            m_R12 = slice_ds * sinc;
            m_R16 = -ibet * h * powi<2>(slice_ds) * vers;
            m_R21 = -h * theta * sinc;
            // m_R22 = m_R11
            m_R26 = -ibet * theta * sinc;
            m_R34 = slice_ds;
            // m_R51 = -m_R26
            // m_R52 = -m_R16
            // ibet^2 * sinc - 1, without the cancellation of ibet^2 - 1
            m_R56 = slice_ds * (ibetagam2 * sinc + (sinc - 1_prt));

            // access reference particle values for spin calculation
            amrex::ParticleReal G = refpart.gyromagnetic_anomaly;
            amrex::ParticleReal const gamma = refpart.gamma();
            amrex::ParticleReal const beta = refpart.beta();
            amrex::ParticleReal const gyro_const = 1_prt + G * gamma;

            // trigonometry for spin calculation
            amrex::ParticleReal const spin_ref_angle = G * gamma * theta;
            auto const [sin_Gtheta, cos_Gtheta] = amrex::Math::sincos(spin_ref_angle);

            // nonvanishing components of spin rotation at the design point
            m_lambday = -spin_ref_angle;

            // elements of the spin-orbit coupling matrix
            m_A14 = (gamma - 1_prt)/gamma * (1_prt - cos_Gtheta);
            m_A21 = -gyro_const * h * theta * sinc;
            m_A22 = -gyro_const * powi<2>(theta) * vers;
            m_A26 = -gyro_const * ibet * theta * sinc + G * beta * gamma * theta;
            m_A34 = (gamma - 1_prt)/gamma * sin_Gtheta;

        }

        /** This is a sbend functor, so that a variable of this type can be used like a sbend function.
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
            T_Real const & AMREX_RESTRICT py,
            T_Real const & AMREX_RESTRICT pt,
            [[maybe_unused]] T_IdCpu const & AMREX_RESTRICT idcpu,
            [[maybe_unused]] RefPart const & AMREX_RESTRICT refpart
        ) const
        {
            using namespace amrex::literals; // for _rt and _prt

            // initialize output values
            T_Real xout = x;
            T_Real yout = y;
            T_Real tout = t;

            // initialize output values of momenta
            T_Real pxout = px;
            // T_Real const pyout = py;
            // T_Real const ptout = pt;

            // advance position and momentum (sector bend)
            T_Real const R22 =  m_R11;
            T_Real const R51 = -m_R26;
            T_Real const R52 = -m_R16;

            xout = m_R11 * x
                 + m_R12 * px
                 + m_R16 * pt;

            pxout = m_R21 * x
                  +   R22 * px
                  + m_R26 * pt;

            yout =         y
                 + m_R34 * py;

            // pyout = py;

            tout =   R51 * x
                 +   R52 * px
                 +         t
                 + m_R56 * pt;

            // ptout = pt;

            // assign updated values
            x = xout;
            y = yout;
            t = tout;
            px = pxout;
            // py = pyout;
            // pt = ptout;
        }

        /** This pushes the reference particle.
         *
         * @param[in,out] refpart reference particle
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void operator() (RefPart & AMREX_RESTRICT refpart) const
        {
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

            // bend angle of the slice and its half-angle functions, see compute_constants
            amrex::ParticleReal const theta = m_curvature * slice_ds;
            auto const half = quad_functions(powi<2>(theta) / 4_prt);
            amrex::ParticleReal const sinc = half.S * half.C;
            amrex::ParticleReal const vers = powi<2>(half.S) / 2_prt;
            amrex::ParticleReal const sin_theta = theta * sinc;
            amrex::ParticleReal const one_minus_cos = powi<2>(theta) * vers;

            // path length per unit momentum (the drift step if straight)
            amrex::ParticleReal const step = slice_ds / std::sqrt(powi<2>(pt) - 1.0_prt);

            // advance position and momentum (bend; a drift if straight)
            refpart.px = px - px*one_minus_cos - pz*sin_theta;
            refpart.py = py;
            refpart.pz = pz - pz*one_minus_cos + px*sin_theta;
            refpart.pt = pt;

            // the position changes by sin(theta)/h and (1 - cos(theta))/h times the
            // momenta over p; with step = slice_ds/p, these are step*sinc and step*theta*vers
            refpart.x = x + step * (px*sinc - pz*theta*vers);
            refpart.y = y + step * py;
            refpart.z = z + step * (pz*sinc + px*theta*vers);
            refpart.t = t - step * pt;

            // advance integrated path length
            refpart.s = s + slice_ds;

        }

        /** This pushes the covariance matrix. */
        using LinearTransport::operator();

        /** This function returns the linear transport map.
         *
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
            amrex::ParticleReal const betgam2 = powi<2>(pt_ref) - 1.0_prt;
            amrex::ParticleReal const bet = std::sqrt(betgam2/(1.0_prt + betgam2));

            // initialize linear map matrix elements
            Map6x6 R = Map6x6::Identity();

            // bend angle of the slice and its half-angle functions, see compute_constants
            amrex::ParticleReal const h = m_curvature;
            amrex::ParticleReal const theta = h * slice_ds;
            auto const half = quad_functions(powi<2>(theta) / 4_prt);
            amrex::ParticleReal const sinc = half.S * half.C;
            amrex::ParticleReal const vers = powi<2>(half.S) / 2_prt;

            // assign linear map matrix elements (h = 0 is a drift)
            R(1,1) = 1.0_prt - powi<2>(theta) * vers;
            R(1,2) = slice_ds * sinc;
            R(1,6) = -(h / bet) * powi<2>(slice_ds) * vers;
            R(2,1) = -h * theta * sinc;
            R(2,2) = R(1,1);
            R(2,6) = -theta * sinc / bet;
            R(3,4) = slice_ds;
            R(5,1) = theta * sinc / bet;
            R(5,2) = (h / bet) * powi<2>(slice_ds) * vers;
            // 1/bet^2 * sinc - 1, without the cancellation of 1/bet^2 - 1
            R(5,6) = slice_ds * (sinc / betgam2 + (sinc - 1.0_prt));

            // apply the transverse rotation (roll) alignment error
            return rotate_aligned_map(R);
        }

        /** This operator pushes the particle spin.
         *
         * @param x particle position in x
         * @param y particle position in y
         * @param t particle position in t
         * @param px particle momentum in x
         * @param py particle momentum in y
         * @param pt particle momentum in t
         * @param idcpu particle global index
         * @param refpart reference particle (unused)
         * @param sx particle spin x-component
         * @param sy particle spin y-component
         * @param sz particle spin z-component
         */
        template<typename T_Real=amrex::ParticleReal, typename T_IdCpu=uint64_t>
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void spin_and_phasespace_push (
            T_Real & AMREX_RESTRICT x,
            T_Real & AMREX_RESTRICT y,
            T_Real & AMREX_RESTRICT t,
            T_Real & AMREX_RESTRICT px,
            T_Real const & AMREX_RESTRICT py,
            T_Real const & AMREX_RESTRICT pt,
            T_Real & AMREX_RESTRICT sx,
            T_Real & AMREX_RESTRICT sy,
            T_Real & AMREX_RESTRICT sz,
            T_IdCpu const & AMREX_RESTRICT idcpu,
            RefPart const & AMREX_RESTRICT refpart
        ) const
        {
            using namespace amrex::literals; // for _rt and _prt

            // initialize the three components of the axis-angle vector
            T_Real lambdax = 0_prt;
            T_Real lambday = 0_prt;
            T_Real lambdaz = 0_prt;

            // set the angle-axis generator based on the phase space variables
            lambdax = m_A14 * py;
            lambday = m_A21 * x + m_A22 * px + m_A26 * pt;
            lambdaz = m_A34 * py;

            // push the spin vector using the generator just determined
            rotate_spin(lambdax,lambday,lambdaz,sx,sy,sz);

            // axis-angle vector components generating the reference spin map
            lambdax = 0.0_prt;
            lambday = m_lambday;
            lambdaz = 0.0_prt;

            // push the spin vector using the generator just determined
            rotate_spin(lambdax,lambday,lambdaz,sx,sy,sz);

            // phase space push
            (*this)(x, y, t, px, py, pt, idcpu, refpart);
        }

        amrex::ParticleReal m_curvature; //! signed curvature 1/rc in 1/m (0: straight)

#ifdef ImpactX_ADJOINT
        /** Differentiable float parameters, in grad_* order (autograd glue). */
        static constexpr std::array<char const *, 2> adjoint_param_names = {"ds", "curvature"};
        IMPACTX_DECLARE_ADJOINT_MEMBERS(SbendGPU)
#endif // ImpactX_ADJOINT

      private:
        // constants that are independent of the individually tracked particle,
        // see: compute_constants() to refresh
        amrex::ParticleReal m_R11, m_R12, m_R16, m_R21, m_R26, m_R34, m_R56;
        amrex::ParticleReal m_lambday, m_A14, m_A21, m_A22, m_A26, m_A34;
    };

    /** Sbend: GPU state plus common host-only metadata */
    using Sbend = Element<SbendGPU>;

} // namespace impactx

// auto-generated per-element VJP definitions (guarded by ImpactX_ADJOINT inside)
#include "Sbend_adjoint.H"

IMPACTX_PUSH_EXTERN_TEMPLATE(impactx::elements::SbendGPU)

#endif // IMPACTX_SBEND_H
