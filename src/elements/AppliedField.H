/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Chad Mitchell, Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_APPLIED_FIELD_H
#define IMPACTX_APPLIED_FIELD_H

#include "particles/ImpactXParticleContainer.H"
#include "mixin/gpuelement.H"
#include "particles/integrators/Integrators.H"
#include "helper/Kinematics.H"
#include "helper/SampledField.H"
#include "helper/TrackedParser.H"
#include "mixin/alignment.H"
#include "mixin/beamoptic.H"
#include "mixin/lineartransport.H"
#include "mixin/pipeaperture.H"
#include "mixin/spintransport.H"
#include "mixin/thick.H"

#include <AMReX_Extension.H>
#include <AMReX_Math.H>
#include <AMReX_Parser.H>
#include <AMReX_REAL.H>
#include <AMReX_SmallMatrix.H>
#include <AMReX_Utility.H>
#include <AMReX_Vector.H>

#include <cmath>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>


namespace impactx::elements
{
    /** The prepared, resource-free pusher for a user-defined applied field.
     *
     * This is what a particle-push kernel is handed. It owns nothing: the user-defined
     * formulas reach it as compiled, non-owning executors, and the splines through the
     * samples as a non-owning view, prepared by
     * @see AppliedFieldGPU::make_particle_pusher for the lifetime of one
     * element slice.
     */
    struct AppliedFieldPusher
    : public mixin::ParticlePush<AppliedFieldPusher>,
      public mixin::Thick,
      public mixin::Alignment,
      public mixin::PipeAperture,
      public mixin::SpinTransport
    {
        static constexpr auto type = "AppliedField";
        using PType = ImpactXParticleContainer::ParticleType;

        static constexpr int DEFAULT_unit = 0;
        static constexpr amrex::ParticleReal DEFAULT_bscale = 1;
        static constexpr int DEFAULT_int_order = 2;
        static constexpr int DEFAULT_mapsteps = 10;

        /** The particle-facing configuration of a user-defined applied field
         *
         * @param ds Segment length in m.
         * @param unit  Unit specification for the field
         *           unit = 0 normalized by the magnetic rigidity (default)
         *           unit = 1 SI units
         * @param bscale scaling factor of the field
         * @param dx horizontal translation error in m
         * @param dy vertical translation error in m
         * @param rotation_degree rotation error in the transverse plane [degrees]
         * @param aperture_x horizontal half-aperture in m
         * @param aperture_y vertical half-aperture in m
         * @param int_order order used for symplectic integration (2, 4 or 6)
         * @param mapsteps number of integration steps per slice used for
         *        particle push in the applied fields
         * @param nslice number of slices used for the application of space charge
         */
        AppliedFieldPusher (
            amrex::ParticleReal ds,
            int unit,
            amrex::ParticleReal bscale,
            amrex::ParticleReal dx,
            amrex::ParticleReal dy,
            amrex::ParticleReal rotation_degree,
            amrex::ParticleReal aperture_x,
            amrex::ParticleReal aperture_y,
            int int_order,
            int mapsteps,
            int nslice
        )
          : Thick(ds, nslice),
            Alignment(dx, dy, rotation_degree),
            PipeAperture(aperture_x, aperture_y),
            m_unit(unit), m_bscale(bscale), m_int_order(int_order), m_mapsteps(mapsteps)
        {
        }

        /** Reverse the element (negate ds)
         *
         * The user-supplied field is defined in the element's
         * local frame. Reversing only negates the path-length integration
         * direction; the user is responsible for the field's z-symmetry.
         */
        void reverse () { Thick::reverse(); }

        /** Push all particles on a tile */
        using mixin::ParticlePush<AppliedFieldPusher>::operator();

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

            Alignment::compute_constants(refpart);

            // length of the current slice
            m_slice_ds = m_ds / nslice();

            // relativistic factors of the reference particle
            m_beta = refpart.beta();
            m_ibeta = 1_prt / m_beta;
            m_gamma = refpart.gamma();
            m_beta_gamma = refpart.beta_gamma();

            // scale, and normalize the vector potential if SI units are specified
            m_scale = m_unit == 1 ? m_bscale / refpart.rigidity_Tm() : m_bscale;
        }

        /** Push a single particle through this element.
         *
         * The pusher must be prepared through ``make_particle_pusher`` on the owning element
         * before particles are pushed through this operator.
         *
         * @param x particle position in x
         * @param y particle position in y
         * @param t particle position in t
         * @param px particle momentum in x
         * @param py particle momentum in y
         * @param pt particle momentum in t
         * @param idcpu particle global index
         * @param refpart reference particle
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void operator() (
            amrex::ParticleReal & AMREX_RESTRICT x,
            amrex::ParticleReal & AMREX_RESTRICT y,
            amrex::ParticleReal & AMREX_RESTRICT t,
            amrex::ParticleReal & AMREX_RESTRICT px,
            amrex::ParticleReal & AMREX_RESTRICT py,
            amrex::ParticleReal & AMREX_RESTRICT pt,
            uint64_t & AMREX_RESTRICT idcpu,
            RefPart const & AMREX_RESTRICT refpart
        ) const
        {
            using namespace amrex::literals; // for _rt and _prt

            amrex::ParticleReal const zin = z_in(refpart);
            amrex::ParticleReal const zout = zin + m_slice_ds;
            int const nsteps = m_mapsteps;

            // initialize phase space 6-vector
            amrex::SmallVector<amrex::ParticleReal, 6, 1> particle{
                x, px, y, py, t, pt
            };

            // call integrator to advance through slice; a particle it cannot advance or that
            // leaves the samples is lost
            bool const survives = integrators::symp_integrate_semiexplicit(
                particle, zin, zout, m_int_order, nsteps, *this);
            amrex::ParticleIDWrapper<uint64_t>{idcpu}.make_invalid(!survives);

            // assign updated values
            x  = particle(1);
            px = particle(2);
            y  = particle(3);
            py = particle(4);
            t  = particle(5);
            pt = particle(6);
        }

        /** This pushes the particle spin, and the phase space like the functor above.
         *
         * The spin precesses in the magnetic field at the position of the particle (Thomas-BMT
         * equation), and has the order of the integration of the orbit.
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
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void spin_and_phasespace_push (
            amrex::ParticleReal & AMREX_RESTRICT x,
            amrex::ParticleReal & AMREX_RESTRICT y,
            amrex::ParticleReal & AMREX_RESTRICT t,
            amrex::ParticleReal & AMREX_RESTRICT px,
            amrex::ParticleReal & AMREX_RESTRICT py,
            amrex::ParticleReal & AMREX_RESTRICT pt,
            amrex::ParticleReal & AMREX_RESTRICT sx,
            amrex::ParticleReal & AMREX_RESTRICT sy,
            amrex::ParticleReal & AMREX_RESTRICT sz,
            uint64_t & AMREX_RESTRICT idcpu,
            RefPart const & AMREX_RESTRICT refpart
        ) const
        {
            amrex::ParticleReal const zin = z_in(refpart);
            amrex::ParticleReal const zout = zin + m_slice_ds;
            int const nsteps = m_mapsteps;

            // initialize phase space 6-vector
            amrex::SmallVector<amrex::ParticleReal, 6, 1> particle{
                x, px, y, py, t, pt
            };

            // initialize spin 3-vector
            amrex::SmallVector<amrex::ParticleReal, 3, 1> particle_spin{
                sx, sy, sz
            };

            // call integrator to advance through slice; a particle it cannot advance or that
            // leaves the samples is lost
            bool const survives = integrators::symp_integrate_semiexplicit_spin(
                particle, particle_spin, zin, zout, m_int_order, nsteps, refpart, *this);
            amrex::ParticleIDWrapper<uint64_t>{idcpu}.make_invalid(!survives);

            // assign updated values
            x  = particle(1);
            px = particle(2);
            y  = particle(3);
            py = particle(4);
            t  = particle(5);
            pt = particle(6);
            sx = particle_spin(1);
            sy = particle_spin(2);
            sz = particle_spin(3);
        }

        /** Longitudinal coordinate z at the entrance of the current slice, measured
         *  from the element center
         *
         * @param refpart reference particle, already advanced through this slice
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        amrex::ParticleReal z_in (RefPart const & refpart) const
        {
            using namespace amrex::literals; // for _rt and _prt

            amrex::ParticleReal const s = refpart.s - m_slice_ds;
            return s - refpart.sedge - m_ds/2_prt;
        }

        /** Is the field defined at the position of the particle?
         *
         * Formulas are defined everywhere, samples on their grid.
         *
         * @param particle particle phase space 6-vector
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        bool in_domain (amrex::SmallVector<amrex::ParticleReal, 6, 1> const & particle) const
        {
            return !is_sampled() || m_samples.contains(particle(1), particle(3));
        }

        /** Is the field given by samples, or by formulas? */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        bool is_sampled () const { return m_samples.coefficients != nullptr; }

        /** Evaluate the normalized vector potential and its derivatives
         *
         * @tparam spin true for the ones that the push of the spin needs: for formulas, the
         *         derivatives dA_x/dz and dA_y/dz are set, instead of dA_x/dx and dA_y/dy
         * @param x horizontal coordinate in m
         * @param y vertical coordinate in m
         * @param z longitudinal position in m, measured from the element center
         */
        template<bool spin>
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        VectorPotential
        vector_potential (amrex::ParticleReal const x,
                          amrex::ParticleReal const y,
                          amrex::ParticleReal const z) const
        {
            // Not inlined: one shared parser instance instead of eight at every stage
            // of the integrator, which keeps the GPU compile time and stack small.
            VectorPotential a{};
            if (is_sampled())
            {
                a = amrex::callNoinline(m_samples, x, y, z);
            }
            else
            {
                a.ax    = amrex::callNoinline(m_ax, x, y, z);
                a.ay    = amrex::callNoinline(m_ay, x, y, z);
                a.daxdy = amrex::callNoinline(m_daxdy, x, y, z);
                a.daydx = amrex::callNoinline(m_daydx, x, y, z);
                a.dazdx = amrex::callNoinline(m_dazdx, x, y, z);
                a.dazdy = amrex::callNoinline(m_dazdy, x, y, z);
                if constexpr (spin) {
                    a.daxdz = amrex::callNoinline(m_daxdz, x, y, z);
                    a.daydz = amrex::callNoinline(m_daydz, x, y, z);
                } else {
                    a.daxdx = amrex::callNoinline(m_daxdx, x, y, z);
                    a.daydy = amrex::callNoinline(m_daydy, x, y, z);
                }
            }

            a.ax    *= m_scale;
            a.ay    *= m_scale;
            a.daxdx *= m_scale;
            a.daxdy *= m_scale;
            a.daxdz *= m_scale;
            a.daydx *= m_scale;
            a.daydy *= m_scale;
            a.daydz *= m_scale;
            a.dazdx *= m_scale;
            a.dazdy *= m_scale;
            return a;
        }

        /** This pushes two copies of the particle coordinates in the
         *  extended (doubled) phase space using the derivatives of
         *  the specified Hamiltonian.
         *
         * @param tau Map step size in m
         * @param[in,out] particle1 particle phase space 6-vector, copy 1
         * @param[in,out] particle2 particle phase space 6-vector, copy 2
         * @param[in,out] zeval1 lattice position in m for particle1
         * @param[in,out] zeval2 lattice position in m for particle2
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void map (amrex::ParticleReal const tau,
                  amrex::SmallVector<amrex::ParticleReal, 6, 1> & particle1,
                  amrex::SmallVector<amrex::ParticleReal, 6, 1> & particle2,
                  amrex::ParticleReal & zeval1,
                  amrex::ParticleReal & zeval2) const
        {
            amrex::ParticleReal const x1  = particle1(1);
            amrex::ParticleReal const px1 = particle1(2);
            amrex::ParticleReal const y1  = particle1(3);
            amrex::ParticleReal const py1 = particle1(4);
            amrex::ParticleReal const t1  = particle1(5);
            amrex::ParticleReal const pt1 = particle1(6);

            amrex::ParticleReal const x2  = particle2(1);
            amrex::ParticleReal const px2 = particle2(2);
            amrex::ParticleReal const y2  = particle2(3);
            amrex::ParticleReal const py2 = particle2(4);
            amrex::ParticleReal const t2  = particle2(5);
            amrex::ParticleReal const pt2 = particle2(6);

            // Evaluate the derivatives of the Hamiltonian.
            auto [dHdx, dHdpx, dHdy, dHdpy, dHdt, dHdpt] =
                Hamiltonian_Gradient(x1, px2, y1, py2, t1, pt2, zeval1);

            // Update particle coordinates and momenta.
            particle1(1) = x1;
            particle1(2) = px1 - tau * dHdx;
            particle1(3) = y1;
            particle1(4) = py1 - tau * dHdy;
            particle1(5) = t1;
            particle1(6) = pt1 - tau * dHdt;

            particle2(1) = x2 + tau * dHdpx;
            particle2(2) = px2;
            particle2(3) = y2 + tau * dHdpy;
            particle2(4) = py2;
            particle2(5) = t2 + tau * dHdpt;
            particle2(6) = pt2;

            zeval2 += tau;
        }

        /** Evaluate the gradient of the Hamiltonian.
         *
         * @param x horizontal coordinate in m
         * @param px horizontal momentum
         * @param y vertical coordinate in m
         * @param py vertical momentum
         * @param t temporal coordinate in m (unused)
         * @param pt temporal momentum (energy deviation)
         * @param zeval longitudinal position in m, measured from the element center
         * @returns tuple containing derivatives of the Hamiltonian
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        std::tuple<amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal,
                   amrex::ParticleReal, amrex::ParticleReal, amrex::ParticleReal>
        Hamiltonian_Gradient (amrex::ParticleReal x, amrex::ParticleReal px,
                              amrex::ParticleReal y, amrex::ParticleReal py,
                              [[maybe_unused]] amrex::ParticleReal t, amrex::ParticleReal pt,
                              amrex::ParticleReal zeval) const
        {
            using namespace amrex::literals; // for _rt and _prt

            // Evaluate the vector potential and its derivatives in the local frame.
            VectorPotential const a = vector_potential<false>(x, y, zeval);

            // Rectilinear magnetostatic element: pz is the radical appearing
            // in the Hamiltonian.
            amrex::ParticleReal const pxmech = px - a.ax;
            amrex::ParticleReal const pymech = py - a.ay;
            auto const kin = kinematic_terms(pxmech, pymech, pt, m_ibeta);

            amrex::ParticleReal const dHdpx = pxmech * kin.inv_pz;
            amrex::ParticleReal const dHdpy = pymech * kin.inv_pz;
            amrex::ParticleReal const dHdpt = kin.dt_ds;

            amrex::ParticleReal const dHdx = -(dHdpx * a.daxdx + dHdpy * a.daydx) - a.dazdx;
            amrex::ParticleReal const dHdy = -(dHdpx * a.daxdy + dHdpy * a.daydy) - a.dazdy;
            amrex::ParticleReal const dHdt = 0_prt;

            return std::make_tuple(dHdx, dHdpx, dHdy, dHdpy, dHdt, dHdpt);
        }

        /** This pushes the particle spin over a distance, based on the Thomas-BMT
         *  equation in the magnetic field B = curl A at the position of the particle.
         *
         * @param tau Map step size in m
         * @param particle particle phase space 6-vector
         * @param[in,out] particle_spin particle spin 3-vector
         * @param zeval longitudinal position in m, measured from the element center
         * @param refpart reference particle
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void spin_map (amrex::ParticleReal const tau,
                       amrex::SmallVector<amrex::ParticleReal, 6, 1> const & particle,
                       amrex::SmallVector<amrex::ParticleReal, 3, 1> & particle_spin,
                       amrex::ParticleReal const zeval,
                       RefPart const & refpart) const
        {
            using namespace amrex::literals; // for _rt and _prt

            amrex::ParticleReal const x  = particle(1);
            amrex::ParticleReal const y  = particle(3);
            amrex::ParticleReal const pt = particle(6);

            VectorPotential const a = vector_potential<true>(x, y, zeval);

            // Magnetic field normalized by q/mc: the vector potential is normalized
            // by the reference momentum.
            amrex::ParticleReal const Bx = m_beta_gamma * (a.dazdy - a.daydz);
            amrex::ParticleReal const By = m_beta_gamma * (a.daxdz - a.dazdx);
            amrex::ParticleReal const Bz = m_beta_gamma * (a.daydx - a.daxdy);

            // No electric field
            amrex::ParticleReal const Ex = 0_prt;
            amrex::ParticleReal const Ey = 0_prt;
            amrex::ParticleReal const Ez = 0_prt;

            // Direction of the kinetic momentum, and energy
            amrex::ParticleReal const pxmech = particle(2) - a.ax;
            amrex::ParticleReal const pymech = particle(4) - a.ay;
            amrex::ParticleReal const iPnorm = 1_prt / std::sqrt(1_prt - 2_prt*pt*m_ibeta + pt*pt);
            amrex::ParticleReal const ux = pxmech * iPnorm;
            amrex::ParticleReal const uy = pymech * iPnorm;
            amrex::ParticleReal const uz =
                kinematic_terms(pxmech, pymech, pt, m_ibeta).pz * iPnorm;
            amrex::ParticleReal const gamma = m_gamma * (1_prt - pt*m_beta);

            // Zero curvature: the reference trajectory is straight
            amrex::ParticleReal const h = 0_prt;

            // Evaluation of the full Thomas-BMT precession vector.
            amrex::ParticleReal lambdax, lambday, lambdaz;
            tbmt_precession_vector(
                x, ux, uy, uz, gamma, h, refpart.gyromagnetic_anomaly,
                Bx, By, Bz, Ex, Ey, Ez, lambdax, lambday, lambdaz);

            // push the spin vector using the generator just determined
            rotate_spin(tau*lambdax, tau*lambday, tau*lambdaz,
                        particle_spin(1), particle_spin(2), particle_spin(3));
        }

        int m_unit; //! unit specification for the field
        amrex::ParticleReal m_bscale; //! scaling factor of the field
        int m_int_order; //! order used for the symplectic integration (2, 4 or 6)
        int m_mapsteps; //! number of integration steps per slice

        /** Splines through the samples, or an empty view if the field is given by formulas;
         *  non-owning
         *
         * Valid for the slice they were prepared for.
         */
        SampledFieldView m_samples;

        /** Formulas compiled for this pusher's execution space; non-owning
         *
         * Valid for the slice they were prepared for. Only prepared if there are no samples.
         */
        amrex::ParserExecutor<3> m_ax;     //! A_x(x,y,z)
        amrex::ParserExecutor<3> m_ay;     //! A_y(x,y,z)
        amrex::ParserExecutor<3> m_daxdx;  //! dA_x/dx(x,y,z)
        amrex::ParserExecutor<3> m_daxdy;  //! dA_x/dy(x,y,z)
        amrex::ParserExecutor<3> m_daydx;  //! dA_y/dx(x,y,z)
        amrex::ParserExecutor<3> m_daydy;  //! dA_y/dy(x,y,z)
        amrex::ParserExecutor<3> m_dazdx;  //! dA_z/dx(x,y,z)
        amrex::ParserExecutor<3> m_dazdy;  //! dA_z/dy(x,y,z)
        amrex::ParserExecutor<3> m_daxdz;  //! dA_x/dz(x,y,z), only prepared for spin tracking
        amrex::ParserExecutor<3> m_daydz;  //! dA_y/dz(x,y,z), only prepared for spin tracking

      private:
        // constants that are independent of the individually tracked particle,
        // see: compute_constants() to refresh
        amrex::ParticleReal m_slice_ds;   //! m_ds / nslice()
        amrex::ParticleReal m_beta;       //! beta of the reference particle
        amrex::ParticleReal m_ibeta;      //! 1 / beta
        amrex::ParticleReal m_gamma;      //! gamma of the reference particle
        amrex::ParticleReal m_beta_gamma; //! beta * gamma
        amrex::ParticleReal m_scale;      //! scale factor of the vector potential, incl. its unit
    };

    /** User-defined formulas of the vector potential and its derivatives
     *
     * Functions of (x, y, z) in the element-local frame, where z is measured from
     * the element center.
     */
    struct VectorPotentialFormulas
    {
        TrackedParser<3> ax;     //!< A_x(x,y,z)
        TrackedParser<3> ay;     //!< A_y(x,y,z)
        TrackedParser<3> daxdx;  //!< dA_x/dx(x,y,z)
        TrackedParser<3> daxdy;  //!< dA_x/dy(x,y,z)
        TrackedParser<3> daxdz;  //!< dA_x/dz(x,y,z), only used for spin tracking
        TrackedParser<3> daydx;  //!< dA_y/dx(x,y,z)
        TrackedParser<3> daydy;  //!< dA_y/dy(x,y,z)
        TrackedParser<3> daydz;  //!< dA_y/dz(x,y,z), only used for spin tracking
        TrackedParser<3> dazdx;  //!< dA_z/dx(x,y,z)
        TrackedParser<3> dazdy;  //!< dA_z/dy(x,y,z)

        /** Is any formula set? */
        [[nodiscard]] bool any_set () const
        {
            for (auto const * f : {&ax, &ay, &daxdx, &daxdy, &daxdz,
                                   &daydx, &daydy, &daydz, &dazdx, &dazdy}) {
                if (f->expression() != "0") { return true; }
            }
            return false;
        }
    };

    /** A user-defined applied field: the canonical element that owns its formulas or samples.
     *
     * The reference-particle push, serialization and finalization run here on the host.
     * Particle pushes run against @see AppliedFieldPusher.
     */
    struct AppliedFieldGPU
    : public mixin::BeamOptic<AppliedFieldGPU>,
      public mixin::LinearTransport<AppliedFieldGPU, false>,
      public AppliedFieldPusher
    {
        /** Symplectic integration in a user-defined applied field, using
         *  the exact Hamiltonian, which includes all nonlinear kinematic
         *  effects.  The field is static and magnetic, B = curl A, and is
         *  given either by formulas for its vector potential A, or by samples
         *  of B on a grid, @see SampledField.  Integration is
         *  performed with respect to a Cartesian coordinate system local to
         *  the body of the element.  A symmetric, semi-explicit symplectic
         *  integration scheme is used, based on:
         *
         *  B. Jayawardana and T. Ohsawa, ``Semiexplicit symplectic
         *  integrators for non-separable Hamiltonian systems,"
         *  Math. Comput. 92, pp. 251-281 (2022),
         *  https://doi.org/10.1090/mcom/3778
         *
         * The formulas are functions of (x, y, z) in the element-local frame,
         * where z is measured from the element center. The samples span the element
         * from its entrance to its exit. Particles outside of them are lost.
         *
         * @param ds Segment length in m.
         * @param unit  Unit specification for the field
         *           unit = 0 normalized by the magnetic rigidity (default)
         *           unit = 1 SI units: T-m for A, and T for its derivatives and B
         * @param str_ax function string for A_x(x,y,z)
         * @param str_ay function string for A_y(x,y,z)
         * @param str_daxdx function string for dA_x/dx(x,y,z)
         * @param str_daxdy function string for dA_x/dy(x,y,z)
         * @param str_daxdz function string for dA_x/dz(x,y,z), only used for spin tracking
         * @param str_daydx function string for dA_y/dx(x,y,z)
         * @param str_daydy function string for dA_y/dy(x,y,z)
         * @param str_daydz function string for dA_y/dz(x,y,z), only used for spin tracking
         * @param str_dazdx function string for dA_z/dx(x,y,z)
         * @param str_dazdy function string for dA_z/dy(x,y,z)
         * @param samples samples of B, instead of formulas
         * @param bscale scaling factor of the field
         * @param dx horizontal translation error in m
         * @param dy vertical translation error in m
         * @param rotation_degree rotation error in the transverse plane [degrees]
         * @param aperture_x horizontal half-aperture in m
         * @param aperture_y vertical half-aperture in m
         * @param int_order order used for symplectic integration (2, 4 or 6)
         * @param mapsteps number of integration steps per slice used for
         *        particle push in the applied fields
         * @param nslice number of slices used for the application of space charge
         */
        AppliedFieldGPU (
            amrex::ParticleReal ds,
            int unit = DEFAULT_unit,
            std::string str_ax = "0",
            std::string str_ay = "0",
            std::string str_daxdx = "0",
            std::string str_daxdy = "0",
            std::string str_daxdz = "0",
            std::string str_daydx = "0",
            std::string str_daydy = "0",
            std::string str_daydz = "0",
            std::string str_dazdx = "0",
            std::string str_dazdy = "0",
            std::shared_ptr<SampledField const> samples = nullptr,
            amrex::ParticleReal bscale = DEFAULT_bscale,
            amrex::ParticleReal dx = DEFAULT_dx,
            amrex::ParticleReal dy = DEFAULT_dy,
            amrex::ParticleReal rotation_degree = DEFAULT_rotation_degree,
            amrex::ParticleReal aperture_x = DEFAULT_aperture_x,
            amrex::ParticleReal aperture_y = DEFAULT_aperture_y,
            int int_order = DEFAULT_int_order,
            int mapsteps = DEFAULT_mapsteps,
            int nslice = DEFAULT_nslice
        )
          : AppliedFieldPusher(ds, unit, bscale, dx, dy, rotation_degree,
                               aperture_x, aperture_y, int_order, mapsteps, nslice),
            m_potential{
                {std::move(str_ax),    variables()},
                {std::move(str_ay),    variables()},
                {std::move(str_daxdx), variables()},
                {std::move(str_daxdy), variables()},
                {std::move(str_daxdz), variables()},
                {std::move(str_daydx), variables()},
                {std::move(str_daydy), variables()},
                {std::move(str_daydz), variables()},
                {std::move(str_dazdx), variables()},
                {std::move(str_dazdy), variables()}
            },
            m_field(std::move(samples))
        {
            check(m_unit, m_int_order, m_mapsteps);
            if (m_potential.any_set()) { check_formulas(); }
        }

        /** Reject formulas for a field that is given by samples */
        void check_formulas () const
        {
            if (m_field) {
                throw std::invalid_argument(
                    "AppliedField: the field is given by either formulas or samples, not both.");
            }
        }

        /** Reject an integration setup the element cannot run with
         *
         * @param unit unit specification for the field (0 or 1)
         * @param int_order order used for symplectic integration (2, 4 or 6)
         * @param mapsteps number of integration steps per slice (> 0)
         */
        static void check (int unit, int int_order, int mapsteps)
        {
            if (unit != 0 && unit != 1)
                throw std::invalid_argument("AppliedField: unit must be 0 or 1.");
            if (int_order != 2 && int_order != 4 && int_order != 6)
                throw std::invalid_argument(
                    "AppliedField: The order used for symplectic integration must be 2, 4 or 6.");
            if (mapsteps <= 0)
                throw std::invalid_argument("AppliedField: mapsteps must be > 0!");
        }

        /** Reject formulas that miss a derivative which only the spin needs
         *
         * The orbit does not depend on dA_x/dz and dA_y/dz: without this check, spins would
         * silently precess in a wrong field.
         */
        void check_spin () const
        {
            auto const check_dz = [] (TrackedParser<3> const & a, TrackedParser<3> const & dadz,
                                      std::string const & component)
            {
                if (a.depends_on("z") && dadz.expression() == "0") {
                    throw std::invalid_argument(
                        "AppliedField: A_" + component + " depends on z, but dA_" + component +
                        "/dz is not set. Spin tracking needs this derivative.");
                }
            };
            check_dz(m_potential.ax, m_potential.daxdz, "x");
            check_dz(m_potential.ay, m_potential.daydz, "y");
        }

        /** The variables of the user-defined formulas */
        static amrex::Vector<std::string> variables () { return {"x", "y", "z"}; }

        /** Push all particles */
        using mixin::BeamOptic<AppliedFieldGPU>::operator();

        /** This pushes the covariance matrix. */
        using mixin::LinearTransport<AppliedFieldGPU, false>::operator();

        /** This pushes the reference particle.
         *
         * @param[in,out] refpart reference particle
         */
        AMREX_GPU_HOST AMREX_FORCE_INLINE
        void operator() (RefPart & AMREX_RESTRICT refpart) const
        {
            using namespace amrex::literals; // for _rt and _prt

            // assign input reference particle values
            amrex::ParticleReal const x  = refpart.x;
            amrex::ParticleReal const px = refpart.px;
            amrex::ParticleReal const y  = refpart.y;
            amrex::ParticleReal const py = refpart.py;
            amrex::ParticleReal const z  = refpart.z;
            amrex::ParticleReal const pz = refpart.pz;
            amrex::ParticleReal const t  = refpart.t;
            amrex::ParticleReal const pt = refpart.pt;
            amrex::ParticleReal const s  = refpart.s;

            // length of the current slice
            amrex::ParticleReal const slice_ds = m_ds / nslice();

            // assign intermediate parameter
            amrex::ParticleReal const step =
                slice_ds / std::sqrt(amrex::Math::powi<2>(pt) - 1.0_prt);

            // advance position and momentum (straight element)
            refpart.x = x + step*px;
            refpart.y = y + step*py;
            refpart.z = z + step*pz;
            refpart.t = t - step*pt;

            // advance integrated path length
            refpart.s = s + slice_ds;
        }

        /** Prepare the pusher for one element slice
         *
         * On first use in an AMReX session, this compiles the formulas, or copies the
         * splines through the samples to the device.
         *
         * @param refpart reference particle, already advanced for this slice
         * @param spin also prepare for a push of the spin?
         * @return a resource-free pusher holding views of the formulas or samples
         */
        [[nodiscard]] AppliedFieldPusher
        make_particle_pusher (RefPart const & refpart, bool spin = true) const
        {
            AppliedFieldPusher pusher = *this;
            pusher.compute_constants(refpart);
            if (m_field) {
                pusher.m_samples = m_field->view(std::abs(m_ds));
                return pusher;
            }

            if (spin) { check_spin(); }
            pusher.m_ax    = m_potential.ax.executor();
            pusher.m_ay    = m_potential.ay.executor();
            pusher.m_daxdx = m_potential.daxdx.executor();
            pusher.m_daxdy = m_potential.daxdy.executor();
            pusher.m_daydx = m_potential.daydx.executor();
            pusher.m_daydy = m_potential.daydy.executor();
            pusher.m_dazdx = m_potential.dazdx.executor();
            pusher.m_dazdy = m_potential.dazdy.executor();
            if (spin) {
                pusher.m_daxdz = m_potential.daxdz.executor();
                pusher.m_daydz = m_potential.daydz.executor();
            }
            return pusher;
        }

        /** Release the compiled formulas and the splines on the device
         *
         * The formulas and samples themselves survive for reuse.
         */
        void finalize ()
        {
            if (m_field) { m_field->release_gpu(); }
            m_potential.ax.release();
            m_potential.ay.release();
            m_potential.daxdx.release();
            m_potential.daxdy.release();
            m_potential.daydx.release();
            m_potential.daydy.release();
            m_potential.dazdx.release();
            m_potential.dazdy.release();
            m_potential.daxdz.release();
            m_potential.daydz.release();
        }

        //! the formulas this element owns, compiled on demand
        VectorPotentialFormulas m_potential;
        //! the samples, shared by copies of the element; null if the field is given by formulas
        std::shared_ptr<SampledField const> m_field;
    };

    /** AppliedField: GPU state plus common host-only metadata */
    using AppliedField = Element<AppliedFieldGPU>;

} // namespace impactx::elements

IMPACTX_PUSH_EXTERN_TEMPLATE(impactx::elements::AppliedFieldGPU)

#endif // IMPACTX_APPLIED_FIELD_H
