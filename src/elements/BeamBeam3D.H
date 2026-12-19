/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Ported from the BeamBeamBiGaussian3D element of the Xfields package
 * (https://github.com/xsuite/xfields), Copyright (c) CERN, 2021.
 *
 * Authors: Peter Kicsiny
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_BEAMBEAM3D_H
#define IMPACTX_BEAMBEAM3D_H

#include "particles/ImpactXParticleContainer.H"
#include "helper/BeamBeamGaussian.H"
#include "helper/GaussianSlicer.H"
#include "mixin/gpuelement.H"
#include "mixin/beamoptic.H"
#include "mixin/lineartransport.H"
#include "mixin/thin.H"

#include <ablastr/constant.H>

#include <AMReX_Extension.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Print.H>
#include <AMReX_Particle.H>
#include <AMReX_REAL.H>
#include <AMReX_Reduce.H>
#include <AMReX_TrackedVector.H>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>


namespace impactx::elements
{
    /** Strong-beam slices in the lab frame (user input).
     *
     * All arrays have one entry per longitudinal slice, sorted from head to tail.
     *
     * - num_particles: number of (real) particles in the slice
     * - x, px, y, py: slice centroid in ImpactX units (m, normalized momenta)
     * - z: longitudinal slice centroid [m], head positive (xsuite zeta = -beta0 * t)
     * - Sigma_ij: second-order transverse moments of the slice, i,j in 1:x, 2:px, 3:y, 4:py
     */
    struct StrongBeamSlices
    {
        std::vector<double> num_particles;
        std::vector<double> x, px, y, py, z;
        std::vector<double> Sigma_11, Sigma_12, Sigma_13, Sigma_14, Sigma_22;
        std::vector<double> Sigma_23, Sigma_24, Sigma_33, Sigma_34, Sigma_44;
    };

    /** Gaussian longitudinal profile of the strong bunch, cut into slices as by the Xfields
     *  TempSlicer, @see gaussian_slicing
     */
    struct StrongBeamSlicing
    {
        double num_particles = 0.0;  //! number of (real) particles of the strong bunch
        double sigma_z = 0.0;  //! rms bunch length [m]
        int n_slices = 1;  //! number of slices
        SlicingMode mode = SlicingMode::unibin;  //! slicing method
    };

    /** Longitudinal slices of a Gaussian strong bunch
     *
     * @param slicing Gaussian profile and slicing method
     * @param slices transverse slice data (n_slices entries each); num_particles and z must be
     *        empty and are filled from the slicing
     * @returns slices with num_particles and z set
     */
    inline StrongBeamSlices apply_slicing (
        StrongBeamSlicing const & slicing,
        StrongBeamSlices slices
    )
    {
        if (!slices.num_particles.empty() || !slices.z.empty()) {
            throw std::invalid_argument(
                "BeamBeam3D: give either the slices (num_particles, z) or a Gaussian slicing "
                "(num_particles, sigma_z, n_slices, mode), not both");
        }
        if (!(slicing.sigma_z > 0.0)) {
            throw std::invalid_argument("BeamBeam3D: sigma_z of the strong bunch must be positive");
        }
        if (!(slicing.num_particles >= 0.0)) {
            throw std::invalid_argument("BeamBeam3D: num_particles must not be negative");
        }
        GaussianSlices const g = gaussian_slicing(slicing.n_slices, slicing.mode);
        for (std::size_t i = 0; i < g.centers.size(); ++i) {
            slices.num_particles.push_back(slicing.num_particles * g.weights[i]);
            slices.z.push_back(slicing.sigma_z * g.centers[i]);
        }
        return slices;
    }

    /** The prepared pusher for the 6D weak-strong beam-beam element.
     *
     * Holds the particle-facing configuration and a non-owning view of the strong-beam
     * slice table, resolved to the execution space of one push.
     */
    struct BeamBeam3DPusher
    : public mixin::ParticlePush<BeamBeam3DPusher>,
      public mixin::Thin
      // not vectorized: branch-heavy kernel (round/elliptic, singular cases)
    {
        static constexpr auto type = "BeamBeam3D";
        using PType = ImpactXParticleContainer::ParticleType;

        /** Push all particles on a tile */
        using mixin::ParticlePush<BeamBeam3DPusher>::operator();

        /** This pushes the reference particle (unchanged by a thin beam-beam kick). */
        using Thin::operator();

        /** Weak-strong 6D beam-beam push of a single particle.
         *
         * This is the per-particle body of xfields BeamBeamBiGaussian3D_track_local_particle.
         *
         * @param x particle position in x
         * @param y particle position in y
         * @param t particle position in t
         * @param px particle momentum in x
         * @param py particle momentum in y
         * @param pt particle momentum in t
         * @param idcpu particle global index (unused)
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
            [[maybe_unused]] T_IdCpu & AMREX_RESTRICT idcpu,
            [[maybe_unused]] RefPart const & AMREX_RESTRICT refpart
        ) const
        {
            double xd = double(x), pxd = double(px), yd = double(y);
            double pyd = double(py), td = double(t), ptd = double(pt);
            collide(xd, pxd, yd, pyd, td, ptd, nullptr);
            x = T_Real(xd);
            px = T_Real(pxd);
            y = T_Real(yd);
            py = T_Real(pyd);
            t = T_Real(td);
            pt = T_Real(ptd);
        }

        /** Luminosity integrand of a single particle: the sum over the strong slices of the
         *  slice intensity times the strong-slice density at the particle [1/m^2]
         *
         * Same collision as the push (boost, slice by slice with the kicks of the slices
         * before), on copies of the coordinates; multiply by the particle weight to get its
         * luminosity per bunch crossing.
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        double luminosity_integrand (
            double x, double px, double y, double py, double t, double pt
        ) const
        {
            double lumi = 0.0;
            collide(x, px, y, py, t, pt, &lumi);
            return lumi;
        }

        /** The beam-beam collision of one particle, ImpactX coordinates (double precision)
         *
         * @param x,px,y,py,t,pt particle coordinates, updated
         * @param lumi if not null, the luminosity integrand is added to it, @see synchrobeam_kick
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void collide (
            double & AMREX_RESTRICT x,
            double & AMREX_RESTRICT px,
            double & AMREX_RESTRICT y,
            double & AMREX_RESTRICT py,
            double & AMREX_RESTRICT t,
            double & AMREX_RESTRICT pt,
            double * AMREX_RESTRICT lumi
        ) const
        {
            namespace bb = bb3d_detail;

            // ImpactX -> xsuite variables, move to the strong-beam reference frame
            double xs = double(x) - m_shift_x;
            double pxs = double(px) - m_shift_px;
            double ys = double(y) - m_shift_y;
            double pys = double(py) - m_shift_py;
            double zeta = -m_beta0 * (double(t) - m_shift_t);
            double pzeta = -(double(pt) - m_shift_pt) / m_beta0;

            // Lorentz boost into the head-on frame
            bb::boost_coordinates(m_sphi, m_cphi, m_tphi, m_salpha, m_calpha,
                                  &xs, &pxs, &ys, &pys, &zeta, &pzeta);

            // synchro-beam kicks, slice by slice from head to tail
            for (int i = 0; i < m_nslices; ++i) {
                synchrobeam_kick(i, xs, pxs, ys, pys, zeta, pzeta, lumi);
            }

            // inverse boost back to the lab frame
            bb::boost_coordinates_inv(m_sphi, m_cphi, m_tphi, m_salpha, m_calpha,
                                      &xs, &pxs, &ys, &pys, &zeta, &pzeta);

            // xsuite -> ImpactX variables, undo the shift and subtract the dipolar effect
            x = xs + m_shift_x - m_post_x;
            px = pxs + m_shift_px - m_post_px;
            y = ys + m_shift_y - m_post_y;
            py = pys + m_shift_py - m_post_py;
            t = -zeta / m_beta0 + m_shift_t - m_post_t;
            pt = -m_beta0 * pzeta + m_shift_pt - m_post_pt;
        }

        /** Synchro-beam kick from one strong-beam slice (Hirata), boosted frame.
         *
         * Port of xfields synchrobeam_kick, without Bhabha and beamstrahlung.
         *
         * @param i slice index
         * @param x,px,y,py,zeta,pzeta boosted weak-particle coordinates (zeta is not changed)
         * @param lumi if not null, add the luminosity integrand of this slice (as xfields
         *        do_luminosity): slice intensity times the density of the slice at the particle,
         *        at the collision point in the uncoupled frame, before the kick [1/m^2]
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void synchrobeam_kick (
            int const i,
            double & AMREX_RESTRICT x,
            double & AMREX_RESTRICT px,
            double & AMREX_RESTRICT y,
            double & AMREX_RESTRICT py,
            double const zeta,
            double & AMREX_RESTRICT pzeta,
            double * AMREX_RESTRICT lumi = nullptr
        ) const
        {
            namespace bb = bb3d_detail;
            auto const s = [&] (int const slot) { return m_slices[slot * m_nslices + i]; };

            // no kick from empty slices
            double const num_part_slice = s(bb::NPART);
            if (num_part_slice == 0.0) { return; }

            // force scaling factor [1 / (field per unit charge)]
            double const Ksl = num_part_slice * m_K_per_particle;

            // collision point
            double const S = 0.5 * (zeta - s(bb::ZC));

            // strong-slice shape at the collision point, uncoupled frame
            double Sig_11_hat, Sig_33_hat, costheta, sintheta;
            double dS_Sig_11_hat, dS_Sig_33_hat, dS_costheta, dS_sintheta;
            bb::Sigmas_propagate(
                s(bb::S11), s(bb::S12), s(bb::S13), s(bb::S14), s(bb::S22),
                s(bb::S23), s(bb::S24), s(bb::S33), s(bb::S34), s(bb::S44),
                S, m_threshold_singular, 1,
                &Sig_11_hat, &Sig_33_hat, &costheta, &sintheta,
                &dS_Sig_11_hat, &dS_Sig_33_hat, &dS_costheta, &dS_sintheta);

            // weak particle w.r.t. the strong slice centroid at the collision point
            double const x_bar = x + px * S - s(bb::XC) - s(bb::PXC) * S;
            double const y_bar = y + py * S - s(bb::YC) - s(bb::PYC) * S;

            // move to the uncoupled reference frame
            double const x_bar_hat = x_bar * costheta + y_bar * sintheta;
            double const y_bar_hat = -x_bar * sintheta + y_bar * costheta;

            // derivatives of the transformation
            double const dS_x_bar_hat = x_bar * dS_costheta + y_bar * dS_sintheta;
            double const dS_y_bar_hat = -x_bar * dS_sintheta + y_bar * dS_costheta;

            // transverse fields and their derivatives w.r.t. the variances
            double const sigma_x = std::sqrt(Sig_11_hat);
            double const sigma_y = std::sqrt(Sig_33_hat);

            // luminosity: overlap with the strong slice at the collision point
            if (lumi != nullptr) {
                *lumi += num_part_slice
                         * bb::gaussian_density(x_bar_hat, y_bar_hat, sigma_x, sigma_y);
            }

            double Ex, Ey, Gx, Gy;
            bb::get_Ex_Ey_gauss(x_bar_hat, y_bar_hat, sigma_x, sigma_y,
                                m_min_sigma_diff, &Ex, &Ey);
            bb::compute_Gx_Gy(x_bar_hat, y_bar_hat, sigma_x, sigma_y,
                              m_min_sigma_diff, Ex, Ey, &Gx, &Gy);

            // kicks in the uncoupled frame [1]
            double const Fx_hat = Ksl * Ex;
            double const Fy_hat = Ksl * Ey;
            double const Gx_hat = Ksl * Gx;
            double const Gy_hat = Ksl * Gy;

            // back to the coupled frame
            double const Fx = Fx_hat * costheta - Fy_hat * sintheta;
            double const Fy = Fx_hat * sintheta + Fy_hat * costheta;

            // longitudinal kick
            double const Fz = 0.5 * (Fx_hat * dS_x_bar_hat + Fy_hat * dS_y_bar_hat
                                     + Gx_hat * dS_Sig_11_hat + Gy_hat * dS_Sig_33_hat);

            double const dpzeta = Fz + 0.5 * (
                Fx * (px + 0.5 * Fx - s(bb::PXC)) +
                Fy * (py + 0.5 * Fy - s(bb::PYC)));

            // apply the kicks (Hirata's synchro-beam map)
            pzeta += dpzeta;
            x -= S * Fx;
            px += Fx;
            y -= S * Fy;
            py += Fy;
        }

        // configuration, set on the host
        double m_sphi = 0.0;  //! sin(phi), phi: half crossing angle
        double m_cphi = 1.0;  //! cos(phi)
        double m_tphi = 0.0;  //! tan(phi)
        double m_salpha = 0.0;  //! sin(alpha), alpha: crossing plane angle
        double m_calpha = 1.0;  //! cos(alpha)
        double m_other_beam_q_qe = 0.0;  //! charge of a strong-beam particle [e]
        double m_scale_strength = 1.0;  //! scaling factor of the beam-beam force
        double m_min_sigma_diff = 1e-10;  //! [m] round-beam threshold |sigma_x - sigma_y|
        double m_threshold_singular = 1e-28;  //! threshold for singular Sigma configurations

        //! closed-orbit shift of the weak beam w.r.t. the strong beam (ImpactX units)
        double m_shift_x = 0.0, m_shift_px = 0.0, m_shift_y = 0.0;
        double m_shift_py = 0.0, m_shift_t = 0.0, m_shift_pt = 0.0;

        //! dipolar effect subtracted after the kick (ImpactX units, scaled by strength)
        double m_post_x = 0.0, m_post_px = 0.0, m_post_y = 0.0;
        double m_post_py = 0.0, m_post_t = 0.0, m_post_pt = 0.0;

        // prepared per push, @see BeamBeam3DGPU::make_particle_pusher
        double m_beta0 = 1.0;  //! relativistic beta of the reference particle
        double m_K_per_particle = 0.0;  //! scale_strength * q_strong * q_weak / (P0 c) [C^2/J]

        //! non-owning, device-copyable; valid for the launch it was prepared for
        double const * m_slices = nullptr;
        int m_nslices = 0;
    };

    /** 6D weak-strong beam-beam element with a sliced Gaussian strong beam.
     *
     * The canonical element that owns the strong-beam slice table.
     * Particle pushes run against @see BeamBeam3DPusher.
     */
    struct BeamBeam3DGPU
    : public mixin::BeamOptic<BeamBeam3DGPU>,
      public mixin::LinearTransport<BeamBeam3DGPU>,
      public BeamBeam3DPusher
    {
        /** A thin 6D weak-strong beam-beam interaction with a sliced Gaussian strong beam
         *  (Hirata's synchro-beam mapping, crossing angle via Lorentz boost).
         *
         * @param phi half crossing angle [rad]
         * @param alpha crossing plane angle [rad] (0: horizontal crossing, pi/2: vertical)
         * @param other_beam_q_qe charge of a strong-beam particle [e]
         * @param slices strong-beam slices in the lab frame, @see StrongBeamSlices
         * @param shift weak-beam shift w.r.t. the strong beam (x, px, y, py, t, pt)
         * @param post_subtract dipolar effect subtracted after the kick (x, px, y, py, t, pt)
         * @param scale_strength scaling factor of the beam-beam force
         * @param min_sigma_diff [m] below this |sigma_x - sigma_y|, the round-beam field is used
         * @param threshold_singular threshold for singular configurations of the Sigma matrix
         * @param flag_luminosity record the luminosity of every push, @see luminosity()
         */
        BeamBeam3DGPU (
            double phi,
            double alpha,
            double other_beam_q_qe,
            StrongBeamSlices const & slices,
            std::vector<double> const & shift = std::vector<double>(6, 0.0),
            std::vector<double> const & post_subtract = std::vector<double>(6, 0.0),
            double scale_strength = 1.0,
            double min_sigma_diff = 1e-10,
            double threshold_singular = 1e-28,
            bool flag_luminosity = false
        )
          : m_table{build_table(phi, alpha, slices)},
            m_phi(phi), m_alpha(alpha), m_slices_lab(slices),
            m_shift_in(shift), m_post_subtract_in(post_subtract),
            m_flag_luminosity(flag_luminosity)
        {
            m_sphi = std::sin(phi);
            m_cphi = std::cos(phi);
            m_tphi = std::tan(phi);
            m_salpha = std::sin(alpha);
            m_calpha = std::cos(alpha);
            m_other_beam_q_qe = other_beam_q_qe;
            m_scale_strength = scale_strength;
            m_min_sigma_diff = min_sigma_diff;
            m_threshold_singular = threshold_singular;
            m_nslices = static_cast<int>(slices.num_particles.size());

            if (shift.size() != 6 || post_subtract.size() != 6) {
                throw std::invalid_argument(
                    "BeamBeam3D: shift and post_subtract need 6 entries (x, px, y, py, t, pt)");
            }
            m_shift_x = shift[0];
            m_shift_px = shift[1];
            m_shift_y = shift[2];
            m_shift_py = shift[3];
            m_shift_t = shift[4];
            m_shift_pt = shift[5];

            // as in xfields, the post-subtraction scales with the beam-beam strength
            m_post_x = scale_strength * post_subtract[0];
            m_post_px = scale_strength * post_subtract[1];
            m_post_y = scale_strength * post_subtract[2];
            m_post_py = scale_strength * post_subtract[3];
            m_post_t = scale_strength * post_subtract[4];
            m_post_pt = scale_strength * post_subtract[5];
        }

        /** A thin 6D weak-strong beam-beam interaction with a Gaussian strong bunch that is
         *  sliced internally, as by the Xfields TempSlicer.
         *
         * @param phi half crossing angle [rad]
         * @param alpha crossing plane angle [rad] (0: horizontal crossing, pi/2: vertical)
         * @param other_beam_q_qe charge of a strong-beam particle [e]
         * @param slicing intensity, rms length, number of slices and slicing method
         * @param transverse transverse slice data in the lab frame (n_slices entries each),
         *        @see StrongBeamSlices; num_particles and z are left empty
         * @param shift weak-beam shift w.r.t. the strong beam (x, px, y, py, t, pt)
         * @param post_subtract dipolar effect subtracted after the kick (x, px, y, py, t, pt)
         * @param scale_strength scaling factor of the beam-beam force
         * @param min_sigma_diff [m] below this |sigma_x - sigma_y|, the round-beam field is used
         * @param threshold_singular threshold for singular configurations of the Sigma matrix
         * @param flag_luminosity record the luminosity of every push, @see luminosity()
         */
        BeamBeam3DGPU (
            double phi,
            double alpha,
            double other_beam_q_qe,
            StrongBeamSlicing const & slicing,
            StrongBeamSlices const & transverse,
            std::vector<double> const & shift = std::vector<double>(6, 0.0),
            std::vector<double> const & post_subtract = std::vector<double>(6, 0.0),
            double scale_strength = 1.0,
            double min_sigma_diff = 1e-10,
            double threshold_singular = 1e-28,
            bool flag_luminosity = false
        )
          : BeamBeam3DGPU(phi, alpha, other_beam_q_qe, apply_slicing(slicing, transverse),
                          shift, post_subtract, scale_strength, min_sigma_diff,
                          threshold_singular, flag_luminosity)
        {
            m_slicing = slicing;
        }

        /** Push all particles */
        using mixin::BeamOptic<BeamBeam3DGPU>::operator();

        /** This pushes the reference particle. */
        using mixin::Thin::operator();

        /** This pushes the covariance matrix. */
        using mixin::LinearTransport<BeamBeam3DGPU>::operator();

        /** Push the reference particle, then all particles
         *
         * With flag_luminosity, the luminosity of the collision is computed and recorded
         * first, from the particles as they enter the element, @see compute_luminosity.
         *
         * @param[in,out] pc particle container to push
         * @param[in] step global step for diagnostics
         * @param[in] period for periodic lattices, this is the current period (turn or cycle)
         */
        void operator() (ImpactXParticleContainer & pc, int step, int period)
        {
            if (m_flag_luminosity) {
                m_luminosity.push_back(compute_luminosity(pc));
                m_luminosity_step.push_back(step);
                m_luminosity_period.push_back(period);
                if (!m_luminosity_print_name.empty()) {
                    // as the other ImpactX messages: newline first, none at the end
                    amrex::Print() << "\nBeamBeam3D " << m_luminosity_print_name
                                   << ": luminosity per crossing = " << std::scientific
                                   << std::setprecision(10) << m_luminosity.back()
                                   << std::defaultfloat << " 1/m^2 (step " << step
                                   << ", period " << period << ")";
                }
            }
            mixin::BeamOptic<BeamBeam3DGPU>::operator()(pc, step, period);
        }

        /** Luminosity of one collision of the particle beam with the strong beam [1/m^2]
         *
         * Integrated luminosity per bunch crossing, as recorded by the xfields
         * BeamBeamBiGaussian3D element (flag_luminosity): the sum over all particles and
         * strong slices of particle weight x slice intensity x strong-slice density at the
         * particle, evaluated at each collision point in the boosted, uncoupled frame. The
         * particles are not changed. Summed over all MPI ranks.
         *
         * The luminosity per unit time follows by multiplying with the collision frequency.
         *
         * @param[in] pc particle container, as it enters the element
         * @returns luminosity per bunch crossing [1/m^2]
         */
        double compute_luminosity (ImpactXParticleContainer & pc) const
        {
            // the reference particle is not changed by this thin element
            BeamBeam3DPusher const pusher = make_particle_pusher(pc.GetRefParticle());

            amrex::ReduceOps<amrex::ReduceOpSum> reduce_op;
            amrex::ReduceData<double> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;

            int const n_lev = pc.finestLevel();
            for (int lev = 0; lev <= n_lev; ++lev) {
                for (ImpactXParticleContainer::iterator pti(pc, lev); pti.isValid(); ++pti) {
                    int const np = pti.numParticles();
                    auto & soa = pti.GetStructOfArrays();
                    amrex::ParticleReal const * const AMREX_RESTRICT px_ =
                        soa.GetRealData(RealSoA::px).dataPtr();
                    amrex::ParticleReal const * const AMREX_RESTRICT x_ =
                        soa.GetRealData(RealSoA::x).dataPtr();
                    amrex::ParticleReal const * const AMREX_RESTRICT y_ =
                        soa.GetRealData(RealSoA::y).dataPtr();
                    amrex::ParticleReal const * const AMREX_RESTRICT py_ =
                        soa.GetRealData(RealSoA::py).dataPtr();
                    amrex::ParticleReal const * const AMREX_RESTRICT t_ =
                        soa.GetRealData(RealSoA::t).dataPtr();
                    amrex::ParticleReal const * const AMREX_RESTRICT pt_ =
                        soa.GetRealData(RealSoA::pt).dataPtr();
                    amrex::ParticleReal const * const AMREX_RESTRICT w_ =
                        soa.GetRealData(RealSoA::w).dataPtr();
                    uint64_t const * const AMREX_RESTRICT idcpu_ = soa.GetIdCPUData().dataPtr();

                    reduce_op.eval(np, reduce_data,
                        [=] AMREX_GPU_DEVICE (int i) -> ReduceTuple
                        {
                            if (!amrex::ConstParticleIDWrapper(idcpu_[i]).is_valid()) {
                                return {0.0};
                            }
                            return {double(w_[i]) * pusher.luminosity_integrand(
                                x_[i], px_[i], y_[i], py_[i], t_[i], pt_[i])};
                        });
                }
            }
            double lumi = amrex::get<0>(reduce_data.value(reduce_op));
            amrex::ParallelAllReduce::Sum(lumi, amrex::ParallelDescriptor::Communicator());
            return lumi;
        }

        /** Luminosity per bunch crossing of every push with flag_luminosity [1/m^2] */
        std::vector<double> const & luminosity () const { return m_luminosity; }

        /** Global step of every recorded luminosity */
        std::vector<int> const & luminosity_step () const { return m_luminosity_step; }

        /** Period (turn) of every recorded luminosity */
        std::vector<int> const & luminosity_period () const { return m_luminosity_period; }

        /** Delete the recorded luminosity */
        void clear_luminosity ()
        {
            m_luminosity.clear();
            m_luminosity_step.clear();
            m_luminosity_period.clear();
        }

        /** Reverse the element (no-op) */
        void reverse () { /* no-op */ }

        /** Prepare the pusher for one push
         *
         * @param refpart reference particle
         * @return a pusher holding an execution-space view of the slice table
         */
        [[nodiscard]] BeamBeam3DPusher make_particle_pusher (RefPart const & refpart) const
        {
            using namespace ablastr::constant;

            BeamBeam3DPusher pusher = *this;

            // reference momentum times c [J]
            double const P0c = double(refpart.beta_gamma()) * double(refpart.mass) * SI::c * SI::c;

            pusher.m_beta0 = double(refpart.beta());
            pusher.m_K_per_particle = m_scale_strength * m_other_beam_q_qe * SI::q_e
                                      * double(refpart.charge) / P0c;
            pusher.m_slices = m_table.device_const().data();
            pusher.m_nslices = m_nslices;
            return pusher;
        }

        /** This function returns the linear transport map.
         *
         * The linearized beam-beam kick is not included (identity).
         *
         * @param[in] refpart reference particle (unused)
         * @returns 6x6 transport matrix
         */
        AMREX_GPU_HOST AMREX_FORCE_INLINE
        Map6x6
        transport_map ([[maybe_unused]] RefPart const & AMREX_RESTRICT refpart) const
        {
            return Map6x6::Identity();
        }

        /** Release device storage; host configuration survives for reuse */
        void finalize ()
        {
            m_table.release_gpu();
        }

        //! the strong-beam slice table (boosted frame), mirrored to the device on demand
        amrex::Gpu::TrackedVector<double> m_table;

        // host-only copies of the constructor input, e.g., for serialization
        double m_phi;  //! half crossing angle [rad]
        double m_alpha;  //! crossing plane angle [rad]
        StrongBeamSlices m_slices_lab;  //! strong-beam slices in the lab frame
        std::vector<double> m_shift_in;  //! shift (x, px, y, py, t, pt) as given
        std::vector<double> m_post_subtract_in;  //! post_subtract as given (not scaled)
        std::optional<StrongBeamSlicing> m_slicing;  //! set if the slices come from a slicing

        bool m_flag_luminosity = false;  //! record the luminosity of every push
        std::vector<double> m_luminosity;  //! recorded luminosity per bunch crossing [1/m^2]
        std::vector<int> m_luminosity_step;  //! global step of every recorded luminosity
        std::vector<int> m_luminosity_period;  //! period (turn) of every recorded luminosity
        //! if not empty, also print every recorded luminosity with this element name
        //! (set for elements from an inputs file, which have no other access to it)
        std::string m_luminosity_print_name;

      private:
        /** Boost the strong-beam slices and fill the flat slice table (host)
         *
         * Replaces the Python-side preparation of the *_star quantities in xfields.
         *
         * @param phi half crossing angle [rad]
         * @param alpha crossing plane angle [rad]
         * @param sl strong-beam slices in the lab frame
         * @returns flat table, @see bb3d_detail::Slot
         */
        static std::vector<double> build_table (
            double phi,
            double alpha,
            StrongBeamSlices const & sl
        )
        {
            namespace bb = bb3d_detail;

            std::size_t const n = sl.num_particles.size();
            if (n == 0) {
                throw std::invalid_argument("BeamBeam3D: at least one strong-beam slice needed");
            }
            for (auto const * v : {&sl.x, &sl.px, &sl.y, &sl.py, &sl.z,
                                   &sl.Sigma_11, &sl.Sigma_12, &sl.Sigma_13, &sl.Sigma_14,
                                   &sl.Sigma_22, &sl.Sigma_23, &sl.Sigma_24,
                                   &sl.Sigma_33, &sl.Sigma_34, &sl.Sigma_44}) {
                if (v->size() != n) {
                    throw std::invalid_argument(
                        "BeamBeam3D: all strong-beam slice arrays must have the same length");
                }
            }

            // slices must be sorted head to tail (descending z), ignoring empty slices
            double z_prev = 0.0;
            bool have_prev = false;
            for (std::size_t i = 0; i < n; ++i) {
                if (sl.num_particles[i] == 0.0) { continue; }
                if (have_prev && sl.z[i] > z_prev) {
                    throw std::invalid_argument(
                        "BeamBeam3D: strong-beam slices must be sorted head to tail "
                        "(descending z)");
                }
                z_prev = sl.z[i];
                have_prev = true;
            }

            double const sphi = std::sin(phi);
            double const cphi = std::cos(phi);
            double const tphi = std::tan(phi);
            double const salpha = std::sin(alpha);
            double const calpha = std::cos(alpha);
            double const c2 = cphi * cphi;

            std::vector<double> tab(bb::NSLOT * n);
            auto at = [&] (int slot, std::size_t i) -> double & { return tab[slot * n + i]; };

            for (std::size_t i = 0; i < n; ++i) {
                // centroid boost; the slice pzeta only matters for Bhabha, set to 0
                double xs = sl.x[i];
                double pxs = sl.px[i];
                double ys = sl.y[i];
                double pys = sl.py[i];
                double zs = sl.z[i];
                double pzs = 0.0;
                bb::boost_coordinates(sphi, cphi, tphi, salpha, calpha,
                                      &xs, &pxs, &ys, &pys, &zs, &pzs);

                at(bb::NPART, i) = sl.num_particles[i];
                at(bb::XC, i) = xs;
                at(bb::PXC, i) = pxs;
                at(bb::YC, i) = ys;
                at(bb::PYC, i) = pys;
                at(bb::ZC, i) = zs;

                // Sigma boost: same factors as the xfields Sigma_ij properties
                at(bb::S11, i) = sl.Sigma_11[i];
                at(bb::S12, i) = sl.Sigma_12[i] / cphi;
                at(bb::S13, i) = sl.Sigma_13[i];
                at(bb::S14, i) = sl.Sigma_14[i] / cphi;
                at(bb::S22, i) = sl.Sigma_22[i] / c2;
                at(bb::S23, i) = sl.Sigma_23[i] / cphi;
                at(bb::S24, i) = sl.Sigma_24[i] / c2;
                at(bb::S33, i) = sl.Sigma_33[i];
                at(bb::S34, i) = sl.Sigma_34[i] / cphi;
                at(bb::S44, i) = sl.Sigma_44[i] / c2;
            }
            return tab;
        }
    };

    /** BeamBeam3D: GPU state plus common host-only metadata */
    using BeamBeam3D = Element<BeamBeam3DGPU>;

} // namespace impactx::elements

IMPACTX_PUSH_EXTERN_TEMPLATE(impactx::elements::BeamBeam3DGPU)

#endif // IMPACTX_BEAMBEAM3D_H
