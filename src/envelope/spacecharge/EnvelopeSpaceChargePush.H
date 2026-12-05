/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Chad Mitchell, Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ENVELOPESPACECHARGEPUSH_H
#define IMPACTX_ENVELOPESPACECHARGEPUSH_H

#include "particles/ImpactXParticleContainer.H"
#include "particles/CovarianceMatrix.H"

#include <ablastr/constant.H>

#include <AMReX_Extension.H>  // for AMREX_RESTRICT
#include <AMReX_Math.H>
#include <AMReX_REAL.H>
#include <AMReX_SmallMatrix.H>

#include <cmath>


namespace impactx::envelope::spacecharge
{
     /** This function pushes the 6x6 beam covariance matrix for a slice
      *  of length ds, using the linear space charge fields in an rms
      *  equivalent 2D ellipse, as determined from the beam covariance matrix.
      *  Note: This is a reduced model of 2D space charge.
      *
      * @param[in] refpart reference particle
      * @param[inout] cm covariance matrix
      * @param[in] current beam current [A]
      * @param[in] ds step size [m]
      */
     inline void
     space_charge2D_push (
         RefPart const & AMREX_RESTRICT refpart,
         Map6x6 & AMREX_RESTRICT cm,
         amrex::ParticleReal current,
         amrex::ParticleReal ds
     )
     {
         using namespace amrex::literals;
         using amrex::Math::powi;

         // skip calculations for trivial case
         if (current == 0_prt) { return; }
         if (ds == 0_prt) { return; }

         // initialize the linear transport map
         Map6x6 R = Map6x6::Identity();

         // physical constants and reference quantities
         constexpr amrex::ParticleReal c = ablastr::constant::SI::c_v<amrex::ParticleReal>;
         constexpr amrex::ParticleReal ep0 = ablastr::constant::SI::epsilon_0_v<amrex::ParticleReal>;
         using ablastr::constant::math::pi;
         amrex::ParticleReal const mass = refpart.mass;
         amrex::ParticleReal const charge = refpart.charge;
         amrex::ParticleReal const pt_ref = refpart.pt;
         amrex::ParticleReal const betgam2 = powi<2>(pt_ref) - 1_prt;
         amrex::ParticleReal const betgam = std::sqrt(betgam2);
         amrex::ParticleReal const betgam3 = powi<3>(betgam);

         // evaluate the beam space charge perveance from current
         amrex::ParticleReal const IA = 4_prt * pi * ep0 * mass * powi<3>(c) / charge;
         amrex::ParticleReal const Kpv = std::abs(current / IA) * 2_prt / betgam3;

         // evaluate the linear transfer map
         amrex::ParticleReal const sigma2 = cm(1,1) * cm(3,3) - cm(1,3) * cm(1,3);
         amrex::ParticleReal const sigma = std::sqrt(sigma2);
         amrex::ParticleReal const D = (sigma + cm(1,1)) * (sigma + cm(3,3)) - cm(1,3) * cm(1,3);
         amrex::ParticleReal const coeff = Kpv * ds / (2_prt * D);

         R(2,1) = coeff * (sigma + cm(3,3));
         R(2,3) = coeff * (-cm(1,3));
         R(4,1) = R(2,3);
         R(4,3) = coeff * (sigma + cm(1,1));

         // update the beam covariance matrix
         cm = R * cm * R.transpose();
     }

     /** This function pushes the 6x6 beam covariance matrix for a slice
      *  of length ds, using the linear space charge fields in an rms
      *  equivalent 3D ellipsoid, as determined from the beam covariance matrix.
      *  Note: This is a reduced model of 3D space charge.
      *
      * @param[in] refpart reference particle
      * @param[inout] cm covariance matrix
      * @param[in] bunch_charge bunch charge [C]
      * @param[in] ds step size [m]
      */
     void
     space_charge3D_push (
         RefPart const & AMREX_RESTRICT refpart,
         Map6x6 & AMREX_RESTRICT cm,
         amrex::ParticleReal bunch_charge,
         amrex::ParticleReal ds
    );

} // namespace impactx

#endif // IMPACTX_ENVELOPESPACECHARGEPUSH_H
