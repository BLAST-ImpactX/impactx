/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Chad Mitchell, Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "ISRPush.H"
#include "ISRData.H"
#include "InterpolateLinear1D.H"

#include <AMReX_BLProfiler.H>
#include <AMReX_REAL.H>
#include <AMReX_SPACE.H>
#include <AMReX_Gpu.H>
#include <AMReX_Random.H>
#include <AMReX_Print.H>
#include <AMReX_Math.H>

namespace impactx::particles::wakefields
{

    void ISRPush (
        ImpactXParticleContainer & pc,
        amrex::ParticleReal slice_ds,
        amrex::ParticleReal rc,
        [[maybe_unused]] int isr_order,
        [[maybe_unused]] bool isr_on_ref_part
    )
    {
        BL_PROFILE("impactx::particles::wakefields::ISRPush")

        using namespace amrex::literals;
        using amrex::Math::powi;

        // Physical constants and reference quantities
        amrex::ParticleReal const mc_SI = pc.GetRefParticle().mass * (ablastr::constant::SI::c);
        amrex::ParticleReal const gamma_ref = pc.GetRefParticle().gamma();
        amrex::ParticleReal const bg_ref = pc.GetRefParticle().beta_gamma();
        amrex::ParticleReal const r_e = pc.GetRefParticle().radius_classical_m();
        amrex::ParticleReal const hbar = (ablastr::constant::SI::hbar);
        amrex::ParticleReal const lambda_e = hbar/mc_SI;

        // Obtain constants for force normalization
        amrex::ParticleReal const B_normal = bg_ref/std::abs(rc);
        amrex::ParticleReal const c1 = 2.0_prt/3.0_prt * r_e * slice_ds * powi<2>(B_normal);
        amrex::ParticleReal const c2 = B_normal * lambda_e;
        amrex::ParticleReal const dp_ref = -c1 * bg_ref;

        // Coefficients of the Taylor expansion of polynomials g and h
        amrex::ParticleReal const g0 = 1_prt;
        amrex::ParticleReal const g1 = -55_prt*std::sqrt(3_prt)/16_prt;
        amrex::ParticleReal const g2 = 48_prt;
        // amrex::ParticleReal const g3 = -8855_prt*std::sqrt(3_prt)/32_prt;
        amrex::ParticleReal const h1 = 55_prt/(16_prt*std::sqrt(3_prt));
        amrex::ParticleReal const h2 = -28_prt;
        amrex::ParticleReal const h3 = 14245_prt*std::sqrt(3_prt)/64_prt;

        // Access tabulated g, h data (outside loop over refinement levels)
        ISRData const isr_data;
        amrex::Real const chi_bin_size = isr_data.chi_bin_size;
        int const chi_nbins = isr_data.chi_nbins;
        #ifdef AMREX_USE_GPU
            const auto* g_ptr = isr_data.g_function.device_const().data();
            const auto* h_ptr = isr_data.h_function.device_const().data();
        #else
            const auto* g_ptr = isr_data.g_function.host_const().data();
            const auto* h_ptr = isr_data.h_function.host_const().data();
        #endif

        // Loop over refinement levels
        int const nLevel = pc.finestLevel();
        for (int lev = 0; lev <= nLevel; ++lev)
        {
            // Loop over all particle boxes
            using ParIt = ImpactXParticleContainer::iterator;

            for (ParIt pti(pc, lev); pti.isValid(); ++pti)
            {
                const int np = pti.numParticles();

                // Access data from StructOfArrays (soa)
                auto& soa_real = pti.GetStructOfArrays().GetRealData();

                amrex::ParticleReal* const AMREX_RESTRICT part_px = soa_real[RealSoA::px].dataPtr();
                amrex::ParticleReal* const AMREX_RESTRICT part_py = soa_real[RealSoA::py].dataPtr();
                amrex::ParticleReal* const AMREX_RESTRICT part_pt = soa_real[RealSoA::pt].dataPtr();

                // Gather particles and push momentum
                amrex::ParallelForRNG(np, [=] AMREX_GPU_DEVICE (int i, amrex::RandomEngine const & engine)
                {
                    // Access SoA Real data
                    amrex::ParticleReal & AMREX_RESTRICT px = part_px[i];
                    amrex::ParticleReal & AMREX_RESTRICT py = part_py[i];
                    amrex::ParticleReal & AMREX_RESTRICT pt = part_pt[i];

                    // Standard normal random variable used to kick this particle
                    amrex::ParticleReal const xi = amrex::RandomNormal(0.0,1.0,engine);

                    // Relativistic beta*gamma for this particle
                    amrex::ParticleReal const gamma = gamma_ref - bg_ref*pt;
                    amrex::ParticleReal const bg = std::sqrt(powi<2>(gamma)-1_prt);

                    // Value of ISR kick in the total momentum (normalized by mc)
                    amrex::ParticleReal const tau = c1 * bg;
                    amrex::ParticleReal const chi = c2 * bg;

                    // Check the order of quantum corrections
                    amrex::ParticleReal g = 0_prt;
                    amrex::ParticleReal h = 0_prt;
                    amrex::ParticleReal chi_max = 0.02_prt;
                    if (isr_order == 1 && chi < chi_max) {
                       g = g0;
                       h = h1*chi;
                    } else if (isr_order == 2 && chi < chi_max) {
                       g = g0 + g1*chi;
                       h = h1*chi + h2*powi<2>(chi);
                    } else if (isr_order == 3 && chi < chi_max) {
                       g = g0 + g1*chi + g2*powi<2>(chi);
                       h = h1*chi + h2*powi<2>(chi) + h3*powi<3>(chi);
                    } else {
                       g = (chi < 0_rt || chi > 2_rt)? 0_rt : InterpolateLinear1D(chi, g_ptr, chi_nbins, 0_rt, 1_rt / chi_bin_size);
                       amrex::ParticleReal h_inv_chi2 = (chi < 0_rt || chi > 2_rt)? 0_rt : InterpolateLinear1D(chi, h_ptr, chi_nbins, 0_rt, 1_rt / chi_bin_size);
                       h = h_inv_chi2 * powi<2>(chi);
                    }

                    // Value of the ISR kick in total momentum (relative to total momentum):
                    amrex::ParticleReal dp = -tau*g + std::sqrt(tau*h)*xi;

                    if (isr_on_ref_part) {
                        dp -= dp_ref;
                    }

                    // Final value of updated particle gamma:
                    amrex::ParticleReal const bg_f = bg*(1_prt + dp);
                    amrex::ParticleReal const gamma_f = std::sqrt(1_prt + powi<2>(bg_f));

                    // Update momentum
                    px = px * (1_prt + dp);
                    py = py * (1_prt + dp);
                    pt = (gamma_ref - gamma_f)/(bg_ref);

                });

            } // End loop over all particle boxes
        } // End mesh-refinement level loop

        amrex::Gpu::streamSynchronize();

        // Update the reference particle (if isr_ref_part is set):
        RefPart ref = pc.GetRefParticle();

        if (isr_on_ref_part) {

           // Update reference particle momentum
           ref.px = ref.px * (1_prt + dp_ref);
           ref.py = ref.py * (1_prt + dp_ref);
           ref.pz = ref.pz * (1_prt + dp_ref);

           amrex::ParticleReal const p2_ref = powi<2>(ref.px) + powi<2>(ref.py) + powi<2>(ref.pz);
           ref.pt = -std::sqrt(p2_ref + 1_prt);

           pc.SetRefParticle(ref);

        }

   }
} // namespace impactx::particles::wakefields
