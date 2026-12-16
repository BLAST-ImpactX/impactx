/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#include "ImpactXParticleContainer.H"
#include "ChargeDeposition.H"
#include "initialization/Algorithms.H"

#include <ablastr/coarsen/average.H>
#include <ablastr/utils/Communication.H>
#include <ablastr/particles/DepositCharge.H>

#include <AMReX.H>
#include <AMReX_AmrParGDB.H>
#include <AMReX_BLProfiler.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParticleTile.H>

#ifdef AMREX_USE_OMP
#   include <omp.h>
#endif

#include <array>
#include <cstddef>


namespace impactx
{
    std::unordered_map<int, std::pair<amrex::MultiFab, amrex::MultiFab>>
    flatten_charge_to_2D (
        std::unordered_map<int, amrex::MultiFab> const & rho,
        amrex::Box domain_3d
    )
    {
        std::unordered_map<int, std::pair<amrex::MultiFab, amrex::MultiFab>> rho_2d;

        int const finest_level = rho.size() - 1;
        for (int lev = 0; lev <= finest_level; ++lev) {
            auto const & rho_at_level = rho.at(lev);
            amrex::Box const domain_lev = amrex::convert(
                lev == 0 ? domain_3d : rho_at_level.boxArray().minimalBox(),
                rho_at_level.ixType()
            );

            int const z_dir = 2;

            // Project the deposited 3D charge density to x-y for the 2D
            // space-charge solve. We must include *all* guard cells to conserve
            // charge:
            //  - z guards: with a single longitudinal cell and higher-order
            //    particle shapes, part of each particle's charge is deposited
            //    outside the valid z nodes: summed into the plane.
            //  - transverse (x/y) guards at internal box seams: that charge
            //    belongs to a neighbouring box's valid node and is folded back
            //    in across the seam.
            //
            // The open transverse boundary is non-periodic, so charge deposited
            // outside the domain is dropped (open BC).
            //
            // NOTE: this requires the *raw* deposited rho, i.e. DepositCharge
            // must NOT SumBoundary it for the 2D path, otherwise the valid nodes
            // are folded twice and the charge is double counted.
            auto const & ma = rho_at_level.const_arrays();

            rho_2d.erase(lev);
            rho_2d.emplace(
                lev,
                amrex::ReduceToPlaneMF2<amrex::ReduceOpSum>(
                    z_dir, domain_lev, rho_at_level,
                    [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
                    {
                        return ma[b](i,j,k);
                    },
                    rho_at_level.nGrowVect(),            // include z + transverse guards
                    amrex::Periodicity::NonPeriodic()    // open transverse boundary
                )
            );
        }

        return rho_2d;
    }

    std::unordered_map<int, amrex::MultiFab>
    project_charge_to_2D (
        std::unordered_map<int, amrex::MultiFab> const & rho,
        amrex::Box domain_3d
    )
    {
        std::unordered_map<int, amrex::MultiFab> rho_2d;
        auto rho_2d_pairs = flatten_charge_to_2D(rho, domain_3d);
        for (auto & [lev, rho_2d_pair] : rho_2d_pairs) {
            rho_2d.emplace(lev, std::move(rho_2d_pair.second));
        }
        return rho_2d;
    }

#ifndef AMREX_USE_GPU
namespace
{
    /** Largest total size of the per-thread charge arrays of the whole-box deposition
     *
     * Above this, DepositCharge uses tile-sized arrays, which need a Redistribute
     * of the particles into the tiles of their positions.
     */
    constexpr std::size_t max_whole_box_deposit_bytes = std::size_t(1) << 30;  // 1 GiB

    /** Deposit with shape order N into one array per OpenMP thread that spans the whole box
     *
     * Particles may be in any tile of the box. Each thread deposits the particles of the
     * tiles it iterates over into its own array, which is then added to rho.
     *
     * @param pc the particle container, with a single box on level 0
     * @param rho_at_level charge density on level 0
     * @param gm geometry of level 0
     * @param charge charge of the reference particle in C
     */
    template<int depos_order>
    void
    deposit_into_whole_box (
        ImpactXParticleContainer & pc,
        amrex::MultiFab & rho_at_level,
        amrex::Geometry const & gm,
        amrex::ParticleReal const charge
    )
    {
        using namespace amrex::literals;

        // the box with guard nodes, at its lower end in index and physical space
        amrex::Box const box = rho_at_level.fabbox(0);
        amrex::RealBox const grid_box{box, gm.CellSize(), gm.ProbLo()};
        amrex::XDim3 const xyzmin = {grid_box.lo(0), grid_box.lo(1), grid_box.lo(2)};
        amrex::Dim3 const lo = amrex::lbound(box);
        amrex::XDim3 const dinv = {1.0_rt/gm.CellSize(0), 1.0_rt/gm.CellSize(1), 1.0_rt/gm.CellSize(2)};

        int const * const ion_lev = nullptr;
        int const n_rz_azimuthal_modes = 0;  // RZ modes (unused)

        // cells of the box, grown by the guard cells that the particle shape does not need
        amrex::IntVect const range = rho_at_level.nGrowVect() - amrex::IntVect(depos_order / 2 + 1);
        amrex::Box const valid_range = amrex::grow(pc.ParticleBoxArray(0)[0], range);
        auto const plo = gm.ProbLoArray();
        auto const dxi = gm.InvCellSizeArray();
        amrex::Box const domain = gm.Domain();

#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        {
            amrex::FArrayBox local_rho(box, 1);
            local_rho.setVal<amrex::RunOn::Host>(0.0_rt);

            using ParIt = ImpactXParticleContainer::iterator;
            for (ParIt pti(pc, 0); pti.isValid(); ++pti) {
                long const np = pti.numParticles();
                auto const & soa_real = pti.GetStructOfArrays().GetRealData();
                amrex::ParticleReal const * const wp = soa_real[RealSoA::w].dataPtr();
                GetParticlePosition<PIdx> const GetPosition(pti);

                // as in ablastr::particles::deposit_charge, but for the whole box
                using CellAssignor = ParIt::CellAssignor;
                auto const ptd = pti.GetParticleTile().getConstParticleTileData();
                long num_out_of_range = 0;
                for (long i = 0; i < np; ++i) {
                    auto const p = ptd[i];
                    if (p.id().is_valid() &&
                        !valid_range.contains(CellAssignor{}(p, plo, dxi, domain))) {
                        ++num_out_of_range;
                    }
                }
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(num_out_of_range == 0,
                    "Particles shape does not fit within the box used for charge deposition");

                doChargeDepositionShapeN<depos_order>(
                    GetPosition, wp, ion_lev, local_rho, np,
                    dinv, xyzmin, lo, charge, n_rz_azimuthal_modes);
            }

            // threads add different parts of the box at the same time
            rho_at_level[0].lockAdd(local_rho, box, box, 0, 0, 1);
        }
    }
} // namespace
#endif

    bool
    ImpactXParticleContainer::DepositIsTileIndependent () const
    {
        if (amrex::ParallelDescriptor::NProcs() != 1) { return false; }
        if (this->finestLevel() != 0) { return false; }

        amrex::BoxArray const & ba = this->ParticleBoxArray(0);
        if (ba.size() != 1) { return false; }

#ifdef AMREX_USE_GPU
        // particles deposit directly into rho, but ablastr::particles::deposit_charge
        // checks that each is in its tile
        return amrex::numTilesInBox(ba[0], do_tiling, tile_size) == 1;
#else
        // memory of the per-thread charge arrays: nodal box with guard nodes
        int nthreads = 1;
#if defined(AMREX_USE_OMP)
        nthreads = omp_get_max_threads();
#endif
        int const num_guards = m_particle_shape.value_or(1) / 2 + 1;
        amrex::Box const box = amrex::grow(amrex::surroundingNodes(ba[0]), num_guards);
        std::size_t const bytes = std::size_t(nthreads) * box.numPts() * sizeof(amrex::Real);
        return bytes <= max_whole_box_deposit_bytes;
#endif
    }

    void
    ImpactXParticleContainer::DepositCharge (
        std::unordered_map<int, amrex::MultiFab> & rho,
        amrex::Vector<amrex::IntVect> const & ref_ratio)
    {
        BL_PROFILE("ImpactXParticleContainer::DepositCharge");

        using namespace amrex::literals; // for _rt and _prt

        if (m_particle_shape.value() < 1)
            throw std::runtime_error("DepositCharge: Particle shape must be >=1");

        // The 2D space-charge model projects rho to x-y in flatten_charge_to_2D,
        // which folds the (transverse and longitudinal) guard-cell charge into
        // the valid nodes itself. We must therefore leave rho *un-summed* here:
        // a SumBoundary would fold the transverse guards a first time and the
        // 2D projection of ReduceToPlaneMF2 a second time, double counting the
        // charge at box seams.
        auto const space_charge = get_space_charge_algo();
        bool const skip_sum_boundary =
            (space_charge == SpaceChargeAlgo::True_2D ||
             space_charge == SpaceChargeAlgo::True_2p5D);

        // a single box: deposit into arrays that span it, not into tile-sized arrays
        bool const whole_box = DepositIsTileIndependent();
        amrex::ignore_unused(whole_box);  // GPU: one tile, which spans the box

        // reset the values in rho to zero
        int const nLevel = this->finestLevel();
        for (int lev = 0; lev <= nLevel; ++lev) {
            rho.at(lev).setVal(0.);
        }

        // loop fine-to-coarse over refinement levels
        for (int lev = nLevel; lev >= 0; --lev) {
            amrex::MultiFab & rho_at_level = rho.at(lev);

            // get simulation geometry information
            amrex::Geometry const & gm = this->Geom(lev);

#ifndef AMREX_USE_GPU
            if (whole_box)
            {
                amrex::ParticleReal const charge = m_refpart.charge;  // in SI [C]
                switch (m_particle_shape.value()) {
                    case 1: deposit_into_whole_box<1>(*this, rho_at_level, gm, charge); break;
                    case 2: deposit_into_whole_box<2>(*this, rho_at_level, gm, charge); break;
                    case 3: deposit_into_whole_box<3>(*this, rho_at_level, gm, charge); break;
                    case 4: deposit_into_whole_box<4>(*this, rho_at_level, gm, charge); break;
                    default: throw std::runtime_error("DepositCharge: Particle shape must be <= 4");
                }
            }
            else
#endif
            // Loop over particle tiles and deposit charge on each level
#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            {
                amrex::FArrayBox local_rho_fab;

                using ParIt = ImpactXParticleContainer::iterator;
                for (ParIt pti(*this, lev); pti.isValid(); ++pti) {
                    // preparing access to particle data: SoA of Reals
                    auto & AMREX_RESTRICT soa_real = pti.GetStructOfArrays().GetRealData();
                    // after https://github.com/BLAST-WarpX/warpx/pull/2838 add const:
                    auto const wp = soa_real[RealSoA::w];
                    int const * const AMREX_RESTRICT ion_lev = nullptr;

                    // physical lower corner of the current box
                    //   Note that this includes guard cells since it is after tilebox.grow
                    amrex::Box tilebox = pti.tilebox();
                    tilebox.grow(rho_at_level.nGrowVect());
                    amrex::RealBox const grid_box{tilebox, gm.CellSize(), gm.ProbLo()};
                    amrex::Real const * const AMREX_RESTRICT xyzmin_ptr = grid_box.lo();

                    // mesh-refinement: for when we do not deposit on the same level
                    // note: would need to communicate the deposited-to boxes afterwards
                    //int const depos_lev = lev;
                    // mesh refinement ratio between lev and depos_lev
                    //auto const rel_ref_ratio = ref_ratio.at(depos_lev) / ref_ratio.at(lev);
                    amrex::ignore_unused(ref_ratio);

                    // in SI [C]
                    amrex::ParticleReal const charge = m_refpart.charge;

                    // lower end and inverse cell size of the mesh to deposit to
                    amrex::XDim3 const xyzmin = {xyzmin_ptr[0], xyzmin_ptr[1], xyzmin_ptr[2]};
                    amrex::XDim3 const dinv = {1.0_rt/gm.CellSize(0), 1.0_rt/gm.CellSize(1), 1.0_rt/gm.CellSize(2)};

                    // RZ modes (unused)
                    int const n_rz_azimuthal_modes = 0;

                    ablastr::particles::deposit_charge<ImpactXParticleContainer>
                            (pti, wp, charge, ion_lev, &rho_at_level,
                             local_rho_fab,
                             m_particle_shape.value(),
                             dinv, xyzmin, n_rz_azimuthal_modes);
                }
            }

            // TODO: Call portion's of WarpX' SyncRho from fine to coarser levels
            //   TODO: do coarsening to a temp, local lev-1 patch
            //   TODO: start communicating this patch into rho_at_level_minus_1
            //   note: this can either move parts from WarpXComm.cpp (SyncRho & AddRhoFromFineLevelandSumBoundary)
            //         or use code from SyncPhi in ABLASTR's PoissonSolve (in opposite order: FP->CP here)
            // needed for solving the levels by levels:
            // - coarser level is initial guess for finer level
            // - coarser level provides boundary values for finer level patch
            // Interpolation from phi[lev] to phi[lev+1]
            // (This provides both the boundary conditions and initial guess for phi[lev+1])

            if (lev > 0) {
                // Allocate rho_cp with the same distribution map as lev
                amrex::BoxArray ba = rho[lev].boxArray();
                const amrex::IntVect &refratio = ref_ratio[lev - 1];
                ba.coarsen(refratio);  // index space is now coarsened

                // Number of guard cells to fill on coarse patch and number of components
                const amrex::IntVect ngrow = (rho[lev].nGrowVect() + refratio - 1) / refratio;  // round up int division
                const int ncomp = 1;  // rho is a scalar
                amrex::MultiFab rho_cp(ba, rho[lev].DistributionMap(), ncomp, ngrow);

                // coarsen the data
                ablastr::coarsen::average::Coarsen(
                    rho_cp,
                    rho[lev],
                    refratio
                );

                // add to the lower level
                const amrex::Periodicity& crse_period = this->Geom(lev - 1).periodicity();

                // On a coarse level, the data in mf_comm comes from the
                // coarse patch of the fine level. They are unfiltered and uncommunicated.
                // We need to add it to the fine patch of the current level.
                amrex::MultiFab fine_lev_cp(
                    rho[lev-1].boxArray(),
                    rho[lev-1].DistributionMap(),
                    1,
                    0);
                fine_lev_cp.setVal(0.0);
                fine_lev_cp.ParallelAdd(
                    rho_cp,
                    0,
                    0,
                    1,
                    rho_cp.nGrowVect(),
                    amrex::IntVect(0),
                    crse_period
                );
                // We now need to create a mask to fix the double counting.
                auto owner_mask = amrex::OwnerMask(fine_lev_cp, crse_period);
                auto const& mma = owner_mask->const_arrays();
                auto const& sma = fine_lev_cp.const_arrays();
                auto const& dma = rho[lev-1].arrays();
                amrex::ParallelFor(
                    fine_lev_cp,
                    amrex::IntVect(0),
                    ncomp,
                    [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k, int n)
                    {
                        if (mma[bno](i,j,k) && sma[bno](i,j,k,n) != 0.0_rt) {
                            dma[bno](i,j,k,n) += sma[bno](i,j,k,n);
                        }
                    }
                );
            } // if (lev > 0)

            // charge filters
            // note: we do this after SyncRho, because the physical (dx) size of
            //       the stencil is different for each level
            // note: we might not be able to do this after SumBoundary because we would then
            //       not have valid filtered values in the guard. We access the guard
            //       when we sum contributions from particles close to the
            //       MR border between levels.
            //ApplyFilterandSumBoundaryRho(lev, lev, rho[lev-1], 0, 1);

            // start async charge communication for this level
            //   (skipped for the 2D model: the 2D projection sums the guards)
            if (!skip_sum_boundary) {
                rho_at_level.SumBoundary_nowait(gm.periodicity());
            }
            //int const comp = 0;
            //rho_at_level.SumBoundary_nowait(comp, comp, rho_at_level.nGrowVect(), gm.periodicity());

        } // lev

        // finalize communication
        if (!skip_sum_boundary) {
            for (int lev = 0; lev <= nLevel; ++lev)
            {
                amrex::MultiFab & rho_at_level = rho.at(lev);
                rho_at_level.SumBoundary_finish();
            }
        }
    }
} // namespace impactx
