/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#include "CollectLost.H"

#include <AMReX_BLassert.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_Particle.H>
#include <AMReX_ParticleTransformation.H>
#include <AMReX_RandomEngine.H>

#include <limits>


namespace impactx
{
    /** Copy a lost particle to the container of lost particles
     *
     * The destination has the attributes as set up in @see prepare_lost_particle_container
     */
    struct CopyAndMarkNegative
    {
        amrex::ParticleReal s_lost; //!< position s in meters where particle got lost

        using SrcData = ImpactXParticleContainer::ParticleTileType::ConstParticleTileDataType;
        using DstData = ImpactXParticleContainer::ParticleTileType::ParticleTileDataType;

        AMREX_GPU_HOST_DEVICE
        void operator() (DstData const &dst, SrcData const &src, int src_ip, int dst_ip) const noexcept
        {
            dst.m_idcpu[dst_ip] = src.m_idcpu[src_ip];
            for (int j = 0; j < SrcData::NAR; ++j)
                dst.m_rdata[j][dst_ip] = src.m_rdata[j][src_ip];
            // the first runtime attribute in the destination is s_lost
            for (int j = 0; j < src.m_num_runtime_real; ++j)
                dst.m_runtime_rdata[j + 1][dst_ip] = src.m_runtime_rdata[j][src_ip];

            // unused: integer compile-time or runtime attributes
            //for (int j = 0; j < SrcData::NAI; ++j)
            //    dst.m_idata[j][dst_ip] = src.m_idata[j][src_ip];
            //for (int j = 0; j < src.m_num_runtime_int; ++j)
            //    dst.m_runtime_idata[j][dst_ip] = src.m_runtime_idata[j][src_ip];

            // flip id to positive in destination
            amrex::ParticleIDWrapper{dst.m_idcpu[dst_ip]}.make_valid();

            // remember the current s of the ref particle when lost
            dst.m_runtime_rdata[0][dst_ip] = s_lost;
        }
    };

    /** Give the container of lost particles the attributes of the beam
     *
     * Its first runtime attribute is "s_lost", followed by the runtime attributes of the
     * beam in the same order. Elements and users can add attributes to the beam at any time.
     *
     * The attributes of a particle container must be the same on all MPI ranks. Call this on
     * all ranks, also on those that did not lose particles.
     *
     * @param[in] source the beam particle container
     * @param[in,out] dest the container of lost particles
     */
    void prepare_lost_particle_container (
        ImpactXParticleContainer & source,
        ImpactXParticleContainer & dest
    )
    {
        // attributes are only ever added
        if (dest.NumRealComps() == source.NumRealComps() + 1 &&
            dest.NumIntComps() == source.NumIntComps())
        {
            return;
        }

        if (!dest.HasRealComp("s_lost"))
        {
            dest.AddRealComp("s_lost");
        }
        for (auto const & name : source.GetRealSoANames())
        {
            if (dest.HasRealComp(name)) { continue; }
            dest.AddRealComp(name);

            // the beam did not have this attribute when the particles so far were lost
            int const index = dest.GetRealCompIndex(name);
            for (int lev = 0; lev <= dest.finestLevel(); ++lev) {
                for (ImpactXParticleContainer::iterator pti(dest, lev); pti.isValid(); ++pti) {
                    auto * const AMREX_RESTRICT data =
                        pti.GetStructOfArrays().GetRealData(index).data();
                    amrex::ParallelFor(pti.numParticles(), [=] AMREX_GPU_DEVICE (int ip) {
                        data[ip] = std::numeric_limits<amrex::ParticleReal>::quiet_NaN();
                    });
                }
            }
        }
        for (auto const & name : source.GetIntSoANames())
        {
            if (!dest.HasIntComp(name)) { dest.AddIntComp(name); }
        }

        // particles are copied by the position of their attributes
        for (auto const & name : source.GetRealSoANames())
        {
            int const index = source.GetRealCompIndex(name);
            int const shift = index < ImpactXParticleContainer::NArrayReal ? 0 : 1;
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dest.GetRealCompIndex(name) == index + shift,
                                             "Source and destination Real attributes misaligned!");
        }
        for (auto const & name : source.GetIntSoANames())
        {
            int const index = source.GetIntCompIndex(name);
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dest.GetIntCompIndex(name) == index,
                                             "Source and destination Int attributes misaligned!");
        }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(source.NumRealComps() + 1 == dest.NumRealComps(),
                                         "Source and destination have different Real attributes!");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(source.NumIntComps() == dest.NumIntComps(),
                                         "Source and destination have different Int attributes!");
    }

    void collect_lost_particles (ImpactXParticleContainer& source)
    {
        BL_PROFILE("impactX::collect_lost_particles");

        // the lost-particle container holds particles at fixed s
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(source.GetCoordSystem() == CoordSystem::s,
                                         "collect_lost_particles: the particles must be at fixed s.");

        // on all MPI ranks: whether particles may have been marked lost can differ between ranks
        ImpactXParticleContainer& dest = *source.GetLostParticleContainer();
        prepare_lost_particle_container(source, dest);

        // nothing since the last collection can have marked particles lost
        if (!source.may_have_lost_particles())
        {
            // checked in builds with assertions: an operation that marked particles lost
            // without recording it would leave them in the beam
            AMREX_ASSERT_WITH_MESSAGE(
                source.TotalNumberOfParticles(false, true) ==
                    source.TotalNumberOfParticles(true, true),
                "collect_lost_particles: particles are marked lost, but nothing since the "
                "last collection called set_may_have_lost_particles(true)."
            );
            return;
        }

        using SrcData = ImpactXParticleContainer::ParticleTileType::ConstParticleTileDataType;

        RefPart const ref_part = source.GetRefParticle();
        auto const s_lost = ref_part.s;

        // have to resize here, not in the constructor because grids have not
        // been built when constructor was called.
        dest.reserveData();
        dest.resizeData();

        // copy all particles marked with a negative ID from source to destination
        int const nLevel = source.finestLevel();
        for (int lev = 0; lev <= nLevel; ++lev) {
            // loop over all particle boxes
            using ParIt = ImpactXParticleContainer::iterator;
            auto& plevel = source.GetParticles(lev);

            // TODO: is it safe to add OpenMP parallelism here?
            for (ParIt pti(source, lev); pti.isValid(); ++pti) {
                auto index = std::make_pair(pti.index(), pti.LocalTileIndex());
                if (plevel.find(index) == plevel.end()) continue;

                auto& ptile_source = plevel.at(index);
                auto const np = ptile_source.numParticles();
                if (np == 0) continue;  // no particles in source tile

                // we will copy particles that were marked as lost, with a negative id
                auto const predicate = [] AMREX_GPU_HOST_DEVICE (const SrcData& src, int ip)
                /* NVCC 11.3.109 chokes in C++17 on this: noexcept */
                {
                    return !amrex::ConstParticleIDWrapper{src.m_idcpu[ip]}.is_valid();
                };

                auto& ptile_dest = dest.DefineAndReturnParticleTile(
                        lev, pti.index(), pti.LocalTileIndex());

                // count how many particles we will copy
                amrex::ReduceOps<amrex::ReduceOpSum> reduce_op;
                amrex::ReduceData<int> reduce_data(reduce_op);
                {
                    auto const src_data = ptile_source.getConstParticleTileData();

                    reduce_op.eval(np, reduce_data, [=] AMREX_GPU_HOST_DEVICE (int ip)
                    {
                        return predicate(src_data, ip);
                    });
                }
                int const np_to_move = amrex::get<0>(reduce_data.value());
                if (np_to_move == 0) continue;  // no particles to move from source tile

                // allocate memory in destination
                int const dst_index = ptile_dest.numParticles();
                ptile_dest.resize(dst_index + np_to_move);

                // copy particles
                //   skipped in loop below: integer compile-time or runtime attributes
                AMREX_ALWAYS_ASSERT(SrcData::NAI == 0);
                AMREX_ALWAYS_ASSERT(ptile_source.NumRuntimeIntComps() == 0);

                amrex::filterAndTransformParticles(
                    ptile_dest,
                    ptile_source,
                    predicate,
                    CopyAndMarkNegative{s_lost},
                    0,
                    dst_index
                );

                // remove particles with negative ids in source
                amrex::removeInvalidParticles(ptile_source);
            } // particle tile loop
        } // lev

        source.set_may_have_lost_particles(false);
    }
} // namespace impactx
