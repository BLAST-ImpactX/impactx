/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_PUSH_ADJOINT_H
#define IMPACTX_PUSH_ADJOINT_H

#ifdef ImpactX_ADJOINT

#include "particles/AdjointState.H"
#include "particles/ImpactXParticleContainer.H"
#include "particles/PushAll.H"  // push_reference_particle
#include "elements/helper/Pusher.H"
#include "elements/mixin/alignment.H"
#include "elements/mixin/beamoptic.H"  // impactx::ParallelFor, detail::load_pdata/store_pdata
#include "elements/mixin/traits.H"

#include <AMReX_BLProfiler.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_Reduce.H>
#include <AMReX_SIMD.H>

#include <string>
#include <type_traits>
#include <utility>


namespace impactx
{
namespace adjoint_detail
{
    /** Store a per-particle gradient contribution into a flat scratch buffer.
     *
     * Scalar/GPU (integral index): a single write. SIMD: a register write of
     * @c IndexType::width lanes. amrex::ParallelForSIMD only emits full-width
     * chunks with @c i+WIDTH<=n plus a scalar (width-1) remainder, so the writes
     * always stay within @c [0,np) -- the scratch needs no padding.
     */
    template <typename ValType, typename IndexType>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    void store_grad (ValType const & AMREX_RESTRICT val,
                     amrex::ParticleReal * AMREX_RESTRICT ptr,
                     IndexType const i)
    {
        if constexpr (std::is_integral_v<IndexType>) {
            ptr[i] = val;
        } else {
#ifdef AMREX_USE_SIMD
            val.copy_to(&ptr[i.index], amrex::simd::stdx::element_aligned);
#else
            amrex::ignore_unused(val, ptr, i);
#endif
        }
    }

    /** Per-particle reverse-mode (VJP) functor for a single element slice.
     *
     * Back-tracking with gradients, fused into one pass over the particle data. Per
     * particle, it
     *   1. recovers the slice INPUT primal with the element's own inverse push: the
     *      ordinary particle push of the reversed element (no tape), and
     *   2. applies the VJP of the forward element at that input primal: it overwrites
     *      the cotangents with J^T g and writes the parameter-gradient contributions
     *      into a scratch buffer for a subsequent reduction.
     * Mirrors detail::PushSingleParticle (same SIMD load/write-back machinery). Works
     * for scalar (CPU/GPU) and SIMD index types.
     *
     * @tparam T_Pusher a prepared pusher providing phasespace_adjoint (mixin::Adjoint),
     *                  @see elements::make_particle_pusher
     */
    template <typename T_Pusher>
    struct AdjointSingleParticle
    {
        static constexpr int n_param =
            static_cast<int>(T_Pusher::adjoint_param_names.size());
        static_assert(n_param >= 1,
            "AdjointSingleParticle currently assumes at least one differentiable parameter.");

        AdjointSingleParticle (
            T_Pusher inverse,
            RefPart ref_entrance,
            T_Pusher forward,
            RefPart ref_exit,
            amrex::ParticleReal* AMREX_RESTRICT part_x,
            amrex::ParticleReal* AMREX_RESTRICT part_y,
            amrex::ParticleReal* AMREX_RESTRICT part_t,
            amrex::ParticleReal* AMREX_RESTRICT part_px,
            amrex::ParticleReal* AMREX_RESTRICT part_py,
            amrex::ParticleReal* AMREX_RESTRICT part_pt,
            amrex::ParticleReal* AMREX_RESTRICT g_x,
            amrex::ParticleReal* AMREX_RESTRICT g_y,
            amrex::ParticleReal* AMREX_RESTRICT g_t,
            amrex::ParticleReal* AMREX_RESTRICT g_px,
            amrex::ParticleReal* AMREX_RESTRICT g_py,
            amrex::ParticleReal* AMREX_RESTRICT g_pt,
            uint64_t* AMREX_RESTRICT part_idcpu,
            amrex::ParticleReal* AMREX_RESTRICT grad_scratch,
            int np)
            : m_inverse(std::move(inverse)), m_ref_entrance(std::move(ref_entrance)),
              m_forward(std::move(forward)), m_ref_exit(std::move(ref_exit)),
              m_part_x(part_x), m_part_y(part_y), m_part_t(part_t),
              m_part_px(part_px), m_part_py(part_py), m_part_pt(part_pt),
              m_g_x(g_x), m_g_y(g_y), m_g_t(g_t),
              m_g_px(g_px), m_g_py(g_py), m_g_pt(g_pt),
              m_part_idcpu(part_idcpu),
              m_grad_scratch(grad_scratch), m_np(np)
        {
        }

        template <typename IndexType>
        AMREX_GPU_DEVICE AMREX_FORCE_INLINE
        void operator() (IndexType const i) const
        {
            using namespace impactx::elements::mixin::detail;  // load_pdata / store_pdata

            // load primal phase space and cotangents (scalar refs or SIMD registers)
            decltype(auto) x   = load_pdata(m_part_x,  i);
            decltype(auto) y   = load_pdata(m_part_y,  i);
            decltype(auto) t   = load_pdata(m_part_t,  i);
            decltype(auto) px  = load_pdata(m_part_px, i);
            decltype(auto) py  = load_pdata(m_part_py, i);
            decltype(auto) pt  = load_pdata(m_part_pt, i);
            decltype(auto) gx  = load_pdata(m_g_x,  i);
            decltype(auto) gy  = load_pdata(m_g_y,  i);
            decltype(auto) gt  = load_pdata(m_g_t,  i);
            decltype(auto) gpx = load_pdata(m_g_px, i);
            decltype(auto) gpy = load_pdata(m_g_py, i);
            decltype(auto) gpt = load_pdata(m_g_pt, i);
            decltype(auto) idcpu = load_pdata(m_part_idcpu, i);

            using RealType = std::decay_t<decltype(x)>;

            // 1. slice OUTPUT -> INPUT primal: the reversed element's own push (M^-1)
            m_inverse(x, y, t, px, py, pt, idcpu, m_ref_entrance);

            // 2. J^T of the forward element at the INPUT primal, and parameter gradients
            RealType grad_local[n_param];
            for (int p = 0; p < n_param; ++p) { grad_local[p] = RealType(amrex::ParticleReal(0)); }

            m_forward.phasespace_adjoint(
                x, y, t, px, py, pt,
                gx, gy, gt, gpx, gpy, gpt,
                grad_local, idcpu, m_ref_exit);

            for (int p = 0; p < n_param; ++p) {
                store_grad(grad_local[p], m_grad_scratch + p * m_np, i);
            }

            // SIMD: write the recovered primal and the cotangents back to memory.
            // On scalar/GPU paths load_pdata returned references, so this is a no-op.
#ifdef AMREX_USE_SIMD
            if constexpr (amrex::simd::is_vectorized<T_Pusher>)
            {
                using IdCpuType = std::decay_t<decltype(idcpu)>;
                constexpr auto P = &T_Pusher::template phasespace_adjoint<RealType, IdCpuType>;
                store_pdata<P, 0,  true>(x,   m_part_x,  i);
                store_pdata<P, 1,  true>(y,   m_part_y,  i);
                store_pdata<P, 2,  true>(t,   m_part_t,  i);
                store_pdata<P, 3,  true>(px,  m_part_px, i);
                store_pdata<P, 4,  true>(py,  m_part_py, i);
                store_pdata<P, 5,  true>(pt,  m_part_pt, i);
                store_pdata<P, 6,  true>(gx,  m_g_x,  i);
                store_pdata<P, 7,  true>(gy,  m_g_y,  i);
                store_pdata<P, 8,  true>(gt,  m_g_t,  i);
                store_pdata<P, 9,  true>(gpx, m_g_px, i);
                store_pdata<P, 10, true>(gpy, m_g_py, i);
                store_pdata<P, 11, true>(gpt, m_g_pt, i);
            }
#endif
        }

    private:
        T_Pusher m_inverse;       //!< reversed element, prepared at the slice entrance
        RefPart m_ref_entrance;   //!< reference particle at the slice entrance
        T_Pusher m_forward;       //!< forward element, prepared at the slice exit
        RefPart m_ref_exit;       //!< reference particle at the slice exit
        amrex::ParticleReal* const AMREX_RESTRICT m_part_x;
        amrex::ParticleReal* const AMREX_RESTRICT m_part_y;
        amrex::ParticleReal* const AMREX_RESTRICT m_part_t;
        amrex::ParticleReal* const AMREX_RESTRICT m_part_px;
        amrex::ParticleReal* const AMREX_RESTRICT m_part_py;
        amrex::ParticleReal* const AMREX_RESTRICT m_part_pt;
        amrex::ParticleReal* const AMREX_RESTRICT m_g_x;
        amrex::ParticleReal* const AMREX_RESTRICT m_g_y;
        amrex::ParticleReal* const AMREX_RESTRICT m_g_t;
        amrex::ParticleReal* const AMREX_RESTRICT m_g_px;
        amrex::ParticleReal* const AMREX_RESTRICT m_g_py;
        amrex::ParticleReal* const AMREX_RESTRICT m_g_pt;
        uint64_t* const AMREX_RESTRICT m_part_idcpu;
        amrex::ParticleReal* const AMREX_RESTRICT m_grad_scratch;
        int m_np;
    };
} // namespace adjoint_detail

    /** Back-track one element slice of a whole beam, with gradients.
     *
     * This is @c push_all for a reversed element (i.e., back-tracking), fused with the
     * VJP of the forward element. The reference particle is pushed through the
     * reversed element (slice exit -> entrance) and the reversed element is prepared
     * from it, exactly as @c push_all does. Per particle, one fused pass then recovers
     * the slice input primal with the reversed element's push, propagates the
     * cotangents in place (J^T of the forward element, prepared from the exit
     * reference particle like the forward push), and accumulates the parameter
     * gradients (reduced over particles, this rank only). No tape is used.
     * Backend-general: scalar CPU/GPU and CPU SIMD via impactx::ParallelFor.
     *
     * @tparam T_GPU the element's GPU type, providing phasespace_adjoint
     * @param[in,out] pc beam particle container (carries primal + cotangent components)
     * @param[in] adj cotangent component indices
     * @param[in] element the element's GPU state, reversed for back-tracking
     * @param[in,out] grad_out length-n_param array; the per-element parameter
     *                gradients are accumulated here (+=), so repeated periods sum
     * @param[in] step global step (diagnostics)
     * @param[in] period current period (turn/cycle)
     */
    template <typename T_GPU>
    void push_all_adjoint (
        ImpactXParticleContainer & pc,
        AdjointState const & adj,
        T_GPU const & element,
        amrex::ParticleReal * AMREX_RESTRICT grad_out,
        [[maybe_unused]] int step,
        [[maybe_unused]] int period)
    {
        constexpr int n_param = static_cast<int>(T_GPU::adjoint_param_names.size());

        std::string const profile_name = "impactx::push_adjoint::" + std::string(T_GPU::type);
        BL_PROFILE(profile_name);

        // alignment in the adjoint path is not yet implemented; require aligned elements
        if constexpr (elements::mixin::has_alignment_v<T_GPU>) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!element.misaligned(),
                "adjoint (VJP): element misalignment is not yet supported");
        }

        // on entry: the slice-exit reference particle, as used by the forward beam push
        RefPart & ref_part = pc.GetRefParticle();
        RefPart const ref_exit = ref_part;

        // the forward element, whose VJP we apply
        T_GPU forward_element = element;
        forward_element.reverse();

        // Prepare both pushers exactly once for this element slice:
        //   - the reversed element as in back-tracking: after the reference particle
        //     push (exit -> entrance), from the entrance reference particle
        //   - the forward element as in the forward push: from the exit reference particle
        push_reference_particle(element, ref_part);
        auto const [inverse, forward] = [&] {
            BL_PROFILE("impactx::prepare");
            return std::pair{
                elements::make_particle_pusher(element, ref_part),
                elements::make_particle_pusher(forward_element, ref_exit)
            };
        }();
        using Pusher = std::decay_t<decltype(inverse)>;
        static_assert(std::is_same_v<Pusher, T_GPU>,
            "adjoint (VJP): elements with a separate pusher type are not yet supported");

        amrex::ParticleReal local_grad[n_param] = {};

        int const nLevel = pc.finestLevel();
        for (int lev = 0; lev <= nLevel; ++lev)
        {
            using ParIt = ImpactXParticleContainer::iterator;
            for (ParIt pti(pc, lev); pti.isValid(); ++pti)
            {
                int const np = pti.numParticles();
                if (np == 0) { continue; }

                auto & soa = pti.GetStructOfArrays();
                amrex::ParticleReal* AMREX_RESTRICT part_x  = soa.GetRealData(RealSoA::x).dataPtr();
                amrex::ParticleReal* AMREX_RESTRICT part_y  = soa.GetRealData(RealSoA::y).dataPtr();
                amrex::ParticleReal* AMREX_RESTRICT part_t  = soa.GetRealData(RealSoA::t).dataPtr();
                amrex::ParticleReal* AMREX_RESTRICT part_px = soa.GetRealData(RealSoA::px).dataPtr();
                amrex::ParticleReal* AMREX_RESTRICT part_py = soa.GetRealData(RealSoA::py).dataPtr();
                amrex::ParticleReal* AMREX_RESTRICT part_pt = soa.GetRealData(RealSoA::pt).dataPtr();
                uint64_t* AMREX_RESTRICT part_idcpu = soa.GetIdCPUData().dataPtr();

                amrex::ParticleReal* AMREX_RESTRICT g_x  = soa.GetRealData(adj.gx).dataPtr();
                amrex::ParticleReal* AMREX_RESTRICT g_y  = soa.GetRealData(adj.gy).dataPtr();
                amrex::ParticleReal* AMREX_RESTRICT g_t  = soa.GetRealData(adj.gt).dataPtr();
                amrex::ParticleReal* AMREX_RESTRICT g_px = soa.GetRealData(adj.gpx).dataPtr();
                amrex::ParticleReal* AMREX_RESTRICT g_py = soa.GetRealData(adj.gpy).dataPtr();
                amrex::ParticleReal* AMREX_RESTRICT g_pt = soa.GetRealData(adj.gpt).dataPtr();

                // scratch for the per-particle parameter-gradient contributions
                // (every entry [p*np + i] is written by the functor below)
                amrex::Gpu::DeviceVector<amrex::ParticleReal> scratch(
                    std::size_t(np) * n_param);
                amrex::ParticleReal* AMREX_RESTRICT gs = scratch.dataPtr();

                adjoint_detail::AdjointSingleParticle<Pusher> const func(
                    inverse, ref_part, forward, ref_exit,
                    part_x, part_y, part_t, part_px, part_py, part_pt,
                    g_x, g_y, g_t, g_px, g_py, g_pt,
                    part_idcpu, gs, np);

                // same scalar/SIMD choice as the element's own phase-space push, so the
                // inverse push recovers the primal exactly as back-tracking does
                impactx::ParallelFor<
                    Pusher, elements::mixin::detail::push_simd_ps<Pusher>::value>(np, func);
                amrex::Gpu::streamSynchronize();

                for (int p = 0; p < n_param; ++p) {
                    local_grad[p] += amrex::Reduce::Sum(np, gs + std::size_t(p) * np);
                }
            } // tiles
        } // levels

        for (int p = 0; p < n_param; ++p) { grad_out[p] += local_grad[p]; }
    }

} // namespace impactx

/** Explicit-instantiation control for push_all_adjoint<T> (mirrors the forward macros).
 *  The guard is inside the macro so element headers / .cpp call it unconditionally. */
#define IMPACTX_PUSH_ADJOINT_EXTERN_TEMPLATE(ElementType) \
    extern template void impactx::push_all_adjoint<ElementType>( \
        impactx::ImpactXParticleContainer &, impactx::AdjointState const &, \
        ElementType const &, amrex::ParticleReal *, int, int);

#define IMPACTX_PUSH_ADJOINT_INSTANTIATE(ElementType) \
    template void impactx::push_all_adjoint<ElementType>( \
        impactx::ImpactXParticleContainer &, impactx::AdjointState const &, \
        ElementType const &, amrex::ParticleReal *, int, int);

#else // !ImpactX_ADJOINT

// no-ops so element headers / .cpp can call these unconditionally
#define IMPACTX_PUSH_ADJOINT_EXTERN_TEMPLATE(ElementType)
#define IMPACTX_PUSH_ADJOINT_INSTANTIATE(ElementType)

#endif // ImpactX_ADJOINT

#endif // IMPACTX_PUSH_ADJOINT_H
