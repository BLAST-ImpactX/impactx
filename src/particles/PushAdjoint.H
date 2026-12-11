/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_PUSH_ADJOINT_H
#define IMPACTX_PUSH_ADJOINT_H

#ifdef ImpactX_ADJOINT

#include "particles/AdjointState.H"
#include "particles/ImpactXParticleContainer.H"
#include "particles/PushAll.H"  // push_reference_particle
#include "elements/helper/Pusher.H"
#include "elements/mixin/adjoint.H"
#include "elements/mixin/alignment.H"
#include "elements/mixin/beamoptic.H"  // impactx::ParallelFor, detail::load_pdata/store_pdata
#include "elements/mixin/traits.H"

#include <AMReX_BLProfiler.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_GpuReduce.H>
#include <AMReX_Reduce.H>
#include <AMReX_SIMD.H>

#include <array>
#include <algorithm>
#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>


namespace impactx
{
namespace adjoint_detail
{
    /** Store a per-particle gradient contribution into a flat scratch buffer.
     *
     * Scalar/GPU (integral index): a single write. SIMD: a register write of
     * @c IndexType::width lanes. amrex::ParallelForSIMD only emits full-width
     * chunks with @c i+WIDTH<=np plus a scalar (width-1) remainder, so the writes
     * always stay within the tile's @c [0,np) segment -- the scratch needs no padding.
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

    /** One sum reduction per column: maps a column index to its reduction op and type.
     *
     * A class template (not an expression like @c decltype((void)I, T{})) so that the
     * pack expansion over the column indices is portable to NVCC.
     */
    template <std::size_t>
    struct SumColumn
    {
        using op = amrex::ReduceOpSum;
        using type = amrex::ParticleReal;
    };

    /** Sum at most this many gradients with one of AMReX's tuple reductions
     *  (amrex::ReduceOps). NVCC compiles a tuple reduction of many components very slowly
     *  (more than 30 minutes for 36), so CUDA and HIP builds sum more gradients with a
     *  loop over an array (block_sums), and the other builds with several tuple
     *  reductions. */
    inline constexpr int max_tuple_reduction = 8;

    // block_sums uses the thread and block indices of CUDA and HIP
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    /** The thread blocks of a grid-stride launch over n items: one per
     *  AMREX_GPU_MAX_THREADS items, at most as many as the device runs at once. */
    inline int loop_blocks (amrex::Long n)
    {
        amrex::Long const want = (n + AMREX_GPU_MAX_THREADS - 1) / AMREX_GPU_MAX_THREADS;
        amrex::Long const resident = amrex::Long(amrex::Gpu::Device::numMultiProcessors())
            * (amrex::Gpu::Device::maxThreadsPerMultiProcessor() / AMREX_GPU_MAX_THREADS);
        return static_cast<int>(std::max<amrex::Long>(1, std::min(want, resident)));
    }

    /** Sum N values per item over n items on the GPU, with an array of N sums per thread
     *  in a grid-stride loop and a block reduction per value.
     *
     * @param values values(i, sum): adds the N values of item i to sum[0..N)
     * @return the partial sums, N per thread block (sum them with sum_partials)
     */
    template <int N, typename F>
    amrex::Gpu::DeviceVector<amrex::ParticleReal>
    block_sums (amrex::Long n, F const & values)
    {
        int const nblocks = loop_blocks(n);
        amrex::Gpu::DeviceVector<amrex::ParticleReal> partials(std::size_t(nblocks) * N);
        amrex::ParticleReal * const AMREX_RESTRICT out = partials.dataPtr();
        amrex::launch<AMREX_GPU_MAX_THREADS>(nblocks, amrex::Gpu::gpuStream(),
            [=] AMREX_GPU_DEVICE () noexcept
            {
                amrex::ParticleReal sum[N];
                for (int k = 0; k < N; ++k) { sum[k] = 0; }
                amrex::Long const stride = amrex::Long(AMREX_GPU_MAX_THREADS) * gridDim.x;
                for (amrex::Long i = amrex::Long(AMREX_GPU_MAX_THREADS) * blockIdx.x
                                     + threadIdx.x; i < n; i += stride)
                {
                    values(i, sum);
                }
                for (int k = 0; k < N; ++k) {
                    amrex::ParticleReal const block =
                        amrex::Gpu::blockReduceSum<AMREX_GPU_MAX_THREADS>(sum[k]);
                    if (threadIdx.x == 0) { out[std::size_t(blockIdx.x) * N + k] = block; }
                }
            });
        return partials;
    }

    /** The sums of the partial sums of block_sums, on the host in block order. */
    template <int N>
    std::array<amrex::ParticleReal, N>
    sum_partials (std::vector<amrex::Gpu::DeviceVector<amrex::ParticleReal>> const & partials)
    {
        std::vector<std::vector<amrex::ParticleReal>> host(partials.size());
        for (std::size_t t = 0; t < partials.size(); ++t) {
            host[t].resize(partials[t].size());
            amrex::Gpu::copyAsync(amrex::Gpu::deviceToHost,
                                  partials[t].begin(), partials[t].end(), host[t].begin());
        }
        amrex::Gpu::streamSynchronize();
        std::array<amrex::ParticleReal, N> sum{};
        for (auto const & h : host) {
            for (std::size_t b = 0; b < h.size() / N; ++b) {
                for (int k = 0; k < N; ++k) { sum[k] += h[b * N + k]; }
            }
        }
        return sum;
    }
#endif

    /** Sum each column of a parameter-major array, in one reduction.
     *
     * @tparam N number of columns (differentiable parameters)
     * @param data the array, column p at data[p * n + i]
     * @param n number of rows (particles)
     * @return the N column sums (this rank)
     */
    template <int N, std::size_t... I>
    std::array<amrex::ParticleReal, N>
    sum_columns (
        amrex::ParticleReal const * AMREX_RESTRICT data,
        amrex::Long n,
        std::index_sequence<I...>)
    {
        amrex::ReduceOps<typename SumColumn<I>::op...> reduce_ops;
        amrex::ReduceData<typename SumColumn<I>::type...> reduce_data(reduce_ops);
        using ReduceTuple = typename decltype(reduce_data)::Type;
        reduce_ops.eval(n, reduce_data,
            [=] AMREX_GPU_DEVICE (amrex::Long i) -> ReduceTuple
            {
                return {data[static_cast<amrex::Long>(I) * n + i]...};
            });
        ReduceTuple const sums = reduce_data.value(reduce_ops);
        return {amrex::get<I>(sums)...};
    }

    /** Sum the columns [First, N) of a parameter-major array, with one tuple reduction
     *  per max_tuple_reduction columns.
     *
     * @tparam N number of columns (differentiable parameters)
     * @tparam First the first column to sum
     * @param data the array, column p at data[p * n + i]
     * @param n number of rows (particles)
     * @param[out] sums the column sums, sums[First, N) are set
     */
    template <int N, int First = 0>
    void sum_column_groups (
        amrex::ParticleReal const * AMREX_RESTRICT data,
        amrex::Long n,
        std::array<amrex::ParticleReal, N> & sums)
    {
        constexpr int M = std::min(N - First, max_tuple_reduction);
        auto const group = sum_columns<M>(
            data + static_cast<amrex::Long>(First) * n, n, std::make_index_sequence<M>{});
        for (int k = 0; k < M; ++k) { sums[First + k] = group[k]; }
        if constexpr (First + M < N) { sum_column_groups<N, First + M>(data, n, sums); }
    }

    /** Sum each column of a parameter-major array: with tuple reductions, or on CUDA and
     *  HIP for more than max_tuple_reduction columns with block_sums.
     *
     * @tparam N number of columns (differentiable parameters)
     * @param data the array, column p at data[p * n + i]
     * @param n number of rows (particles)
     * @return the N column sums (this rank)
     */
    template <int N>
    std::array<amrex::ParticleReal, N>
    column_sums (amrex::ParticleReal const * AMREX_RESTRICT data, amrex::Long n)
    {
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
        if constexpr (N > max_tuple_reduction) {
            std::vector<amrex::Gpu::DeviceVector<amrex::ParticleReal>> partials;
            partials.push_back(block_sums<N>(n,
                [=] AMREX_GPU_DEVICE (amrex::Long i, amrex::ParticleReal * sum)
                {
                    for (int k = 0; k < N; ++k) { sum[k] += data[k * n + i]; }
                }));
            return sum_partials<N>(partials);
        } else
#endif
        {
            std::array<amrex::ParticleReal, N> sums{};
            sum_column_groups<N>(data, n, sums);
            return sums;
        }
    }

    /** The parameter-gradient sums of a slice, reduced inside the fused backward kernel.
     *
     * For AdjointReduction::fused on CUDA and HIP: the kernel of each tile sums its
     * particles' gradients per thread block, so no scratch is needed. Up to
     * max_tuple_reduction gradients with amrex::ReduceOps, beyond with block_sums.
     *
     * @tparam N number of differentiable values
     */
    template <int N, bool Tuple = (N <= max_tuple_reduction),
              typename Seq = std::make_index_sequence<N>>
    struct GradSums;

    template <int N, std::size_t... I>
    struct GradSums<N, true, std::index_sequence<I...>>
    {
        amrex::ReduceOps<typename SumColumn<I>::op...> ops;
        amrex::ReduceData<typename SumColumn<I>::type...> data{ops};

        /** Run the fused backward kernel of a tile and add its gradients to the sums. */
        template <typename Func>
        void eval (int np, Func const & func)
        {
            using ReduceTuple = typename decltype(data)::Type;
            ops.eval(np, data,
                [=] AMREX_GPU_DEVICE (int i) -> ReduceTuple
                {
                    auto const grads = func.compute(i);
                    return {grads[I]...};
                });
        }

        /** The sums over all tiles evaluated so far (waits for their kernels). */
        std::array<amrex::ParticleReal, N> value ()
        {
            auto const sums = data.value(ops);
            return {amrex::get<I>(sums)...};
        }
    };

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    template <int N, typename Seq>
    struct GradSums<N, false, Seq>
    {
        //! per tile: N partial sums per thread block
        std::vector<amrex::Gpu::DeviceVector<amrex::ParticleReal>> partials;

        /** Run the fused backward kernel of a tile and add its gradients to the sums. */
        template <typename Func>
        void eval (int np, Func const & func)
        {
            partials.push_back(block_sums<N>(np,
                [=] AMREX_GPU_DEVICE (amrex::Long i, amrex::ParticleReal * sum)
                {
                    auto const grads = func.compute(static_cast<int>(i));
                    for (int k = 0; k < N; ++k) { sum[k] += grads[k]; }
                }));
        }

        /** The sums over all tiles evaluated so far (waits for their kernels). */
        std::array<amrex::ParticleReal, N> value () { return sum_partials<N>(partials); }
    };
#endif

    /** Run the fused backward kernel of a tile: @c sums.eval(np, func).
     *
     *  Called from a branch of push_all_adjoint that is discarded for elements without
     *  fused sums, whose placeholder has no @c eval. As a call with a functor argument,
     *  it depends on the functor's type, so compilers do not check it there.
     *
     *  @param sums the fused gradient sums (@see GradSums)
     *  @param np number of particles of the tile
     *  @param func the backward functor of the slice
     */
    template <typename T_Sums, typename T_Func>
    void eval_fused (T_Sums & sums, int np, T_Func const & func)
    {
        sums.eval(np, func);
    }

    /** The fused pass without parameter gradients, for an element whose parameters are
     *  not differentiated: it recovers the primal and propagates the cotangents, and
     *  discards the parameter-gradient contributions, so the compiler drops their
     *  arithmetic. */
    template <typename Func>
    struct StateOnly
    {
        Func func;

        template <typename IndexType>
        AMREX_GPU_DEVICE AMREX_FORCE_INLINE
        void operator() (IndexType const i) const
        {
            [[maybe_unused]] auto const discarded = func.compute(i);
        }
    };

    /** No cotangent of the reference energy in a slice (@see SliceEnergy). */
    struct NoSliceEnergy {};

    /** The cotangent of the reference energy in a slice: each particle adds the derivative
     *  of the element's map by the reference energy, contracted with its output
     *  cotangents, to its accumulator (@see EnergyCotangent). */
    template <typename T_Pusher>
    struct SliceEnergy
    {
        //! this tile's segment of the per-particle accumulators (+=)
        amrex::ParticleReal* AMREX_RESTRICT m_g_energy;
        //! element-uniform parts of the derivative by the reference energy, this slice
        elements::mixin::AdjointEnergyConstants<T_Pusher> m_adje;
    };

    /** Per-particle reverse-mode (VJP) functor for a single element slice.
     *
     * Back-tracking with gradients, fused into one pass over the particle data. Per
     * particle, it
     *   1. recovers the slice INPUT primal with the element's own inverse push: the
     *      ordinary particle push of the reversed element (no tape); an element that
     *      pushes with an integrator recovers it in its VJP instead
     *      (@see elements::mixin::adjoint_recovers_primal_v), and
     *   2. applies the VJP of the forward element at that input primal: it overwrites
     *      the cotangents with J^T g and returns the parameter-gradient contributions
     *      (compute). As a ParallelFor functor, it stores them into this tile's segment
     *      of the slice scratch, for a separate reduction (AdjointReduction::separate);
     *      GradSums sums them in the kernel instead (AdjointReduction::fused).
     * Mirrors detail::PushSingleParticle (same SIMD load/write-back machinery). Works
     * for scalar (CPU/GPU) and SIMD index types.
     *
     * With a @c SliceEnergy, it also accumulates the per-particle derivative of the map
     * by the reference energy (energy_adjoint, at the INPUT primal and with the OUTPUT
     * cotangents); as an empty base, @c NoSliceEnergy adds nothing to the functor.
     *
     * @tparam T_Pusher a prepared pusher providing phasespace_adjoint (mixin::Adjoint),
     *                  @see elements::make_particle_pusher
     * @tparam T_Energy NoSliceEnergy, or SliceEnergy<T_Pusher> for an element whose map
     *                  depends on the reference energy
     */
    template <typename T_Pusher, typename T_Energy = NoSliceEnergy>
    struct AdjointSingleParticle : T_Energy
    {
        static constexpr bool with_energy = !std::is_same_v<T_Energy, NoSliceEnergy>;

        static constexpr int n_param = elements::mixin::adjoint_param_count_v<T_Pusher>;
        static_assert(n_param >= 1,
            "AdjointSingleParticle currently assumes at least one differentiable parameter.");

        AdjointSingleParticle (
            T_Pusher inverse,
            RefPart ref_entrance,
            T_Pusher forward,
            elements::mixin::AdjointConstants<T_Pusher> adjc,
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
            amrex::Long grad_stride,
            T_Energy energy = T_Energy{})
            : T_Energy(std::move(energy)),
              m_inverse(std::move(inverse)), m_ref_entrance(std::move(ref_entrance)),
              m_forward(std::move(forward)), m_adjc(std::move(adjc)),
              m_ref_exit(std::move(ref_exit)),
              m_part_x(part_x), m_part_y(part_y), m_part_t(part_t),
              m_part_px(part_px), m_part_py(part_py), m_part_pt(part_pt),
              m_g_x(g_x), m_g_y(g_y), m_g_t(g_t),
              m_g_px(g_px), m_g_py(g_py), m_g_pt(g_pt),
              m_part_idcpu(part_idcpu),
              m_grad_scratch(grad_scratch), m_grad_stride(grad_stride)
        {
        }

        /** The fused pass for particle (or SIMD chunk) i: writes the recovered primal and
         *  the input-state cotangents, and returns the parameter-gradient contributions. */
        template <typename IndexType>
        AMREX_GPU_DEVICE AMREX_FORCE_INLINE
        auto compute (IndexType const i) const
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

            // 1. slice OUTPUT -> INPUT primal: the reversed element's own push (M^-1);
            //    an element that pushes with an integrator recovers it in its VJP (2.)
            if constexpr (!elements::mixin::adjoint_recovers_primal_v<T_Pusher>) {
                m_inverse(x, y, t, px, py, pt, idcpu, m_ref_entrance);
            }

            // 2. J^T of the forward element at the INPUT primal, and parameter gradients
            amrex::GpuArray<RealType, n_param> grad_local;
            for (int p = 0; p < n_param; ++p) { grad_local[p] = RealType(amrex::ParticleReal(0)); }

            if constexpr (with_energy) {
                // the derivative by the reference energy, before the VJP turns the output
                // cotangents into the input ones
                decltype(auto) g_energy = load_pdata(this->m_g_energy, i);
                using IdCpuType = std::decay_t<decltype(idcpu)>;
                if constexpr (elements::mixin::adjoint_recovers_primal_v<T_Pusher>) {
                    m_forward.phasespace_energy_adjoint(
                        x, y, t, px, py, pt,
                        gx, gy, gt, gpx, gpy, gpt,
                        grad_local.data(), g_energy, m_adjc, this->m_adje, idcpu,
                        m_ref_exit);
                    constexpr auto PE =
                        &T_Pusher::template phasespace_energy_adjoint<RealType, IdCpuType>;
                    store_pdata<PE, 13, true>(g_energy, this->m_g_energy, i);
                } else {
                    m_forward.energy_adjoint(
                        x, y, t, px, py, pt,
                        gx, gy, gt, gpx, gpy, gpt,
                        g_energy, this->m_adje, idcpu, m_ref_exit);
                    constexpr auto PE =
                        &T_Pusher::template energy_adjoint<RealType, IdCpuType>;
                    store_pdata<PE, 12, true>(g_energy, this->m_g_energy, i);
                    m_forward.phasespace_adjoint(
                        x, y, t, px, py, pt,
                        gx, gy, gt, gpx, gpy, gpt,
                        grad_local.data(), m_adjc, idcpu, m_ref_exit);
                }
            } else {
                m_forward.phasespace_adjoint(
                    x, y, t, px, py, pt,
                    gx, gy, gt, gpx, gpy, gpt,
                    grad_local.data(), m_adjc, idcpu, m_ref_exit);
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
            return grad_local;
        }

        /** The fused pass for particle (or SIMD chunk) i, storing the parameter-gradient
         *  contributions: one scratch value per particle and parameter. */
        template <typename IndexType>
        AMREX_GPU_DEVICE AMREX_FORCE_INLINE
        void operator() (IndexType const i) const
        {
            auto const grad_local = compute(i);
            for (int p = 0; p < n_param; ++p) {
                store_grad(grad_local[p], m_grad_scratch + p * m_grad_stride, i);
            }
        }

    private:
        T_Pusher m_inverse;       //!< reversed element, prepared at the slice entrance
        RefPart m_ref_entrance;   //!< reference particle at the slice entrance
        T_Pusher m_forward;       //!< forward element, prepared at the slice exit
        //! element-uniform parts of the forward element's VJP, for this slice
        elements::mixin::AdjointConstants<T_Pusher> m_adjc;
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
        //! this tile's segment of the slice scratch; parameter p is at p * m_grad_stride
        amrex::ParticleReal* const AMREX_RESTRICT m_grad_scratch;
        amrex::Long m_grad_stride;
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
     * @param[in] param_grads compute the parameter gradients; without, only the primal
     *            and the state cotangents (grad_out keeps its values)
     * @param[in] energy the cotangent of the reference energy, if this slice carries it
     *            (nullptr or not active: it does not): an element whose map depends
     *            on the reference energy adds its derivative to the accumulators, and
     *            an element that changes it (flush) adds the cotangent times the
     *            derivative of the energy by its parameters to grad_out
     */
    template <typename T_GPU>
    void push_all_adjoint (
        ImpactXParticleContainer & pc,
        AdjointState const & adj,
        T_GPU const & element,
        amrex::ParticleReal * AMREX_RESTRICT grad_out,
        [[maybe_unused]] int step,
        [[maybe_unused]] int period,
        bool param_grads = true,
        EnergyCotangent const * energy = nullptr)
    {
        constexpr int n_param = elements::mixin::adjoint_param_count_v<T_GPU>;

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
        //   - the element-uniform parts of the forward element's VJP, from the prepared
        //     forward element, like its compute_constants
        // (plain variables, no structured binding: the OpenMP region below uses them,
        // and Clang cannot capture structured bindings in OpenMP regions)
        BL_PROFILE_VAR("impactx::prepare", prof_prepare);
        auto const forward = elements::make_particle_pusher(forward_element, ref_exit);
        auto const adjc = forward.adjoint_constants(ref_exit);
        auto const inverse = elements::make_particle_pusher(element, ref_part);
        BL_PROFILE_VAR_STOP(prof_prepare);
        using Pusher = std::decay_t<decltype(inverse)>;
        static_assert(std::is_same_v<Pusher, T_GPU>,
            "adjoint (VJP): elements with a separate pusher type are not yet supported");

        // the cotangent of the reference energy, if this slice carries it
        bool const carry_energy = energy != nullptr && energy->active;
        constexpr bool reads_energy = elements::mixin::adjoint_reads_energy_v<T_GPU>;
        using SliceEnergy = std::conditional_t<reads_energy,
            adjoint_detail::SliceEnergy<Pusher>, adjoint_detail::NoSliceEnergy>;
        SliceEnergy slice_energy{};
        if constexpr (reads_energy) {
            if (carry_energy) {
                slice_energy.m_adje = forward.adjoint_energy_constants(ref_exit);
            }
        }

        // The parameter gradients of this slice are summed over the particles either in
        // the fused kernel (AdjointReduction::fused, CUDA and HIP builds), or by a
        // separate kernel over a scratch of one value per particle and parameter,
        // parameter-major ([p * n_local + tile offset + i]). Each tile writes its own
        // disjoint segment, so the tiles run concurrently -- OpenMP threads on CPU,
        // per-box streams on GPU -- without synchronization, as in push_all.
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
        constexpr bool fused = elements::mixin::adjoint_reduction_v<T_GPU>
                               == elements::mixin::AdjointReduction::fused;
#else
        constexpr bool fused = false;
#endif
        int const nLevel = pc.finestLevel();
        std::vector<std::map<std::pair<int, int>, amrex::Long>> tile_offset(nLevel + 1);
        amrex::Long n_local = 0;
        for (int lev = 0; lev <= nLevel; ++lev)
        {
            for (auto const & [index, tile] : pc.GetParticles(lev))
            {
                tile_offset[lev][index] = n_local;
                n_local += tile.numParticles();
            }
        }
        if (carry_energy) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(energy->size == n_local,
                "adjoint (VJP): the reference-energy accumulators do not match the beam");
        }
        bool const use_scratch = param_grads && !fused;
        amrex::Gpu::DeviceVector<amrex::ParticleReal> scratch(
            use_scratch ? std::size_t(n_local) * n_param : 0);
        amrex::ParticleReal * const AMREX_RESTRICT scratch_ptr = scratch.dataPtr();
        struct NotFused {};
        std::optional<std::conditional_t<fused, adjoint_detail::GradSums<n_param>, NotFused>>
            fused_sums;
        if constexpr (fused) {
            if (param_grads) { fused_sums.emplace(); }
        }

        for (int lev = 0; lev <= nLevel; ++lev)
        {
            // loop over all particle boxes
            using ParIt = ImpactXParticleContainer::iterator;
#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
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

                amrex::Long const offset = tile_offset[lev].at(pti.GetPairIndex());

                // the fused pass over this tile, with the functor of this slice
                auto const run = [&] (auto const & func)
                {
                    using Func = std::decay_t<decltype(func)>;
                    if (!param_grads) {
                        impactx::ParallelFor<
                            Pusher, elements::mixin::detail::push_simd_ps<Pusher>::value>(
                            np, adjoint_detail::StateOnly<Func>{func});
                    } else if constexpr (fused) {
                        adjoint_detail::eval_fused(*fused_sums, np, func);
                    } else {
                        // same scalar/SIMD choice as the element's own phase-space push,
                        // so the inverse push recovers the primal as back-tracking does
                        // (up to FMA contraction, which the compiler may choose
                        // differently per kernel)
                        impactx::ParallelFor<
                            Pusher, elements::mixin::detail::push_simd_ps<Pusher>::value>(
                            np, func);
                    }
                };
                auto const functor = [&] (auto energy_part)
                {
                    return adjoint_detail::AdjointSingleParticle<Pusher, decltype(energy_part)>(
                        inverse, ref_part, forward, adjc, ref_exit,
                        part_x, part_y, part_t, part_px, part_py, part_pt,
                        g_x, g_y, g_t, g_px, g_py, g_pt,
                        part_idcpu, use_scratch ? scratch_ptr + offset : nullptr, n_local,
                        energy_part);
                };

                if constexpr (reads_energy) {
                    if (carry_energy) {
                        SliceEnergy tile_energy = slice_energy;
                        tile_energy.m_g_energy = energy->accumulator + offset;
                        run(functor(tile_energy));
                        continue;
                    }
                }
                run(functor(adjoint_detail::NoSliceEnergy{}));
            } // tiles
        } // levels


        if (!param_grads) { return; }  // grad_out keeps its values

        std::array<amrex::ParticleReal, n_param> sums;
        if constexpr (fused) {
            // the tile loops synchronized their streams when they ended
            sums = fused_sums->value();
        } else {
            // all tiles have written their segments: one reduction for all parameters
            amrex::Gpu::streamSynchronizeAll();
            sums = adjoint_detail::column_sums<n_param>(scratch_ptr, n_local);
        }
        for (int p = 0; p < n_param; ++p) { grad_out[p] += sums[p]; }

        // the element changes the reference energy with requested parameters: the
        // cotangent of the energy after it, times the derivative of that energy by them
        using ChangesEnergy = elements::mixin::AdjointChangesEnergy<T_GPU>;
        if constexpr (ChangesEnergy::value) {
            static_assert(ChangesEnergy::unit_derivative,
                "adjoint (VJP): an element whose energy change depends on the reference "
                "energy needs the accumulators scaled (not yet implemented)");
            if (carry_energy && energy->flush) {
                // this slice's kernels added its own derivative to the accumulators
                amrex::Gpu::streamSynchronizeAll();
                amrex::ParticleReal g_energy = energy->carried + amrex::Reduce::Sum(
                    energy->size, energy->accumulator, amrex::ParticleReal(0));
                // at the slice-entrance reference particle, before the push
                forward_element.reference_energy_adjoint(ref_part, g_energy, grad_out);
            }
        }
    }

} // namespace impactx

/** Explicit-instantiation control for push_all_adjoint<T> (mirrors the forward macros).
 *  The guard is inside the macro so element headers / .cpp call it unconditionally. */
#define IMPACTX_PUSH_ADJOINT_EXTERN_TEMPLATE(ElementType) \
    extern template void impactx::push_all_adjoint<ElementType>( \
        impactx::ImpactXParticleContainer &, impactx::AdjointState const &, \
        ElementType const &, amrex::ParticleReal *, int, int, bool, \
        impactx::EnergyCotangent const *);

#define IMPACTX_PUSH_ADJOINT_INSTANTIATE(ElementType) \
    template void impactx::push_all_adjoint<ElementType>( \
        impactx::ImpactXParticleContainer &, impactx::AdjointState const &, \
        ElementType const &, amrex::ParticleReal *, int, int, bool, \
        impactx::EnergyCotangent const *);

#else // !ImpactX_ADJOINT

// no-ops so element headers / .cpp can call these unconditionally
#define IMPACTX_PUSH_ADJOINT_EXTERN_TEMPLATE(ElementType)
#define IMPACTX_PUSH_ADJOINT_INSTANTIATE(ElementType)

#endif // ImpactX_ADJOINT

#endif // IMPACTX_PUSH_ADJOINT_H
