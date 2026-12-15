/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ELEMENTS_MIXIN_ADJOINT_H
#define IMPACTX_ELEMENTS_MIXIN_ADJOINT_H

#include <type_traits>


namespace impactx::elements::mixin
{
    /** How the backward pass sums an element's parameter gradients over the particles.
     *
     * Both give the same sums: the same AMReX reduction over the same particles.
     * Chosen per element type, with the element's @c Adjoint mixin. The choice can
     * depend on the precision: a kernel can be too heavy for @c fused in double
     * precision and light enough in single precision.
     */
    enum class AdjointReduction
    {
        /** The fused backward kernel stores one value per particle and parameter, and
         *  a separate kernel sums them after it. This adds no registers to the fused
         *  kernel, but needs a scratch of particles x parameters values per slice and
         *  a second pass over it. */
        separate,
        /** On CUDA and HIP GPUs, the fused backward kernel sums the gradients per
         *  thread block, with no scratch and no second pass. The sums add registers to
         *  the fused kernel and can lower its occupancy: this pays off for elements
         *  with light kernels, while elements with heavy kernels can get slower. CPU
         *  and SYCL builds use @c separate. */
        fused
    };

    /** Mixin that marks a lattice element as providing a per-element VJP (adjoint).
     *
     *  This is the capability tag for reverse-mode automatic differentiation. It
     *  mirrors @c mixin::LinearTransport: a CRTP-style marker carrying a
     *  compile-time @c has_adjoint flag. Elements that provide an analytic
     *  vector-Jacobian product inherit @c mixin::Adjoint<MyElement>, or
     *  @c mixin::Adjoint<MyElement, AdjointReduction::fused> to sum the parameter
     *  gradients inside the fused backward kernel. Elements that do not yet have a VJP
     *  simply do not inherit this mixin; the dispatch in @c impactx::push_adjoint uses
     *  @c has_adjoint_v as the "has a VJP" trait and throws a clear runtime error
     *  otherwise. The mixin goes on the element's GPU type (e.g. @c DriftGPU), which is
     *  what @c elements::make_particle_pusher prepares for a kernel.
     *
     *  @tparam T_Element the concrete element type (CRTP).
     *  @tparam Reduction how the backward pass sums the element's parameter gradients
     *                    (@see AdjointReduction)
     *
     *  The primary template is intentionally an empty tag (no method bodies): the
     *  element declares its own templated adjoint members and defines them in the
     *  generated, build-flag-guarded header ``<ElementName>_adjoint.H``. Putting a
     *  body here would force a call into a member the element only declares before
     *  that header is included.
     *
     *  ## Adjoint interface contract (implemented in ``<ElementName>_adjoint.H``)
     *
     *  Every element that inherits @c Adjoint<E> defines, next to its forward
     *  @c operator() / @c spin_and_phasespace_push and templated on @c T_Real the
     *  same way, the vector-Jacobian product of its forward map:
     *
     *  @code
     *  template<typename T_Real = amrex::ParticleReal, typename T_IdCpu = uint64_t>
     *  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
     *  void phasespace_adjoint (
     *      // element INPUT primal (read only)
     *      T_Real const & x, T_Real const & y, T_Real const & t,
     *      T_Real const & px, T_Real const & py, T_Real const & pt,
     *      // in: cotangent w.r.t. OUTPUT state; out: cotangent w.r.t. INPUT state
     *      T_Real & gx, T_Real & gy, T_Real & gt,
     *      T_Real & gpx, T_Real & gpy, T_Real & gpt,
     *      // parameter-gradient accumulators, one per differentiable float member (+=)
     *      T_Real * grad_params,
     *      // element-uniform parts, from adjoint_constants (once per slice)
     *      mixin::AdjointConstants<E> const & adjc,
     *      T_IdCpu const & idcpu,
     *      RefPart const & refpart) const;
     *  @endcode
     *
     *  Contract ("back-track, never tape"): the element provides only J^T. The input
     *  primal is recovered by the element's own inverse push: @c reverse() is a pure
     *  data change of a symplectic element, and its ordinary particle push then
     *  applies the inverse map. The backward pass fuses both per particle, in one
     *  pass over the particle data (@see impactx::push_all_adjoint): the inverse push
     *  of the reversed element, then this VJP of the forward element at the recovered
     *  input primal. The VJP overwrites @c g* with the INPUT-state cotangent (J^T
     *  applied to the incoming cotangent) and accumulates the per-particle parameter
     *  gradients via @c += . No intermediate state is stored.
     *
     *  An element that pushes with an integrator of Integrators.H instead provides the
     *  VJPs of the maps of its integrator, and its @c phasespace_adjoint recovers the
     *  input primal itself, with the adjoint integrators of IntegratorsAdjoint.H: its
     *  phase-space arguments enter as the OUTPUT primal and leave as the INPUT primal
     *  (@see IMPACTX_DECLARE_INTEGRATED_ADJOINT_MEMBERS, @c adjoint_recovers_primal_v).
     *
     *  Spin-capable elements additionally define @c spin_and_phasespace_adjoint with the
     *  spin cotangents @c gsx,gsy,gsz interleaved (mirroring the forward spin push).
     *
     *  Each element also exposes a @c static @c constexpr name<->ordinal table of its
     *  differentiable parameters (e.g. @c adjoint_param_names = {"ds","k"}) so
     *  the Python glue can map parameter-gradient slots to element properties
     *  generically. Each name must be a settable Python property of the element: the
     *  Python glue reads and writes the parameters through it. A parameter can hold
     *  several values, e.g. a matrix: the element then also declares the number of
     *  values per name, @c adjoint_param_sizes (e.g. {1, 36} for {"ds", "R"} with a 6x6
     *  matrix R, in row-major order), and the gradients of all values follow each
     *  other, @c adjoint_param_count_v values in all.
     */
    template <typename T_Element, AdjointReduction Reduction = AdjointReduction::separate>
    struct Adjoint
    {
        static constexpr bool has_adjoint = true;
        static constexpr AdjointReduction adjoint_reduction = Reduction;
    };

    /** Element-uniform parts of an element's VJP, computed once per slice.
     *
     * Specialized per element in the generated ``<ElementName>_adjoint.H``: one member per
     * subexpression of the VJP that is the same for every particle (it depends only on
     * the element parameters and the reference particle). Like the forward pass caches
     * such values in @c compute_constants, the backward pass computes these once per
     * slice with @c adjoint_constants and passes them to the per-particle kernel.
     *
     * @tparam T_Element the element's GPU type
     */
    template <typename T_Element>
    struct AdjointConstants;

    /** Element-uniform parts of the VJP by the reference energy, computed once per slice.
     *
     * The cotangent of the reference energy @c refpart.pt sums, over the particles, the
     * derivative of the element's map by the energy of the slice-exit reference particle
     * its push is prepared with. Specialized in the generated ``<ElementName>_adjoint.H``
     * of an element whose map depends on the reference energy (@see
     * adjoint_reads_energy_v), like @c AdjointConstants; computed with
     * @c adjoint_energy_constants, only by backward passes that need this cotangent.
     *
     * @tparam T_Element the element's GPU type
     */
    template <typename T_Element>
    struct AdjointEnergyConstants;

    /** Does the map of an element depend on the reference energy?
     *
     * Specialized to true in the generated ``<ElementName>_adjoint.H`` of such an element,
     * which then defines @c adjoint_energy_constants and @c energy_adjoint (or, for an
     * element that pushes with an integrator, @c phasespace_energy_adjoint).
     *
     * @tparam T_Element the element's GPU type
     */
    template <typename T_Element>
    struct AdjointReadsEnergy : std::false_type {};

    /** Does the push of the reference particle of an element change its energy?
     *
     * Specialized in the generated ``<ElementName>_adjoint.H`` of such an element, which
     * then defines @c reference_energy_adjoint: the VJP of the push of the reference
     * particle for its energy.
     *
     * @tparam T_Element the element's GPU type
     */
    template <typename T_Element>
    struct AdjointChangesEnergy
    {
        /** the push changes the reference energy */
        static constexpr bool value = false;
        /** the derivative of the energy after the push by the energy before it is 1:
         *  the cotangent of the energy passes the element unchanged */
        static constexpr bool unit_derivative = true;
        /** does the energy after the push depend on the parameter of a gradient slot? */
        static constexpr bool depends_on (int /* slot */) { return false; }
    };

namespace adjoint_detail
{
    template <typename T, typename = void>
    struct has_adjoint : std::false_type {};

    template <typename T>
    struct has_adjoint<T, std::void_t<decltype(T::has_adjoint)>>
      : std::bool_constant<T::has_adjoint> {};

    template <typename A>
    constexpr int sum_of (A const & values)
    {
        int sum = 0;
        for (auto const v : values) { sum += static_cast<int>(v); }
        return sum;
    }

    template <typename T, typename = void>
    struct adjoint_param_count
      : std::integral_constant<int, static_cast<int>(T::adjoint_param_names.size())> {};

    template <typename T>
    struct adjoint_param_count<T, std::void_t<decltype(T::adjoint_param_sizes)>>
      : std::integral_constant<int, sum_of(T::adjoint_param_sizes)>
    {
        static_assert(T::adjoint_param_sizes.size() == T::adjoint_param_names.size(),
            "adjoint_param_sizes needs one number of values per adjoint_param_names entry");
    };

    template <typename T, typename = void>
    struct adjoint_reduction
      : std::integral_constant<AdjointReduction, AdjointReduction::separate> {};

    template <typename T>
    struct adjoint_reduction<T, std::void_t<decltype(T::adjoint_reduction)>>
      : std::integral_constant<AdjointReduction, T::adjoint_reduction> {};

    template <typename T, typename = void>
    struct adjoint_recovers_primal : std::false_type {};

    template <typename T>
    struct adjoint_recovers_primal<T, std::void_t<decltype(T::adjoint_recovers_primal)>>
      : std::bool_constant<T::adjoint_recovers_primal> {};
} // namespace adjoint_detail

    /** Does this element provide a per-element VJP (@see Adjoint)?
     *
     * Holds for the element's GPU type and for its public envelope
     * (@see elements::Element), which inherits the mixin from the GPU type, so it can
     * be used directly on the deduced type of an @c elements::visit lambda parameter.
     */
    template <typename T_Element>
    inline constexpr bool has_adjoint_v =
        adjoint_detail::has_adjoint<std::decay_t<T_Element>>::value;

    /** The number of differentiable values of an element: one per parameter, or the
     *  sum of its @c adjoint_param_sizes. */
    template <typename T_Element>
    inline constexpr int adjoint_param_count_v =
        adjoint_detail::adjoint_param_count<std::decay_t<T_Element>>::value;

    /** How the backward pass sums this element's parameter gradients
     *  (@see AdjointReduction; @c separate for elements without the mixin's choice). */
    template <typename T_Element>
    inline constexpr AdjointReduction adjoint_reduction_v =
        adjoint_detail::adjoint_reduction<std::decay_t<T_Element>>::value;

    /** Does the element's @c phasespace_adjoint recover the element's input primal
     *  itself, from the output primal (an element that pushes with an integrator, @see
     *  IMPACTX_DECLARE_INTEGRATED_ADJOINT_MEMBERS)? Then the backward pass applies no
     *  inverse push before it. */
    template <typename T_Element>
    inline constexpr bool adjoint_recovers_primal_v =
        adjoint_detail::adjoint_recovers_primal<std::decay_t<T_Element>>::value;

    /** Does the map of the element's GPU type depend on the reference energy
     *  (@see AdjointReadsEnergy)? */
    template <typename T_Element>
    inline constexpr bool adjoint_reads_energy_v =
        AdjointReadsEnergy<std::decay_t<T_Element>>::value;

} // namespace impactx::elements::mixin

#ifdef ImpactX_ADJOINT
/** Declare the per-element adjoint member functions inside an element struct.
 *
 *  The declarations are identical across elements (the per-element math lives in
 *  the generated <Element>_adjoint.H definitions, and the differentiable-parameter
 *  list in each element's @c adjoint_param_names). Use inside the struct body,
 *  guarded by @c ImpactX_ADJOINT, right after the @c adjoint_param_names table.
 *
 *  @param Self the element's GPU type, e.g. DriftGPU
 */
#define IMPACTX_DECLARE_ADJOINT_MEMBERS(Self)                                               \
    /** Element-uniform parts of the VJP, once per slice; see mixin::AdjointConstants.      \
     *  Definition is auto-generated in <Element>_adjoint.H. */                             \
    mixin::AdjointConstants<Self>                                                           \
    adjoint_constants (RefPart const & AMREX_RESTRICT refpart) const;                       \
    /** Per-particle phase-space VJP (reverse-mode AD); see mixin::Adjoint.                 \
     *  Definition is auto-generated in <Element>_adjoint.H. */                             \
    template<typename T_Real = amrex::ParticleReal, typename T_IdCpu = uint64_t>            \
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE                                                \
    void phasespace_adjoint (                                                               \
        T_Real const & AMREX_RESTRICT x, T_Real const & AMREX_RESTRICT y,                   \
        T_Real const & AMREX_RESTRICT t,                                                    \
        T_Real const & AMREX_RESTRICT px, T_Real const & AMREX_RESTRICT py,                 \
        T_Real const & AMREX_RESTRICT pt,                                                   \
        T_Real & AMREX_RESTRICT gx, T_Real & AMREX_RESTRICT gy, T_Real & AMREX_RESTRICT gt, \
        T_Real & AMREX_RESTRICT gpx, T_Real & AMREX_RESTRICT gpy,                           \
        T_Real & AMREX_RESTRICT gpt,                                                        \
        T_Real * AMREX_RESTRICT grad_params,                                                \
        mixin::AdjointConstants<Self> const & AMREX_RESTRICT adjc,                          \
        T_IdCpu const & AMREX_RESTRICT idcpu, RefPart const & AMREX_RESTRICT refpart)       \
        const;                                                                              \
    /** Spin + phase-space VJP; definition is auto-generated in <Element>_adjoint.H. */     \
    template<typename T_Real = amrex::ParticleReal, typename T_IdCpu = uint64_t>            \
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE                                                \
    void spin_and_phasespace_adjoint (                                                      \
        T_Real const & AMREX_RESTRICT x, T_Real const & AMREX_RESTRICT y,                   \
        T_Real const & AMREX_RESTRICT t,                                                    \
        T_Real const & AMREX_RESTRICT px, T_Real const & AMREX_RESTRICT py,                 \
        T_Real const & AMREX_RESTRICT pt,                                                   \
        T_Real const & AMREX_RESTRICT sx, T_Real const & AMREX_RESTRICT sy,                 \
        T_Real const & AMREX_RESTRICT sz,                                                   \
        T_Real & AMREX_RESTRICT gx, T_Real & AMREX_RESTRICT gy, T_Real & AMREX_RESTRICT gt, \
        T_Real & AMREX_RESTRICT gpx, T_Real & AMREX_RESTRICT gpy,                           \
        T_Real & AMREX_RESTRICT gpt,                                                        \
        T_Real & AMREX_RESTRICT gsx, T_Real & AMREX_RESTRICT gsy,                           \
        T_Real & AMREX_RESTRICT gsz,                                                        \
        T_Real * AMREX_RESTRICT grad_params,                                                \
        mixin::AdjointConstants<Self> const & AMREX_RESTRICT adjc,                          \
        T_IdCpu const & AMREX_RESTRICT idcpu, RefPart const & AMREX_RESTRICT refpart)       \
        const;                                                                              \
    /** Element-uniform parts of the VJP by the reference energy, once per slice; see       \
     *  mixin::AdjointEnergyConstants. Defined in <Element>_adjoint.H if the map depends   \
     *  on the reference energy (mixin::adjoint_reads_energy_v). */                         \
    /** VJP of the push of the reference particle, for its energy: g_energy enters as the \
     *  cotangent of the energy after the push and leaves as that before it; the          \
     *  parameter gradients accumulate (+=). At the reference particle before the push.   \
     *  Defined in <Element>_adjoint.H if the push changes the reference energy           \
     *  (mixin::AdjointChangesEnergy). */                                                 \
    void reference_energy_adjoint (                                                         \
        RefPart const & AMREX_RESTRICT refpart,                                             \
        amrex::ParticleReal & AMREX_RESTRICT g_energy,                                      \
        amrex::ParticleReal * AMREX_RESTRICT grad_params) const;                            \
    mixin::AdjointEnergyConstants<Self>                                                     \
    adjoint_energy_constants (RefPart const & AMREX_RESTRICT refpart) const;                \
    /** Per-particle derivative of the map by the reference energy, at the INPUT primal     \
     *  and with the OUTPUT cotangents g*_out: g_energy += g_out . dM/d(refpart.pt).        \
     *  Defined with adjoint_energy_constants. */                                           \
    template<typename T_Real = amrex::ParticleReal, typename T_IdCpu = uint64_t>            \
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE                                                \
    void energy_adjoint (                                                                   \
        T_Real const & AMREX_RESTRICT x, T_Real const & AMREX_RESTRICT y,                   \
        T_Real const & AMREX_RESTRICT t,                                                    \
        T_Real const & AMREX_RESTRICT px, T_Real const & AMREX_RESTRICT py,                 \
        T_Real const & AMREX_RESTRICT pt,                                                   \
        T_Real const & AMREX_RESTRICT gx_out, T_Real const & AMREX_RESTRICT gy_out,         \
        T_Real const & AMREX_RESTRICT gt_out,                                               \
        T_Real const & AMREX_RESTRICT gpx_out, T_Real const & AMREX_RESTRICT gpy_out,       \
        T_Real const & AMREX_RESTRICT gpt_out,                                              \
        T_Real & AMREX_RESTRICT g_energy,                                                   \
        mixin::AdjointEnergyConstants<Self> const & AMREX_RESTRICT adje,                    \
        T_IdCpu const & AMREX_RESTRICT idcpu, RefPart const & AMREX_RESTRICT refpart)       \
        const;

/** Declare the adjoint member functions inside an element struct that pushes with an
 *  integrator of Integrators.H.
 *
 *  The phase-space arguments of @c phasespace_adjoint enter as the element OUTPUT
 *  primal and leave as its INPUT primal: it runs the adjoint integrator of
 *  IntegratorsAdjoint.H, which recovers the inputs of the maps of the integrator with
 *  their inverses and calls the VJPs of the maps, @c map1_adjoint and
 *  @c map2_adjoint. All definitions are auto-generated in <Element>_adjoint.H. Use
 *  inside the struct body, guarded by @c ImpactX_ADJOINT, right after the
 *  @c adjoint_param_names table.
 *
 *  @param Self the element's GPU type, e.g. ExactQuadGPU
 */
#define IMPACTX_DECLARE_INTEGRATED_ADJOINT_MEMBERS(Self)                                    \
    /** The backward pass applies no inverse push: phasespace_adjoint recovers the input. */\
    static constexpr bool adjoint_recovers_primal = true;                                   \
    /** Element-uniform parts of the VJP, once per slice; see mixin::AdjointConstants. */   \
    mixin::AdjointConstants<Self>                                                           \
    adjoint_constants (RefPart const & AMREX_RESTRICT refpart) const;                       \
    /** Per-particle phase-space VJP; the phase space enters as the OUTPUT primal and       \
     *  leaves as the INPUT primal. */                                                      \
    template<typename T_Real = amrex::ParticleReal, typename T_IdCpu = uint64_t>            \
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE                                                \
    void phasespace_adjoint (                                                               \
        T_Real & AMREX_RESTRICT x, T_Real & AMREX_RESTRICT y, T_Real & AMREX_RESTRICT t,    \
        T_Real & AMREX_RESTRICT px, T_Real & AMREX_RESTRICT py,                             \
        T_Real & AMREX_RESTRICT pt,                                                         \
        T_Real & AMREX_RESTRICT gx, T_Real & AMREX_RESTRICT gy, T_Real & AMREX_RESTRICT gt, \
        T_Real & AMREX_RESTRICT gpx, T_Real & AMREX_RESTRICT gpy,                           \
        T_Real & AMREX_RESTRICT gpt,                                                        \
        T_Real * AMREX_RESTRICT grad_params,                                                \
        mixin::AdjointConstants<Self> const & AMREX_RESTRICT adjc,                          \
        T_IdCpu const & AMREX_RESTRICT idcpu, RefPart const & AMREX_RESTRICT refpart)       \
        const;                                                                              \
    /** VJP of map1 at its input; see IntegratorsAdjoint.H. */                              \
    template<typename T_Real>                                                               \
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE                                                \
    void map1_adjoint (                                                                     \
        amrex::ParticleReal tau,                                                            \
        amrex::SmallVector<T_Real, 6, 1> const & AMREX_RESTRICT particle,                   \
        amrex::ParticleReal zeval,                                                          \
        amrex::SmallVector<T_Real, 6, 1> & AMREX_RESTRICT cot,                              \
        T_Real & AMREX_RESTRICT g_zeval, T_Real & AMREX_RESTRICT g_tau,                     \
        T_Real * AMREX_RESTRICT grad_params,                                                \
        mixin::AdjointConstants<Self> const & AMREX_RESTRICT adjc,                          \
        RefPart const & AMREX_RESTRICT refpart) const;                                      \
    /** VJP of map2 at its input; see IntegratorsAdjoint.H. */                              \
    template<typename T_Real>                                                               \
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE                                                \
    void map2_adjoint (                                                                     \
        amrex::ParticleReal tau,                                                            \
        amrex::SmallVector<T_Real, 6, 1> const & AMREX_RESTRICT particle,                   \
        amrex::ParticleReal zeval,                                                          \
        amrex::SmallVector<T_Real, 6, 1> & AMREX_RESTRICT cot,                              \
        T_Real & AMREX_RESTRICT g_zeval, T_Real & AMREX_RESTRICT g_tau,                     \
        T_Real * AMREX_RESTRICT grad_params,                                                \
        mixin::AdjointConstants<Self> const & AMREX_RESTRICT adjc,                          \
        RefPart const & AMREX_RESTRICT refpart) const;                                      \
    /** Element-uniform parts of the VJP by the reference energy, once per slice; see       \
     *  mixin::AdjointEnergyConstants. Defined in <Element>_adjoint.H if the maps depend   \
     *  on the reference energy (mixin::adjoint_reads_energy_v). */                         \
    /** VJP of the push of the reference particle, for its energy: g_energy enters as the \
     *  cotangent of the energy after the push and leaves as that before it; the          \
     *  parameter gradients accumulate (+=). At the reference particle before the push.   \
     *  Defined in <Element>_adjoint.H if the push changes the reference energy           \
     *  (mixin::AdjointChangesEnergy). */                                                 \
    void reference_energy_adjoint (                                                         \
        RefPart const & AMREX_RESTRICT refpart,                                             \
        amrex::ParticleReal & AMREX_RESTRICT g_energy,                                      \
        amrex::ParticleReal * AMREX_RESTRICT grad_params) const;                            \
    mixin::AdjointEnergyConstants<Self>                                                     \
    adjoint_energy_constants (RefPart const & AMREX_RESTRICT refpart) const;                \
    /** phasespace_adjoint, which also accumulates the derivative of the integration by    \
     *  the reference energy: g_energy += g_out . dM/d(refpart.pt). */                      \
    template<typename T_Real = amrex::ParticleReal, typename T_IdCpu = uint64_t>            \
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE                                                \
    void phasespace_energy_adjoint (                                                        \
        T_Real & AMREX_RESTRICT x, T_Real & AMREX_RESTRICT y, T_Real & AMREX_RESTRICT t,    \
        T_Real & AMREX_RESTRICT px, T_Real & AMREX_RESTRICT py,                             \
        T_Real & AMREX_RESTRICT pt,                                                         \
        T_Real & AMREX_RESTRICT gx, T_Real & AMREX_RESTRICT gy, T_Real & AMREX_RESTRICT gt, \
        T_Real & AMREX_RESTRICT gpx, T_Real & AMREX_RESTRICT gpy,                           \
        T_Real & AMREX_RESTRICT gpt,                                                        \
        T_Real * AMREX_RESTRICT grad_params,                                                \
        T_Real & AMREX_RESTRICT g_energy,                                                   \
        mixin::AdjointConstants<Self> const & AMREX_RESTRICT adjc,                          \
        mixin::AdjointEnergyConstants<Self> const & AMREX_RESTRICT adje,                    \
        T_IdCpu const & AMREX_RESTRICT idcpu, RefPart const & AMREX_RESTRICT refpart)       \
        const;                                                                              \
    /** Derivative of map1 by the reference energy, at its input and with the cotangents   \
     *  of its output (g_energy +=); see IntegratorsAdjoint.H. */                           \
    template<typename T_Real>                                                               \
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE                                                \
    void map1_energy_adjoint (                                                              \
        amrex::ParticleReal tau,                                                            \
        amrex::SmallVector<T_Real, 6, 1> const & AMREX_RESTRICT particle,                   \
        amrex::ParticleReal zeval,                                                          \
        amrex::SmallVector<T_Real, 6, 1> const & AMREX_RESTRICT cot,                        \
        T_Real const & AMREX_RESTRICT g_zeval, T_Real & AMREX_RESTRICT g_energy,            \
        mixin::AdjointEnergyConstants<Self> const & AMREX_RESTRICT adje,                    \
        RefPart const & AMREX_RESTRICT refpart) const;                                      \
    /** Derivative of map2 by the reference energy; see map1_energy_adjoint. */             \
    template<typename T_Real>                                                               \
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE                                                \
    void map2_energy_adjoint (                                                              \
        amrex::ParticleReal tau,                                                            \
        amrex::SmallVector<T_Real, 6, 1> const & AMREX_RESTRICT particle,                   \
        amrex::ParticleReal zeval,                                                          \
        amrex::SmallVector<T_Real, 6, 1> const & AMREX_RESTRICT cot,                        \
        T_Real const & AMREX_RESTRICT g_zeval, T_Real & AMREX_RESTRICT g_energy,            \
        mixin::AdjointEnergyConstants<Self> const & AMREX_RESTRICT adje,                    \
        RefPart const & AMREX_RESTRICT refpart) const;
#else
#define IMPACTX_DECLARE_ADJOINT_MEMBERS(Self)
#define IMPACTX_DECLARE_INTEGRATED_ADJOINT_MEMBERS(Self)
#endif

#endif // IMPACTX_ELEMENTS_MIXIN_ADJOINT_H
