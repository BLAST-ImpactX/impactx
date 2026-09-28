/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ELEMENTS_MIXIN_ADJOINT_H
#define IMPACTX_ELEMENTS_MIXIN_ADJOINT_H

#include <type_traits>


namespace impactx::elements::mixin
{
    /** Mixin that marks a lattice element as providing a per-element VJP (adjoint).
     *
     *  This is the capability tag for reverse-mode automatic differentiation. It
     *  mirrors @c mixin::LinearTransport: a CRTP-style marker carrying a
     *  compile-time @c has_adjoint flag. Elements that provide an analytic
     *  vector-Jacobian product inherit @c mixin::Adjoint<MyElement> (i.e.
     *  @c Implemented == true). Elements that do not yet have a VJP simply do not
     *  inherit this mixin; the dispatch in @c impactx::push_adjoint uses
     *  @c has_adjoint_v as the "has a VJP" trait and throws a clear runtime error
     *  otherwise. The mixin goes on the element's GPU type (e.g. @c DriftGPU), which is
     *  what @c elements::make_particle_pusher prepares for a kernel.
     *
     *  @tparam T_Element   the concrete element type (CRTP).
     *  @tparam Implemented whether the element provides a real VJP. Defaults to
     *                      @c true. The boolean parameter exists so the trait
     *                      @c Adjoint<T,true> is unambiguous and so an element may
     *                      explicitly document a not-yet-implemented VJP as
     *                      @c Adjoint<T,false> if desired.
     *
     *  The primary template is intentionally an empty tag (no method bodies): the
     *  element declares its own templated adjoint members and defines them in the
     *  generated, build-flag-guarded header @c <ElementName>_adjoint.H. Putting a
     *  body here would force a call into a member the element only declares before
     *  that header is included.
     *
     *  ## Adjoint interface contract (implemented in @c <ElementName>_adjoint.H)
     *
     *  Every element that inherits @c Adjoint<E> defines, mirroring its forward
     *  @c operator() / @c spin_and_phasespace_push and templated on @c T_Real the
     *  same way:
     *
     *  @code
     *  template<typename T_Real = amrex::ParticleReal, typename T_IdCpu = uint64_t>
     *  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
     *  void phasespace_adjoint (
     *      // in: element OUTPUT primal; out: element INPUT primal (transformed in place)
     *      T_Real & x, T_Real & y, T_Real & t,
     *      T_Real & px, T_Real & py, T_Real & pt,
     *      // in: cotangent w.r.t. OUTPUT state; out: cotangent w.r.t. INPUT state (in place)
     *      T_Real & gx, T_Real & gy, T_Real & gt,
     *      T_Real & gpx, T_Real & gpy, T_Real & gpt,
     *      // parameter-gradient accumulators, one per differentiable float member (+=):
     *      T_Real & grad_ds, ... ,
     *      T_IdCpu const & idcpu,
     *      RefPart const & refpart) const;
     *  @endcode
     *
     *  Contract ("walk backward, never tape"): on entry the phase-space arguments
     *  hold the element OUTPUT primal (where the forward pass left the particle) and
     *  the @c g* hold the cotangent of the OUTPUT state. The method recovers the
     *  INPUT primal in place by running the element's exact inverse map (reusing
     *  @c reverse() for closed-form elements, or the adjoint integrator for
     *  Hamiltonian-split elements), overwrites @c g* with the INPUT-state cotangent
     *  (J^T applied to the incoming cotangent), and accumulates the per-particle
     *  parameter gradients via @c += . No intermediate state is stored.
     *
     *  Spin-capable elements additionally define @c spin_and_phasespace_adjoint with
     *  the spin cotangents @c gsx,gsy,gsz interleaved (mirroring the forward spin
     *  push). Hamiltonian-split elements additionally define the closed-form sub-map
     *  adjoints @c map1_adjoint / @c map2_adjoint (and later @c map3_adjoint), which
     *  the adjoint integrator composes.
     *
     *  Each element also exposes a @c static @c constexpr name<->ordinal table of its
     *  differentiable float parameters (e.g. @c adjoint_param_names = {"ds","k"}) so
     *  the Python glue can map parameter-gradient slots to element properties
     *  generically.
     */
    template <typename T_Element, bool Implemented = true>
    struct Adjoint
    {
        static constexpr bool has_adjoint = Implemented;
    };

namespace adjoint_detail
{
    template <typename T, typename = void>
    struct has_adjoint : std::false_type {};

    template <typename T>
    struct has_adjoint<T, std::void_t<decltype(T::has_adjoint)>>
      : std::bool_constant<T::has_adjoint> {};
} // namespace adjoint_detail

    /** Does this element provide a per-element VJP (@see Adjoint)?
     *
     * Holds for the element's GPU type and for its public envelope
     * (@see elements::Element), which inherits the mixin from the GPU type, so it can
     * be used directly on the deduced type of an @c elements::visit lambda parameter.
     */
    template <typename T_Element>
    inline constexpr bool has_adjoint_v = adjoint_detail::has_adjoint<std::decay_t<T_Element>>::value;

} // namespace impactx::elements::mixin

#ifdef ImpactX_ADJOINT
/** Declare the per-element adjoint member functions inside an element struct.
 *
 *  The declarations are identical across elements (the per-element math lives in
 *  the generated <Element>_adjoint.H definitions, and the differentiable-parameter
 *  list in each element's @c adjoint_param_names). Use inside the struct body,
 *  guarded by @c ImpactX_ADJOINT, right after the @c adjoint_param_names table.
 */
#define IMPACTX_DECLARE_ADJOINT_MEMBERS()                                                  \
    /** Per-particle phase-space VJP (reverse-mode AD); see mixin::Adjoint.                \
     *  Definition is auto-generated in <Element>_adjoint.H. */                            \
    template<typename T_Real = amrex::ParticleReal, typename T_IdCpu = uint64_t>           \
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE                                               \
    void phasespace_adjoint (                                                              \
        T_Real & AMREX_RESTRICT x, T_Real & AMREX_RESTRICT y, T_Real & AMREX_RESTRICT t,   \
        T_Real & AMREX_RESTRICT px, T_Real & AMREX_RESTRICT py, T_Real & AMREX_RESTRICT pt,\
        T_Real & AMREX_RESTRICT gx, T_Real & AMREX_RESTRICT gy, T_Real & AMREX_RESTRICT gt,\
        T_Real & AMREX_RESTRICT gpx, T_Real & AMREX_RESTRICT gpy,                          \
        T_Real & AMREX_RESTRICT gpt,                                                       \
        T_Real * AMREX_RESTRICT grad_params,                                               \
        T_IdCpu const & AMREX_RESTRICT idcpu, RefPart const & AMREX_RESTRICT refpart)      \
        const;                                                                            \
    /** Spin + phase-space VJP; definition is auto-generated in <Element>_adjoint.H. */    \
    template<typename T_Real = amrex::ParticleReal, typename T_IdCpu = uint64_t>           \
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE                                               \
    void spin_and_phasespace_adjoint (                                                     \
        T_Real & AMREX_RESTRICT x, T_Real & AMREX_RESTRICT y, T_Real & AMREX_RESTRICT t,   \
        T_Real & AMREX_RESTRICT px, T_Real & AMREX_RESTRICT py, T_Real & AMREX_RESTRICT pt,\
        T_Real & AMREX_RESTRICT sx, T_Real & AMREX_RESTRICT sy, T_Real & AMREX_RESTRICT sz,\
        T_Real & AMREX_RESTRICT gx, T_Real & AMREX_RESTRICT gy, T_Real & AMREX_RESTRICT gt,\
        T_Real & AMREX_RESTRICT gpx, T_Real & AMREX_RESTRICT gpy,                          \
        T_Real & AMREX_RESTRICT gpt,                                                       \
        T_Real & AMREX_RESTRICT gsx, T_Real & AMREX_RESTRICT gsy,                          \
        T_Real & AMREX_RESTRICT gsz,                                                       \
        T_Real * AMREX_RESTRICT grad_params,                                               \
        T_IdCpu const & AMREX_RESTRICT idcpu, RefPart const & AMREX_RESTRICT refpart)      \
        const;                                                                            \
    /** Set/get the ordinal-th differentiable parameter (autograd glue). */               \
    void set_adjoint_param (int ordinal, amrex::ParticleReal value);                       \
    amrex::ParticleReal get_adjoint_param (int ordinal) const;
#else
#define IMPACTX_DECLARE_ADJOINT_MEMBERS()
#endif

#endif // IMPACTX_ELEMENTS_MIXIN_ADJOINT_H
