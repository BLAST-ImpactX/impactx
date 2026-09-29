/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_PUSH_H
#define IMPACTX_PUSH_H

#include "elements/helper/Handle.H"
#include "particles/ImpactXParticleContainer.H"
#include "particles/ReferenceParticle.H"
#ifdef ImpactX_ADJOINT
#include "particles/AdjointState.H"

#include <AMReX_REAL.H>
#endif


namespace impactx
{
#ifdef ImpactX_ADJOINT
    class Lattice;
#endif

    /** Push a whole particle beam (incl. reference particle) through an element
     *
     * @param[inout] pc container of the particles to push
     * @param[inout] element_variant a single element to push the particles through
     * @param[in] step global step for diagnostics
     * @param[in] period for periodic lattices, this is the current period (turn or cycle)
     */
    void push (
        ImpactXParticleContainer & pc,
        elements::ElementHandle & element_variant,
        int step,
        int period
    );

    /** Push the reference particle through an element
     *
     * @param[inout] ref the reference particle
     * @param[inout] element_variant a single element to push the particles through
     */
    void push (
        RefPart & ref,
        elements::ElementHandle & element_variant
    );

#ifdef ImpactX_ADJOINT
    /** Apply the reverse-mode (VJP) pass of one element to the whole beam.
     *
     * Walks the reference particle and the beam backward by the exact inverse map
     * (no tape), propagating the per-particle cotangents in place and accumulating
     * this element's parameter gradients into @p grad_out (+=, so repeated periods
     * sum). Throws if the element provides no VJP.
     *
     * @param[inout] pc beam particle container (primal + cotangent components)
     * @param[in] adj cotangent component indices
     * @param[inout] element_variant a single element
     * @param[inout] grad_out length n_adjoint_params(element_variant); accumulated
     * @param[in] step global step for diagnostics
     * @param[in] period current period (turn/cycle)
     */
    void push_adjoint (
        ImpactXParticleContainer & pc,
        AdjointState const & adj,
        elements::ElementHandle & element_variant,
        amrex::ParticleReal * grad_out,
        int step,
        int period
    );

    /** Whether an element provides a per-element VJP (adjoint). */
    bool has_adjoint (elements::ElementHandle const & element_variant);

    /** Number of differentiable float parameters of an element (0 if no VJP). */
    int n_adjoint_params (elements::ElementHandle const & element_variant);

    /** Whether an element is the identity on the tracked beam and reference particle.
     *
     * Such elements (empty elements, markers, beam monitors) need no VJP: the adjoint
     * pass skips them.
     */
    bool is_adjoint_identity (elements::ElementHandle const & element_variant);

    /** Check that every lattice element provides a VJP or is an identity element.
     *
     * @param[in] lattice the beamline elements
     * @throws std::runtime_error naming all elements that do neither
     */
    void validate_adjoint_lattice (Lattice const & lattice);
#endif // ImpactX_ADJOINT

} // namespace impactx

#endif // IMPACTX_PUSH_H
