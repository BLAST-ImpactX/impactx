/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ELEMENTS_MIXIN_NOPARTICLELOSS_H
#define IMPACTX_ELEMENTS_MIXIN_NOPARTICLELOSS_H


namespace impactx::elements::mixin
{
    /** This is a helper class for lattice elements with their own particle-container push
     *  that never marks particles lost.
     *
     * Most elements push particles through @see impactx::push_all, which tells from the
     * push itself whether it can mark particles lost, @see can_lose_particles. An element
     * that pushes the particle container itself counts as one that can mark particles
     * lost, unless it derives from this class.
     */
    struct NoParticleLoss
    {
    };

} // namespace impactx::elements::mixin

#endif // IMPACTX_ELEMENTS_MIXIN_NOPARTICLELOSS_H
