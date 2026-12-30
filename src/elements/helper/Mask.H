/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ELEMENTS_HELPER_MASK_H
#define IMPACTX_ELEMENTS_HELPER_MASK_H

#include <utility>


namespace impactx::elements
{
    /** The type of a comparison of particle data: bool, or a SIMD mask
     *
     * The push of an element that can lose particles returns this type: true where the
     * particle stays in the beam. A push that never loses particles returns void.
     *
     * @tparam T_Real amrex::ParticleReal or a SIMD register of it
     */
    template<typename T_Real>
    using Mask = decltype(std::declval<T_Real const &>() < std::declval<T_Real const &>());

} // namespace impactx::elements

#endif // IMPACTX_ELEMENTS_HELPER_MASK_H
