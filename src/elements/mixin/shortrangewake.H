/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Alex Bojanich, Chad Mitchell, Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_ELEMENTS_MIXIN_SHORT_RANGE_WAKE_H
#define IMPACTX_ELEMENTS_MIXIN_SHORT_RANGE_WAKE_H

#include <AMReX_REAL.H>
#include <AMReX_TrackedVector.H>

#include <cstddef>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>


namespace impactx::elements::mixin
{
    /** Non-owning view on the user-specified single-particle wake function of an element.
     *
     * Trivially copyable, so it can be captured by value into GPU kernels. The
     * pointers address memory owned by the element and are only valid for the
     * duration of the current call: do not cache them, re-query per use instead.
     */
    struct ShortRangeWakeView
    {
        int n_data = 0;  //!< number of tabulated values per wake function
        amrex::ParticleReal const * separation = nullptr;  //!< strictly increasing separations in m
        amrex::ParticleReal const * wake_x = nullptr;  //!< horizontal single-particle wake function
        amrex::ParticleReal const * wake_y = nullptr;  //!< vertical single-particle wake function
        amrex::ParticleReal const * wake_z = nullptr;  //!< longitudinal single-particle wake function
    };

    /** This is a helper class for elements with a short-range structure wake
     *
     * It holds the tabulated single-particle wake function the user specified for the
     * element. Host data persists across simulations; device data is uploaded on-demand
     * "lazily" on first use and released when AMReX shuts down.
     *
     * The wake is optional: an element without tabulated data does not contribute a
     * short-range wake. An element deriving from this class calls @see release_wake_gpu
     * from its ``finalize()``.
     */
    struct ShortRangeWake
    {
        ShortRangeWake () = default;

        /** An element with an optional user-specified wake function
         *
         * Absent data is stored as empty. With wake_separation, wake_z has one value per
         * separation.
         *
         * @param wake_separation separations between the source and the test particle in m at which
         *                        the wake function is tabulated: at least two values, strictly
         *                        increasing
         * @param wake_x horizontal single-particle wake function data: not yet implemented,
         *               has to be absent or empty
         * @param wake_y vertical single-particle wake function data: not yet implemented,
         *               has to be absent or empty
         * @param wake_z longitudinal single-particle wake function data in V/(C m), positive
         *               where it decelerates a trailing particle
         * @throws std::invalid_argument if wake_separation has fewer than two values or is not
         *         strictly increasing, or wake_z does not have one value per separation
         * @throws std::runtime_error for what is not yet implemented: any transverse wake data
         */
        ShortRangeWake (
            std::optional<std::vector<amrex::ParticleReal>> wake_separation,
            std::optional<std::vector<amrex::ParticleReal>> wake_x,
            std::optional<std::vector<amrex::ParticleReal>> wake_y,
            std::optional<std::vector<amrex::ParticleReal>> wake_z
        )
          : m_wake_separation(std::move(wake_separation).value_or(std::vector<amrex::ParticleReal>{})),
            m_wake_x(std::move(wake_x).value_or(std::vector<amrex::ParticleReal>{})),
            m_wake_y(std::move(wake_y).value_or(std::vector<amrex::ParticleReal>{})),
            m_wake_z(std::move(wake_z).value_or(std::vector<amrex::ParticleReal>{}))
        {
            auto const & h_separation = m_wake_separation.host_const();
            auto const & h_wake_z = m_wake_z.host_const();

            // The push has no transverse kick: this data must not be silently ignored. Empty data
            // is absent data, which is also how to_dict() reports an element without this data.
            if (!m_wake_x.host_const().empty() || !m_wake_y.host_const().empty()) {
                throw std::runtime_error(
                    "ShortRangeWake: transverse wakes (wake_x, wake_y) are not yet "
                    "implemented: https://github.com/BLAST-ImpactX/impactx/issues/1745");
            }

            if (h_separation.empty()) {
                if (!h_wake_z.empty()) {
                    throw std::invalid_argument("ShortRangeWake: wake_z needs wake_separation!");
                }
                return;
            }

            if (h_separation.size() < 2) {
                throw std::invalid_argument(
                    "ShortRangeWake: wake_separation needs at least two values!");
            }
            if (h_wake_z.size() != h_separation.size()) {
                throw std::invalid_argument(
                    "ShortRangeWake: wake_z needs as many values as wake_separation!");
            }

            // The push interpolates linearly between the separations, which needs strictly
            // increasing ones. Written to reject NaN, too.
            for (std::size_t i = 1; i < h_separation.size(); ++i) {
                if (!(h_separation[i - 1] < h_separation[i])) {
                    throw std::invalid_argument(
                        "ShortRangeWake: wake_separation has to be strictly increasing!");
                }
            }
        }

        /** Does this element carry a tabulated wake function? */
        [[nodiscard]] bool has_short_range_wake () const
        {
            return !m_wake_separation.host_const().empty();
        }

        /** A view on the wake function in the execution space of the push
         *
         * Uploads the data to the device on first use (a no-op on CPU builds).
         */
        [[nodiscard]] ShortRangeWakeView short_range_wake () const
        {
            ShortRangeWakeView view;
            auto const & d_separation = m_wake_separation.device_const();
            view.n_data = static_cast<int>(d_separation.size());
            view.separation = d_separation.data();
            view.wake_x = m_wake_x.device_const().data();
            view.wake_y = m_wake_y.device_const().data();
            view.wake_z = m_wake_z.device_const().data();
            return view;
        }

        /** Separations between the source and the test particle of the wake function in m */
        [[nodiscard]] std::vector<amrex::ParticleReal> wake_separation () const { return m_wake_separation.host_const(); }
        /** Horizontal single-particle wake function */
        [[nodiscard]] std::vector<amrex::ParticleReal> wake_x () const { return m_wake_x.host_const(); }
        /** Vertical single-particle wake function */
        [[nodiscard]] std::vector<amrex::ParticleReal> wake_y () const { return m_wake_y.host_const(); }
        /** Longitudinal single-particle wake function */
        [[nodiscard]] std::vector<amrex::ParticleReal> wake_z () const { return m_wake_z.host_const(); }

        /** Release device storage; host data survives for reuse */
        void release_wake_gpu ()
        {
            m_wake_separation.release_gpu();
            m_wake_x.release_gpu();
            m_wake_y.release_gpu();
            m_wake_z.release_gpu();
        }

    private:
        amrex::Gpu::TrackedVector<amrex::ParticleReal> m_wake_separation;  //!< separations in m
        amrex::Gpu::TrackedVector<amrex::ParticleReal> m_wake_x;  //!< horizontal wake function
        amrex::Gpu::TrackedVector<amrex::ParticleReal> m_wake_y;  //!< vertical wake function
        amrex::Gpu::TrackedVector<amrex::ParticleReal> m_wake_z;  //!< longitudinal wake function
    };

} // namespace impactx::elements::mixin

#endif // IMPACTX_ELEMENTS_MIXIN_SHORT_RANGE_WAKE_H
