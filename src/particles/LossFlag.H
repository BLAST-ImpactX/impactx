/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_LOSS_FLAG_H
#define IMPACTX_LOSS_FLAG_H

#include <AMReX_Extension.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuQualifiers.H>


namespace impactx
{
    /** Handle for particle kernels to record that they lost a particle
     *
     * A default-constructed handle records nothing.
     */
    struct LossFlag
    {
        int * m_host = nullptr; //! host memory, also accessible from the device
        int * m_device = nullptr; //! device memory (GPU only)
        int m_epoch = 1; //! the value that records a loss

        /** Record that a particle was lost
         *
         * On GPU, any number of particles can call this at once: all write the same value.
         * The copy in device memory lets only the first of them through to the host, which
         * would be slow for many particles.
         */
        AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        void set () const
        {
            if (!m_host) { return; }

            AMREX_IF_ON_DEVICE((
                int volatile * const device = m_device;
                if (*device != m_epoch) {
                    *device = m_epoch;
                    *m_host = m_epoch;
                }
            ))
            AMREX_IF_ON_HOST((
                *m_host = m_epoch;
            ))
        }
    };

    /** Memory for the @see LossFlag of particle kernels on GPU
     *
     * Each record uses a new value (epoch), so that nothing needs to be reset in between.
     */
    class LossRecord
    {
    public:
        /** Start a new record
         *
         * @return the handle to pass to the kernels
         */
        LossFlag start ()
        {
            if (m_host.empty()) {
                m_host.resize(1, 0);
                m_device.resize(1, 0);
            }
            ++m_epoch;
            return {m_host.data(), m_device.data(), m_epoch};
        }

        /** Did a kernel record a loss since the last start? Synchronize the device before.
         *
         * @return true if a particle was lost
         */
        [[nodiscard]] bool any_lost () const
        {
            return !m_host.empty() && m_host[0] == m_epoch;
        }

    private:
        amrex::Gpu::PinnedVector<int> m_host;
        amrex::Gpu::DeviceVector<int> m_device;
        int m_epoch = 0;
    };

} // namespace impactx

#endif // IMPACTX_LOSS_FLAG_H
