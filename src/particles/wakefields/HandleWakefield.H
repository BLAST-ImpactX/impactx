/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Alex Bojanich, Chad Mitchell, Axel Huebl
 * License: BSD-3-Clause-LBNL
 */
#ifndef HANDLE_WAKEFIELD_H
#define HANDLE_WAKEFIELD_H

#include "particles/ImpactXParticleContainer.H"
#include "initialization/Algorithms.H"
#include "ChargeBinning.H"
#include "BendRadius.H"
#include "ShortRangeWakeElement.H"
#include "WakeConvolution.H"
#include "WakePush.H"

#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuParallelReduce.H>

#include <fstream>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>


namespace impactx::particles::wakefields
{
namespace detail
{
    /** Equidistant bins along t that cover the beam, with one empty bin above it */
    struct BeamBins
    {
        /** Define the bins from the extent of the beam
         *
         * @param[in] num number of bins, at least two
         * @param[in] t_min lowest particle position
         * @param[in] t_max highest particle position
         */
        BeamBins (int num, amrex::Real t_min, amrex::Real t_max)
          : num_bins(num), bin_min(t_min), bin_size((t_max - t_min) / (num - 1))
        {}

        /** Number of the bin edges bin_min + k * bin_size, k = 0..num_bins */
        [[nodiscard]] int num_edges () const { return num_bins + 1; }

        int num_bins;  //!< number of bins over the extent of the beam
        amrex::Real bin_min;  //!< lower edge of the first bin
        amrex::Real bin_size;  //!< width of a bin
    };

    /** Deposit the charge of the beam, summed over all MPI ranks
     *
     * Collective: all MPI ranks call it.
     *
     * @param[in] particle_container the particle species container
     * @param[in] bins the bins to deposit on
     * @return charge per bin_size of the num_bins bins and one empty bin above them, only valid on
     *         the IO processor
     */
    inline amrex::Gpu::DeviceVector<amrex::Real>
    DepositBeamCharge (
        impactx::ImpactXParticleContainer & particle_container,
        BeamBins const & bins
    )
    {
        bool const is_unity_particle_weight = false; // Only true if w = 1

        amrex::Gpu::DeviceVector<amrex::Real> charge_distribution(bins.num_bins + 1, 0.0);

        // Call charge deposition function
        impactx::particles::wakefields::DepositCharge1D(
            particle_container, charge_distribution, bins.bin_min, bins.bin_size, is_unity_particle_weight);

        // Sum up all partial charge histograms to one MPI process to calculate the global wakefield.
        // Once calculated, we will distribute the wakefield back to every MPI process.
        amrex::ParallelReduce::Sum(
            charge_distribution,
            amrex::ParallelDescriptor::IOProcessorNumber(),
            amrex::ParallelDescriptor::Communicator()
        );

        return charge_distribution;
    }

    /** Position of the first value of the CSR wake
     *
     * Value k of the wake belongs to this position plus k * bin_size.
     *
     * @param[in] csr the CSR model
     * @param[in] bins the bins of the beam
     * @return the center of the first bin for the SteadyState model, otherwise its lower edge
     */
    inline amrex::Real
    CSRWakeMin (CSR_Algo csr, BeamBins const & bins)
    {
        using namespace amrex::literals;

        return csr == CSR_Algo::SteadyState ? bins.bin_min + 0.5_rt * bins.bin_size : bins.bin_min;
    }

    /** Calculate the CSR wake of the beam
     *
     * @param[in] ref_part the reference particle
     * @param[in] charge_distribution the charge of the beam, @see DepositBeamCharge
     * @param[in] bins the bins of charge_distribution
     * @param[in] csr the CSR model, not CSR_Algo::False
     * @param[in] rc bend radius [m]
     * @return longitudinal force on a particle [N], as many values as charge_distribution,
     *         @see CSRWakeMin for their positions
     */
    inline amrex::Gpu::DeviceVector<amrex::Real>
    ConvolveCSR (
        RefPart const & ref_part,
        amrex::Gpu::DeviceVector<amrex::Real> const & charge_distribution,
        BeamBins const & bins,
        CSR_Algo csr,
        amrex::Real rc
    )
    {
        using namespace amrex::literals;

        amrex::Real const bin_size = bins.bin_size;
        int const num_edges = bins.num_edges();

        if (csr == CSR_Algo::Ultrarelativistic)
        {
            // Slopes of the charge density at the bin edges, with zero charge density below
            // bin_min: edge k lies between bin k-1 and bin k, edge 0 is the rising edge of bin 0
            // The CSR wake function is the one between two elementary charges: the force
            // between particles of charge q is (q/e)^2 times its convolution with the
            // slopes of the number density, i.e., (q/e) / e times the slopes of the
            // deposited charge q w.
            // The sign here is due to the fact that deposition occurs along t, while we need the
            // derivative of the line density along z.
            amrex::Real const charge_qe = ref_part.charge_qe();
            amrex::Real const slope_factor =
                -charge_qe / (bin_size * ablastr::constant::SI::q_e);
            amrex::Gpu::DeviceVector<amrex::Real> slopes(num_edges, 0.0);
            amrex::Real const * const dptr_charge = charge_distribution.data();
            amrex::Real * const dptr_slopes = slopes.data();
            amrex::ParallelFor(num_edges, [=] AMREX_GPU_DEVICE(int k) {
                amrex::Real const charge_below = (k > 0) ? dptr_charge[k - 1] : 0_rt;
                dptr_slopes[k] = (dptr_charge[k] - charge_below) * slope_factor;
            });

            // Construct CSR wake function on 2N support
            amrex::Gpu::DeviceVector<amrex::Real> wake_function(num_edges*2, 0.0);
            amrex::Real *const dptr_wake_function = wake_function.data();
            amrex::ParallelFor(num_edges*2, [=] AMREX_GPU_DEVICE(int i) {
                if (i < num_edges) {
                    amrex::Real const s = static_cast<amrex::Real>(i) * bin_size;
                    // The sign on the argument of s is due to the fact that CSR acts from tail-to-head, so that s_source - s_observation < 0.
                    dptr_wake_function[i] = impactx::particles::wakefields::w_l_csr(-s, rc, bin_size);
                }
                else if (i > num_edges) {
                    amrex::Real const s = static_cast<amrex::Real>(i - 2*num_edges) * bin_size;
                    // The sign on the argument of s is due to the fact that CSR acts from tail-to-head, so that s_source - s_observation < 0.
                    dptr_wake_function[i] = impactx::particles::wakefields::w_l_csr(-s, rc, bin_size);
                }
            });

            // Call convolution function
            return impactx::particles::wakefields::convolve_fft(slopes, wake_function, bin_size);
        }
        else  // CSR_Algo::SteadyState
        {
            // The wake function w_l_csr_caseB is the one between two elementary charges and
            // positive where it decelerates: the longitudinal force on a particle of
            // charge q is -(q/e)^2 times its convolution with the number density, i.e.,
            // -(q/e) / e times the one with the deposited line density q w.

            // Construct the wake function on 2N support
            amrex::Gpu::DeviceVector<amrex::Real> wake_function(num_edges*2, 0.0);
            amrex::Real *const dptr_wake_function = wake_function.data();
            amrex::Real const gamma = ref_part.gamma();
            amrex::Real const charge_factor = ref_part.charge_qe() / ablastr::constant::SI::q_e;

            // The wake depends on the separation z = beta * c * dt along the beam, while the
            // bins are in the coordinate t = c * dt.
            amrex::Real const bin_size_z = ref_part.beta() * bin_size;

            // Integrated Green function: value i is the wake at the center of a bin from
            // the charge in the bin that is i bins closer to the tail, integrated over the
            // separations (i-1/2) * bin_size_z to (i+1/2) * bin_size_z. Value 0 is the
            // self-wake of a bin. The convolution with the line density in t, multiplied
            // with bin_size in convolve_fft, sums over the charge of the bins: we divide by
            // bin_size_z for the line density in z.
            // CSR acts from tail to head, and the tail is at larger t: the source bin has
            // the larger index. These are the negative lags -i, at the indices
            // 2 * num_edges - i. The positive lags stay zero.
            amrex::ParallelFor(num_edges, [=] AMREX_GPU_DEVICE(int i) {
                amrex::Real const s_center = (static_cast<amrex::Real>(i)) * bin_size_z;
                int const fft_index = (i == 0) ? 0 : 2 * num_edges - i;
                dptr_wake_function[fft_index] = -charge_factor / bin_size_z *
                      w_l_csr_caseB(s_center, rc, gamma, bin_size_z);
            });

            // Call convolution function
            return impactx::particles::wakefields::convolve_fft(charge_distribution, wake_function, bin_size);
        }
    }

    /** Calculate the short-range structure wake of the beam
     *
     * @param[in] ref_part the reference particle
     * @param[in] charge_distribution the charge of the beam, @see DepositBeamCharge
     * @param[in] bins the bins of charge_distribution
     * @param[in] wake the tabulated single-particle wake function
     * @return longitudinal force on a particle [N] at the bin edges
     */
    inline amrex::Gpu::DeviceVector<amrex::Real>
    ConvolveShortRangeWake (
        RefPart const & ref_part,
        amrex::Gpu::DeviceVector<amrex::Real> const & charge_distribution,
        BeamBins const & bins,
        elements::mixin::ShortRangeWakeView const wake
    )
    {
        using namespace amrex::literals;

        amrex::Real const bin_size = bins.bin_size;
        int const num_edges = bins.num_edges();

        // Construct wake function on 2N support: it only acts on trailing particles,
        // so the upper half, for negative separations, stays zero.
        // The wake function is tabulated in the separation z = beta * c * dt along the
        // beam, while the bins are in the coordinate t = c * dt.
        amrex::Real const beta = ref_part.beta();

        // The wake function is per unit source charge and positive where it
        // decelerates: the longitudinal force on a test particle of charge q is -q
        // times its convolution with the deposited line density q w.
        amrex::Real const charge = ref_part.charge;

        amrex::Gpu::DeviceVector<amrex::Real> wake_function(num_edges*2, 0.0);
        amrex::Real *const dptr_wake_function = wake_function.data();

        // Trapezoidal rule over each bin ahead of an edge: bin j lies between the
        // separations (k-j-1) * bin_size and (k-j) * bin_size from edge k. A bin at or
        // behind an edge does not act on it, so the first value stays zero.
        amrex::ParallelFor(num_edges - 1, [=] AMREX_GPU_DEVICE(int i) {
            amrex::Real const s_near = static_cast<amrex::Real>(i) * bin_size;
            amrex::Real const s_far = static_cast<amrex::Real>(i + 1) * bin_size;
            dptr_wake_function[i + 1] = -charge * 0.5_rt * (
                w_user(beta * s_near, wake.separation, wake.wake_z, wake.n_data) +
                w_user(beta * s_far, wake.separation, wake.wake_z, wake.n_data));
        });

        // Call convolution function
        return impactx::particles::wakefields::convolve_fft(charge_distribution, wake_function, bin_size);
    }

    /** Distribute a wake from the IO processor to all MPI ranks and kick the beam with it
     *
     * Collective: all MPI ranks call it.
     *
     * @param[inout] particle_container the particle species container
     * @param[inout] convolved_wakefield longitudinal force on a particle [N], the same size on all
     *                                   MPI ranks and its values only needed on the IO processor
     * @param[in] slice_ds slice spacing along s
     * @param[in] bins the bins of the beam
     * @param[in] wake_min position of the first wake value, @see WakePush
     * @param[in] print_wakefield for debugging: print the wakefield to file_name
     * @param[in] file_name output file of print_wakefield
     */
    inline void
    BroadcastAndPush (
        impactx::ImpactXParticleContainer & particle_container,
        amrex::Gpu::DeviceVector<amrex::Real> & convolved_wakefield,
        amrex::Real slice_ds,
        BeamBins const & bins,
        amrex::Real wake_min,
        bool print_wakefield,
        std::string const & file_name
    )
    {
        // Broadcast the global wakefield from the IO processor (which alone
        // computed it) to every MPI rank.
        amrex::ParallelDescriptor::Bcast(
            convolved_wakefield,
            amrex::ParallelDescriptor::IOProcessorNumber(),
            amrex::ParallelDescriptor::Communicator()
        );

        // Check convolution output
        if (print_wakefield && amrex::ParallelDescriptor::IOProcessor())
        {
            // convolved_wakefield is in (non-managed) device memory. Copy it
            // to the host before iterating it on the host for printing.
            amrex::Gpu::HostVector<amrex::Real> h_wakefield(convolved_wakefield.size());
            amrex::Gpu::dtoh_memcpy(h_wakefield.data(), convolved_wakefield.data(),
                                    convolved_wakefield.size() * sizeof(amrex::Real));
            std::cout << "Convolved wakefield: ";
            std::ofstream outfile(file_name);
            int count = 0;
            amrex::Real zlocal = 0.0;
            for (amrex::Real const val : h_wakefield) {
                zlocal = wake_min + count*bins.bin_size;
                std::cout << zlocal << " " << val << " ";
                outfile << zlocal << " " << val << "\n";
                count = count + 1;
            }
            std::cout << "\n";
            outfile.close();
        }

        // Call function to kick particles with wake
        impactx::particles::wakefields::WakePush(
            particle_container, convolved_wakefield, slice_ds, bins.bin_size, wake_min);
    }
} // namespace detail

    /** Function to handle wakefield calculations, including charge deposition,
     * wakefield generation, and convolution.
     *
     * CSR and the short-range wakefield of an element are two separate kicks. Each one bins the
     * beam with its own number of bins, algo.csr_bins and algo.wake_bins.
     *
     * Returns immediately if slice_ds is zero.
     *
     * @param[in] particle_container the particle species container
     * @param[in] element_variant variant type of the lattice element
     * @param[in] slice_ds slice spacing along s
     * @param[in] print_wakefield for debugging: print the wakefields to convolved_wakefield_csr.txt
     *                            and convolved_wakefield_short_range.txt
     */
    template <typename T_Element>
    void HandleWakefield (
        impactx::ImpactXParticleContainer& particle_container,
        T_Element const& element_variant,
        amrex::Real slice_ds,
        bool print_wakefield = false
    )
    {
        if (slice_ds == 0.0) { return; }

        BL_PROFILE("impactx::particles::wakefields::HandleWakefield")

        auto csr = get_csr_algo();

        amrex::ParmParse pp_algo("algo");
        bool short_range_wakefields = false;
        pp_algo.queryAdd("short_range_wakefields", short_range_wakefields);

        // CSR is applied only in elements that bend the reference orbit
        auto const rc = impactx::particles::wakefields::bend_radius(element_variant, particle_container.GetRefParticle());

        // Short-range structure wakes are applied only in elements that carry one. Requesting the
        // view uploads the data to the device, so this only happens if the effect is turned on.
        auto const short_range_wake = short_range_wakefields ?
            impactx::particles::wakefields::ShortRangeWakeElement(element_variant) : std::nullopt;

        // Which effect applies to this very element?
        bool const apply_csr = !(csr == CSR_Algo::False) && rc.has_value();
        bool const apply_short_range_wake = short_range_wake.has_value();

        // Enter loop if wakefields are turned on
        if (apply_csr || apply_short_range_wake)
        {
#ifndef ImpactX_USE_FFT
            throw std::runtime_error(
                std::string(apply_csr ? "algo.csr" : "algo.short_range_wakefields") +
                " was requested but ImpactX was not compiled with FFT support. Recompile with ImpactX_FFT=ON."
            );
#endif

            int csr_bins = 150;
            pp_algo.queryAddWithParser("csr_bins", csr_bins);
            if (apply_csr && csr_bins < 2) {
                throw std::runtime_error("algo.csr_bins must be at least 2");
            }

            int wake_bins = 150;
            pp_algo.queryAddWithParser("wake_bins", wake_bins);
            if (apply_short_range_wake && wake_bins < 2) {
                throw std::runtime_error("algo.wake_bins must be at least 2");
            }

            // No or one particles left, e.g., lost at an aperture
            auto const npart = particle_container.TotalNumberOfParticles(true, false);
            if (npart < 2) { return; }

            // Measure beam size, extract the min, max of particle positions
            [[maybe_unused]] auto const [x_min, y_min, t_min, x_max, y_max, t_max] =
                particle_container.MinAndMaxPositions();

            // Ensure we have a beam with a finite extent in t
            if (t_min == t_max)
            {
                // the effect that is applied in this element
                std::string const model = apply_csr ? "CSR" : "Short-range wakefield";
                std::string const option = apply_csr ? "CSR" : "short_range_wakefields";

                throw std::runtime_error(
                    (apply_csr ? "Coherent Synchrotron Radiation (CSR)" : model) +
                    " modeling was enabled, but the beam is flat in t. " +
                    model + " modeling is a collective effect and requires "
                    "a particle beam with a finite extent in t. "
                    "Please set the " + option + " option to false."
                );
            }

            // Each effect has its own number of bins and its own positions of the wake values.
            // A kick only changes pt: the kicks add up, and the charge deposited on the same bins
            // is the same for both effects.
            amrex::Gpu::DeviceVector<amrex::Real> charge_distribution;

            if (apply_csr)
            {
                detail::BeamBins const bins(csr_bins, t_min, t_max);
                charge_distribution = detail::DepositBeamCharge(particle_container, bins);

                // Pre-size on every rank to the (global) wake length.
                amrex::Gpu::DeviceVector<amrex::Real> csr_wakefield(bins.num_edges(), 0.0);
                if (amrex::ParallelDescriptor::IOProcessor()) {
                    csr_wakefield = detail::ConvolveCSR(
                        particle_container.GetRefParticle(), charge_distribution, bins, csr, *rc);
                }

                detail::BroadcastAndPush(
                    particle_container, csr_wakefield, slice_ds, bins, detail::CSRWakeMin(csr, bins),
                    print_wakefield, "convolved_wakefield_csr.txt");
            }

            if (apply_short_range_wake)
            {
                detail::BeamBins const bins(wake_bins, t_min, t_max);
                if (!(apply_csr && csr_bins == wake_bins)) {
                    charge_distribution = detail::DepositBeamCharge(particle_container, bins);
                }

                // Mean transverse positions per bin, needed for transverse wakes (not implemented
                // yet). Off until then: an extra pass over all particles and an MPI reduction for an
                // unused result. Collective: all MPI ranks call it and get the means of all particles.
                constexpr bool compute_mean_transverse_position = false;
                if constexpr (compute_mean_transverse_position) {
                    amrex::Gpu::DeviceVector<amrex::Real> mean_x(bins.num_bins, 0.0);
                    amrex::Gpu::DeviceVector<amrex::Real> mean_y(bins.num_bins, 0.0);
                    impactx::particles::wakefields::MeanTransversePosition(
                        particle_container, mean_x, mean_y, bins.bin_min, bins.bin_size);
                }

                // Pre-size on every rank to the (global) wake length.
                amrex::Gpu::DeviceVector<amrex::Real> short_range_wakefield(bins.num_edges(), 0.0);
                if (amrex::ParallelDescriptor::IOProcessor()) {
                    short_range_wakefield = detail::ConvolveShortRangeWake(
                        particle_container.GetRefParticle(), charge_distribution, bins, *short_range_wake);
                }

                detail::BroadcastAndPush(
                    particle_container, short_range_wakefield, slice_ds, bins, bins.bin_min,
                    print_wakefield, "convolved_wakefield_short_range.txt");
            }
        }
    }

} // namespace impactx::particles::wakefields

#endif // HANDLE_WAKEFIELD_H
