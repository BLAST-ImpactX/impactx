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

#include "elements/helper/Accessors.H"
#include "particles/ImpactXParticleContainer.H"
#include "tracking/KickPosition.H"
#include "ChargeBinning.H"
#include "BendRadius.H"
#include "CSRKickModel.H"
#include "ShortRangeWakeElement.H"
#include "WakeConvolution.H"
#include "WakePush.H"

#include <AMReX_GpuContainers.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuParallelReduce.H>
#include <AMReX_ParallelDescriptor.H>

#include <cmath>
#include <exception>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>


namespace impactx::particles::wakefields
{
    /** Function to handle wakefield calculations, including charge deposition,
     * wakefield generation (built-in models or a user-provided CSR kick model),
     * and the momentum kick.
     *
     * Returns immediately if slice_ds is zero.
     *
     * @param[in] particle_container the particle species container
     * @param[in] element_variant variant type of the lattice element
     * @param[in] slice_ds length along s over which the kick is applied
     * @param[in] kick_position where in the element the kick is applied
     * @param[in] csr_kick_model optional user-provided CSR kick model;
     *            empty selects the built-in analytic CSR model
     * @param[in] print_wakefield for debugging: print the wakefield to convolved_wakefield.txt
     */
    template <typename T_Element>
    void HandleWakefield (
        impactx::ImpactXParticleContainer& particle_container,
        T_Element const& element_variant,
        amrex::Real slice_ds,
        KickPosition const & kick_position,
        CSRKickModel const & csr_kick_model = {},
        bool print_wakefield = false
    )
    {
        if (slice_ds == 0.0) { return; }

        BL_PROFILE("impactx::particles::wakefields::HandleWakefield")

        using namespace amrex::literals;

        amrex::ParmParse pp_algo("algo");

        bool csr = false;
        pp_algo.queryAdd("csr", csr);

        bool short_range_wakefields = false;
        pp_algo.queryAdd("short_range_wakefields", short_range_wakefields);

        // CSR is applied only in elements that bend the reference orbit
        auto const signed_rc = impactx::particles::wakefields::signed_bend_radius(
            element_variant, particle_container.GetRefParticle());

        // Short-range structure wakes are applied only in elements that carry one. Requesting the
        // view uploads the data to the device, so this only happens if the effect is turned on.
        auto const short_range_wake = short_range_wakefields ?
            impactx::particles::wakefields::ShortRangeWakeElement(element_variant) : std::nullopt;

        // Which effect applies to this very element?
        bool const apply_csr = csr && signed_rc.has_value();
        bool const apply_short_range_wake = short_range_wake.has_value();

        // A user-provided CSR kick model replaces the built-in analytic CSR model
        bool const use_csr_kick_model = apply_csr && static_cast<bool>(csr_kick_model);

        // Enter loop if wakefields are turned on
        if (apply_csr || apply_short_range_wake)
        {
#ifndef ImpactX_USE_FFT
            // the built-in models convolve with FFTs, a user-provided CSR kick model does not
            bool const builtin_csr = apply_csr && !use_csr_kick_model;
            if (builtin_csr || apply_short_range_wake)
            {
                throw std::runtime_error(
                    std::string(builtin_csr ? "algo.csr" : "algo.short_range_wakefields") +
                    " was requested but ImpactX was not compiled with FFT support. Recompile with ImpactX_FFT=ON" +
                    (builtin_csr ? " or provide a user-defined CSR kick model (csr_kick_model)." : ".")
                );
            }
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

            // Set parameters for charge deposition
            bool const is_unity_particle_weight = false; // Only true if w = 1

            int const num_bins = apply_csr ? csr_bins : wake_bins;  // Set resolution
            amrex::Real const bin_min = t_min;
            amrex::Real const bin_max = t_max;
            amrex::Real const bin_size = (bin_max - bin_min) / (num_bins - 1);  // number of evaluation points

            // Allocate memory for the charge profile: num_bins bins and one empty bin above bin_max
            amrex::Gpu::DeviceVector<amrex::Real> charge_distribution(num_bins + 1, 0.0);

            // Call charge deposition function
            impactx::particles::wakefields::DepositCharge1D(particle_container, charge_distribution, bin_min, bin_size, is_unity_particle_weight);

            // Sum up all partial charge histograms to one MPI process to calculate the global wakefield.
            // Once calculated, we will distribute convolved_wakefield back to every MPI process.
            amrex::ParallelReduce::Sum(
                charge_distribution,
                amrex::ParallelDescriptor::IOProcessorNumber(),
                amrex::ParallelDescriptor::Communicator()
            );

            // Mean transverse positions per bin, needed for transverse wakes (not implemented
            // yet). Off until then: an extra pass over all particles and an MPI reduction for an
            // unused result. Collective: all MPI ranks call it and get the means of all particles.
            constexpr bool compute_mean_transverse_position = false;
            if constexpr (compute_mean_transverse_position) {
                amrex::Gpu::DeviceVector<amrex::Real> mean_x(num_bins, 0.0);
                amrex::Gpu::DeviceVector<amrex::Real> mean_y(num_bins, 0.0);
                impactx::particles::wakefields::MeanTransversePosition(
                    particle_container, mean_x, mean_y, bin_min, bin_size,
                    is_unity_particle_weight);
            }

            // The slopes and the wake live on the bin edges bin_min + k * bin_size, k = 0..num_bins.
            int const num_edges = num_bins + 1;

            // Pre-size on every rank to the (global) wake length.  On the IO
            // processor this is overwritten by the convolution result or the
            // CSR kick model result of the same length.
            amrex::Gpu::DeviceVector<amrex::Real> convolved_wakefield(num_edges, 0.0);

            // Transverse forces at the bin edges: only a user-provided CSR kick model returns
            // them, and they are only allocated then. Empty means no transverse kick.
            amrex::Gpu::DeviceVector<amrex::Real> wake_px;
            amrex::Gpu::DeviceVector<amrex::Real> wake_py;

            if (use_csr_kick_model)
            {
                // Mean transverse positions per bin, for the beam profile passed to the model.
                // Collective: all MPI ranks call it and get the means of all particles.
                amrex::Gpu::DeviceVector<amrex::Real> mean_x(num_bins + 1, 0.0);
                amrex::Gpu::DeviceVector<amrex::Real> mean_y(num_bins + 1, 0.0);
                impactx::particles::wakefields::MeanTransversePosition(
                    particle_container, mean_x, mean_y, bin_min, bin_size,
                    is_unity_particle_weight);

                int const io_rank = amrex::ParallelDescriptor::IOProcessorNumber();
                bool const serial = amrex::ParallelDescriptor::NProcs() == 1;
                int has_transverse = 0;  // bit 0: px is present, bit 1: py is present
                int model_succeeded = 1;
                std::string model_error;

                if (amrex::ParallelDescriptor::IOProcessor())
                {
                    auto invoke_model = [&] ()
                    {
                        // Assemble the binned beam profile (global charge on the IO processor)
                        CSRProfile profile;
                        profile.charge = charge_distribution;  // copy: a model may modify it
                        profile.mean_x = std::move(mean_x);
                        profile.mean_y = std::move(mean_y);
                        profile.bin_min = bin_min;
                        profile.bin_size = bin_size;
                        profile.num_bins = num_bins;

                        // Assemble the element context: lengths are positive in both tracking
                        // directions, positions are counted from the element entrance
                        CSRElementContext context;
                        context.element_name = elements::name(element_variant);
                        context.element_type = elements::type(element_variant);
                        context.rc = std::abs(*signed_rc);
                        context.signed_rc = *signed_rc;
                        context.ds = std::abs(elements::ds(element_variant));
                        context.nslice = kick_position.nslice;
                        context.slice = kick_position.slice;
                        context.s = kick_position.s;
                        context.slice_ds = context.ds / static_cast<amrex::ParticleReal>(kick_position.nslice);
                        context.ref = particle_container.GetRefParticle();

                        // Ensure all deposition results are visible to the model
                        amrex::Gpu::streamSynchronize();

                        // Call the user-provided kick model
                        CSRKick kick = csr_kick_model(profile, context);

                        if (static_cast<int>(kick.pt.size()) != num_edges ||
                            !(kick.px.empty() || static_cast<int>(kick.px.size()) == num_edges) ||
                            !(kick.py.empty() || static_cast<int>(kick.py.size()) == num_edges))
                        {
                            throw std::runtime_error(
                                "HandleWakefield: the user-provided CSR kick model returned "
                                "arrays of wrong length for element type '" +
                                context.element_type + "' (name: '" + context.element_name +
                                "', slice " + std::to_string(context.slice) + "): expected " +
                                std::to_string(num_edges) + " values per component."
                            );
                        }

                        convolved_wakefield = std::move(kick.pt);
                        wake_px = std::move(kick.px);
                        wake_py = std::move(kick.py);
                        has_transverse = (wake_px.empty() ? 0 : 1) | (wake_py.empty() ? 0 : 2);
                    };

                    if (serial)
                    {
                        // Preserve the original (e.g., Python) exception type and traceback.
                        invoke_model();
                    }
                    else
                    {
                        // Do not leave the other ranks waiting in the broadcasts below.
                        try
                        {
                            invoke_model();
                        }
                        catch (std::exception const & error)
                        {
                            model_succeeded = 0;
                            model_error = error.what();
                        }
                        catch (...)
                        {
                            model_succeeded = 0;
                            model_error = "The CSR kick model raised an unknown exception.";
                        }
                    }
                }

                if (!serial)
                {
                    // Raise a model failure on the IO processor on every rank.
                    amrex::ParallelDescriptor::Bcast(&model_succeeded, 1, io_rank);
                    if (!model_succeeded)
                    {
                        int error_size = static_cast<int>(model_error.size());
                        amrex::ParallelDescriptor::Bcast(&error_size, 1, io_rank);
                        model_error.resize(error_size);
                        if (error_size > 0) {
                            amrex::ParallelDescriptor::Bcast(model_error.data(), error_size, io_rank);
                        }
                        throw std::runtime_error(model_error);
                    }

                    // Which transverse forces are present: pre-size the receiving ranks for the
                    // broadcasts below.
                    amrex::ParallelDescriptor::Bcast(&has_transverse, 1, io_rank);
                    if (!amrex::ParallelDescriptor::IOProcessor())
                    {
                        if (has_transverse & 1) { wake_px.resize(num_edges, 0.0); }
                        if (has_transverse & 2) { wake_py.resize(num_edges, 0.0); }
                    }
                }
            }

            if (amrex::ParallelDescriptor::IOProcessor()) {
                if (apply_csr && !use_csr_kick_model){
                    // Slopes of the charge density at the bin edges, with zero charge density below
                    // bin_min: edge k lies between bin k-1 and bin k, edge 0 is the rising edge of bin 0
                    // The CSR wake function is the one between two elementary charges: the force
                    // between particles of charge q is (q/e)^2 times its convolution with the
                    // slopes of the number density, i.e., (q/e) / e times the slopes of the
                    // deposited charge q w.
                    // The sign here is due to the fact that deposition occurs along t, while we need the
                    // derivative of the line density along z.
                    amrex::Real const charge_qe = particle_container.GetRefParticle().charge_qe();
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
                    auto const dR = std::abs(*signed_rc);  // for NVCC capture; set, since CSR applies
                    amrex::ParallelFor(num_edges*2, [=] AMREX_GPU_DEVICE(int i) {
                        if (i < num_edges) {
                            amrex::Real const s = static_cast<amrex::Real>(i) * bin_size;
                            // The sign on the argument of s is due to the fact that CSR acts from tail-to-head, so that s_source - s_observation < 0.
                            dptr_wake_function[i] = impactx::particles::wakefields::w_l_csr(-s, dR, bin_size);
                        }
                        else if (i > num_edges) {
                            amrex::Real const s = static_cast<amrex::Real>(i - 2*num_edges) * bin_size;
                            // The sign on the argument of s is due to the fact that CSR acts from tail-to-head, so that s_source - s_observation < 0.
                            dptr_wake_function[i] = impactx::particles::wakefields::w_l_csr(-s, dR, bin_size);
                        }
                    });

                    // Call convolution function
                    convolved_wakefield = impactx::particles::wakefields::convolve_fft(slopes, wake_function, bin_size);
                }
                if (apply_short_range_wake){
                    // Construct wake function on 2N support: it only acts on trailing particles,
                    // so the upper half, for negative separations, stays zero
                    auto const wake = *short_range_wake;  // trivially copyable view, captured by value
                    // The wake function is tabulated in the separation z = beta * c * dt along the
                    // beam, while the bins are in the coordinate t = c * dt.
                    amrex::Real const bin_size_user =
                        wake.dz / particle_container.GetRefParticle().beta();

                    // The wake function is per unit source charge and positive where it
                    // decelerates: the longitudinal force on a test particle of charge q is -q
                    // times its convolution with the deposited line density q w.
                    amrex::Real const charge = particle_container.GetRefParticle().charge;

                    amrex::Gpu::DeviceVector<amrex::Real> wake_function(num_edges*2, 0.0);
                    amrex::Real *const dptr_wake_function = wake_function.data();

                    // Trapezoidal rule over each bin ahead of an edge: bin j lies between the
                    // separations (k-j-1) * bin_size and (k-j) * bin_size from edge k. A bin at or
                    // behind an edge does not act on it, so the first value stays zero.
                    amrex::ParallelFor(num_edges - 1, [=] AMREX_GPU_DEVICE(int i) {
                        amrex::Real const s_near = static_cast<amrex::Real>(i) * bin_size;
                        amrex::Real const s_far = static_cast<amrex::Real>(i + 1) * bin_size;
                        dptr_wake_function[i + 1] = -charge * 0.5_rt * (
                            w_user(s_near, wake.wake_z, wake.n_data, bin_size_user) +
                            w_user(s_far, wake.wake_z, wake.n_data, bin_size_user));
                    });

                    // Call convolution function
                    convolved_wakefield = impactx::particles::wakefields::convolve_fft(charge_distribution, wake_function, bin_size);
                }

            }

            // Broadcast the global wakefield from the IO processor (which alone
            // computed it) to every MPI rank. Receivers are pre-sized above.
            amrex::ParallelDescriptor::Bcast(
                convolved_wakefield,
                amrex::ParallelDescriptor::IOProcessorNumber(),
                amrex::ParallelDescriptor::Communicator()
            );
            if (!wake_px.empty())
            {
                amrex::ParallelDescriptor::Bcast(
                    wake_px,
                    amrex::ParallelDescriptor::IOProcessorNumber(),
                    amrex::ParallelDescriptor::Communicator()
                );
            }
            if (!wake_py.empty())
            {
                amrex::ParallelDescriptor::Bcast(
                    wake_py,
                    amrex::ParallelDescriptor::IOProcessorNumber(),
                    amrex::ParallelDescriptor::Communicator()
                );
            }

            // Check convolution output
            if (print_wakefield && amrex::ParallelDescriptor::IOProcessor())
            {
                // convolved_wakefield is in (non-managed) device memory. Copy it
                // to the host before iterating it on the host for printing.
                amrex::Gpu::HostVector<amrex::Real> h_wakefield(convolved_wakefield.size());
                amrex::Gpu::dtoh_memcpy(h_wakefield.data(), convolved_wakefield.data(),
                                        convolved_wakefield.size() * sizeof(amrex::Real));
                std::cout << "Convolved wakefield: ";
                std::ofstream outfile("convolved_wakefield.txt");
                int count = 0;
                amrex::Real zlocal = 0.0;
                for (amrex::Real const val : h_wakefield) {
                    zlocal = bin_min + count*bin_size;
                    std::cout << zlocal << " " << val << " ";
                    outfile << zlocal << " " << val << "\n";
                    count = count + 1;
                }
                std::cout << "\n";
                outfile.close();
            }

            // Call function to kick particles with wake
            impactx::particles::wakefields::WakePush(
                particle_container, convolved_wakefield, wake_px, wake_py, slice_ds, bin_size, t_min);
        }
    }

} // namespace impactx::particles::wakefields

#endif // HANDLE_WAKEFIELD_H
