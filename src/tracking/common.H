/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACTX_TRACKING_COMMON_H
#define IMPACTX_TRACKING_COMMON_H

#include "elements/All.H"
#include "Lattice.H"
#include "elements/helper/Accessors.H"
#include "particles/ReferenceParticle.H"
#include "tracking/KickPosition.H"
#include "tracking/TrackingDirection.H"
#include "tracking/TrackingState.H"

#include <AMReX_BLProfiler.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <list>
#include <stdexcept>
#include <string>


namespace impactx
{
    /** Traverse the lattice, for any of the tracking models.
     *
     *  This function performs the nested lattice traversal (looping over periods,
     *  then over the beamline elements in each period, then over the
     *  collective-effect slices within each element). It also maintains the
     *  user-defined hooks, the reference-particle edge update and the global step
     *  counter.
     *
     *  The tracked quantity enters only through the callables below, so that particle
     *  tracking (@see ImpactX::track_particles), envelope tracking
     *  (@see ImpactX::track_envelope) and reference-particle tracking
     *  (@see ImpactX::track_reference) traverse the lattice identically and compose their
     *  collective kicks to the same order.
     *
     *  The caller supplies the per-slice physics as three composable operations: the
     *  collective kick @p collective_kicks ``K`` (space charge, CSR, ISR, ...), the
     *  element transport @p element_push ``M`` (the external-field map of one
     *  element slice) and the @p slice_diagnostics book-keeping (boundary conditions,
     *  lost particles, slice diagnostics), which runs once per slice. A model without
     *  collective effects passes @p collective_effects false, and its @p collective_kicks
     *  is then never called.
     *
     *  With collective effects active (@p collective_effects) and @p strang_split on, every
     *  slice is composed as a second-order, time-symmetric Strang split. Which of the two
     *  operators is halved depends on the element:
     *      ``M(ds/2) K(ds) M(ds/2)``
     *  for an element that can be subdivided (@see elements::can_slice): half of the slice
     *  transport, the collective kick at the slice midpoint, then the other half. The half
     *  transports are realized by temporarily doubling the element's ``nslice``, which simply
     *  halves the ds per slice. The collective kick still runs only once per slice.
     *      ``K(ds/2) M(ds) K(ds/2)``
     *  for every other element: the kick is linear in the slice length, so halving it needs no
     *  subdivision, at the price of a second collective kick per slice.
     *  Turning the split off composes kick and transport to first order instead:
     *  ``K(ds) M(ds)`` forward and ``M(ds) K(ds)`` backward.
     *  Zero-length elements and runs without collective effects apply ``M`` alone, since a
     *  kick over zero length leaves the momenta unchanged. Typically, thin elements are
     *  embedded in drift elements, which experience the collective effect kicks.
     *  Elements whose push already models collective effects (@see
     *  elements::includes_collective_effects) also apply ``M`` alone: ImpactX applies no
     *  additional collective effect kicks for them, so that these effects are not applied
     *  twice.
     *
     *  The reference-particle edge is set once per element and in both directions:
     *  s-dependent (soft-edge) maps integrate their on-axis field profile relative to it,
     *  so the second half-map continues where the first one ended.
     *
     *  ``Backward`` tracking mirrors the traversal (periods, elements and slices in
     *  reverse), reverses each element map (``M -> M^-1``) and inverts each kick (the
     *  negated ``ds`` makes ``slice_ds`` negative). This is the exact time-reverse of
     *  forward tracking. Hooks, the step counter and the tracking-state element pointer
     *  are maintained on ``Forward`` tracking only.
     *
     *  The number of periods (``lattice.periods``) and verbosity (``impactx.verbose``)
     *  are read from the inputs. The step counter is advanced from its current value,
     *  so the caller is expected to reset it (to 0) before a forward run. At least one
     *  period is always traversed, so on return ``tracking_state.m_period`` holds the
     *  last period that was tracked.
     *
     *  @tparam HookFn callable ``void (std::string const & name)`` invoking a named hook
     *  @tparam CollectiveKicks callable
     *    ``void (elements::ElementHandle & element, amrex::ParticleReal slice_ds,
     *            KickPosition const & kick_position)``
     *    applying the collective-effect kick over the length @p slice_ds at the position
     *    @p kick_position in the element
     *  @tparam ElementPush callable
     *    ``void (elements::ElementHandle & element, int step, int period)``
     *    applying one slice of the element's external-field transport map (no book-keeping)
     *  @tparam SliceDiagnostics callable ``void (int step, int period)`` running the
     *    once-per-slice book-keeping (boundary conditions, lost particles, slice diagnostics)
     *  @param[in,out] lattice the beamline elements to traverse
     *  @param[in,out] ref reference particle, its element edge is set once per element
     *  @param[in,out] tracking_state tracking state shared with hooks (element, step, period);
     *                 its ``m_direction`` selects the traversal direction
     *  @param[in] collective_effects whether any collective kick is active in this run
     *  @param[in] strang_split whether to Strang-split the collective kicks (second order),
     *                 false composes kick and transport to first order
     *  @param[in] call_hook registry for user-specified callback hooks
     *  @param[in] collective_kicks applies the collective effect kicks (SC, CSR, ISR, ...)
     *  @param[in] element_push applies the external-field map of one element slice
     *  @param[in] slice_diagnostics once-per-slice book-keeping and diagnostics
     */
    template <
        typename HookFn, typename CollectiveKicks,
        typename ElementPush, typename SliceDiagnostics
    >
    void track_lattice (
        Lattice & lattice,
        RefPart & ref,
        TrackingState & tracking_state,
        bool collective_effects,
        bool strang_split,
        HookFn const & call_hook,
        CollectiveKicks && collective_kicks,
        ElementPush && element_push,
        SliceDiagnostics && slice_diagnostics
    )
    {
        // the period loop below takes the address of the first element; only
        // ImpactX::track_particles runs validate(), which rejects this earlier
        if (lattice.empty())
        {
            throw std::runtime_error("Beamline lattice has zero elements. Not yet initialized?");
        }

        bool const forward = tracking_state.forward();

        // Reject changes to the sequence of elements while we are walking it. Changing an
        // element's own parameters from a hook stays allowed; that is how a lattice is
        // retuned mid-run.
        Lattice::TraversalGuard const traversal(lattice);

        // Give up the share of the current element on every exit, including one taken by
        // an exception out of a user hook. The state is reachable from Python as
        // ``sim.tracking_element``, so a share left behind outlives the run and keeps a
        // finalized element alive. Backward tracking never sets it.
        struct ReleaseTrackedElement
        {
            TrackingState & m_state;
            bool m_active;
            ~ReleaseTrackedElement () { if (m_active) { m_state.set_no_element(); } }
        } const release_tracked{tracking_state, forward};

        // periods through the lattice (turns/cycles) and verbosity
        int num_periods = 1;
        amrex::ParmParse("lattice").queryAddWithParser("periods", num_periods);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(num_periods >= 1, "lattice.periods must be >= 1");
        int verbose = 1;
        amrex::ParmParse("impactx").queryAddWithParser("verbose", verbose);

        int & step = tracking_state.m_step;

        // visit one element for all of its space-charge slices
        auto visit_element = [&] (
            elements::ElementHandle & element_variant,
            int period
        )
        {
            // set the reference-particle edge to the entrance of this element: s-dependent
            // (soft-edge) maps integrate their on-axis field profile relative to it
            ref.set_edge();

            if (forward)
            {
                // book-keeping: currently visited element reference
                tracking_state.m_element = element_variant;

                // optional, user-defined function call
                call_hook("before_element");
            }
            else
            {
                // backward tracking: invert this element's map in place so the element
                // transport below applies the inverse map M^-1.
                elements::reverse(element_variant);
            }

            // number of slices used for the application of space charge
            int const nslice = elements::nslice(element_variant);
            amrex::ParticleReal const slice_ds = elements::slice_ds(element_variant); // in meters

            // length of a slice, also in backward tracking (negative slice_ds)
            amrex::ParticleReal const slice_length = std::abs(slice_ds);

            // zero-length elements receive no kick: it would leave the momenta unchanged
            bool const finite_length = slice_ds != amrex::ParticleReal(0);
            // elements that model collective effects in their own push receive no kick either
            bool const element_includes_collective_effects =
                elements::includes_collective_effects(element_variant);
            bool const kick =
                collective_effects && finite_length && !element_includes_collective_effects;

            // second-order, time-symmetric Strang split of the kick ``K`` and transport ``M``
            bool const strang = kick && strang_split;

            // which of the two is halved: an element that can be subdivided puts the
            // transport outside (MKM), any other one halves the kick instead (KMK)
            bool const split_transport = strang && elements::can_slice(element_variant);
            bool const split_kick = strang && !split_transport;

            // sub-steps for space charge within the element
            for (int s = 0; s < nslice; ++s)
            {
                BL_PROFILE("ImpactX::evolve::slice_step");
                int const slice_step = forward ? s : (nslice - 1 - s);

                // where a kick can be applied in this slice, counted from the element entrance
                auto const kick_at = [slice_step, nslice, slice_length] (amrex::ParticleReal slices) {
                    return KickPosition{slice_step, nslice, slices * slice_length};
                };
                auto const slice_begin = static_cast<amrex::ParticleReal>(slice_step);
                KickPosition const at_entrance = kick_at(slice_begin);
                KickPosition const at_midpoint = kick_at(slice_begin + amrex::ParticleReal(0.5));
                KickPosition const at_exit = kick_at(slice_begin + amrex::ParticleReal(1));

                if (forward)
                {
                    step++;
                    if (verbose > 0) {
                        amrex::Print() << "\n++++ Starting step=" << step
                                       << " slice_step=" << slice_step;
                    }

                    // optional, user-defined function call
                    call_hook("before_slice");
                }

                if (split_transport)
                {
                    // M(ds/2) K(ds) M(ds/2): the doubled slice count halves each transport
                    elements::ScopedNslice const half_slices(element_variant, 2 * nslice);
                    element_push(element_variant, step, period);
                    collective_kicks(element_variant, slice_ds, at_midpoint);
                    element_push(element_variant, step, period);
                }
                else if (split_kick)
                {
                    // K(ds/2) M(ds) K(ds/2): the kick is linear in the slice length, so
                    // halving it needs no subdivision of the element
                    //   The beam enters a slice at its entrance going forward, at its exit
                    //   going backward.
                    amrex::ParticleReal const half_ds = amrex::ParticleReal(0.5) * slice_ds;
                    collective_kicks(element_variant, half_ds, forward ? at_entrance : at_exit);
                    element_push(element_variant, step, period);
                    collective_kicks(element_variant, half_ds, forward ? at_exit : at_entrance);
                }
                else if (kick)
                {
                    // the split is turned off: first-order composition
                    //   The kick is at the slice entrance in both directions.
                    if (forward)
                    {
                        collective_kicks(element_variant, slice_ds, at_entrance);
                        element_push(element_variant, step, period);
                    }
                    else
                    {
                        element_push(element_variant, step, period);
                        collective_kicks(element_variant, slice_ds, at_entrance);
                    }
                }
                else
                {
                    // zero-length slice, no collective effects, or effects modeled by the
                    // element push itself: transport only
                    element_push(element_variant, step, period);
                }

                // once-per-slice book-keeping and diagnostics
                slice_diagnostics(step, period);
            }

            if (forward)
            {
                // optional, user-defined function call
                call_hook("after_element");
            }
            else
            {
                // restore the forward element map (reverse() is an involution)
                elements::reverse(element_variant);
            }
        };

        // loop over channel periods or ring turns
        for (int p = 0; p < num_periods; ++p)
        {
            int const period = forward ? p : (num_periods - 1 - p);

            // the period is the position in the lattice, tracked in both directions
            tracking_state.m_period = period;

            if (forward)
            {
                // book-keeping update
                tracking_state.m_element = lattice.front();

                // optional, user-defined function call
                call_hook("before_period");
            }

            // loop over lattice elements
            if (forward)
            {
                for (auto & element_variant : lattice)
                {
                    visit_element(element_variant, period);
                }
            }
            else
            {
                for (auto it = lattice.rbegin(); it != lattice.rend(); ++it)
                {
                    visit_element(*it, period);
                }
            }

            // optional, user-defined function call
            if (forward) { call_hook("after_period"); }
        }

    }
} // namespace impactx

#endif // IMPACTX_TRACKING_COMMON_H
