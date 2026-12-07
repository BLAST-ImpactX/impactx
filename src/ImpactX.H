/* Copyright 2022-2026 The Regents of the University of California, through Lawrence
 *           Berkeley National Laboratory (subject to receipt of any required
 *           approvals from the U.S. Dept. of Energy). All rights reserved.
 *
 * This file is part of ImpactX.
 *
 * Authors: Axel Huebl, Chad Mitchell, Ji Qiang
 * License: BSD-3-Clause-LBNL
 */
#ifndef IMPACT_X_H
#define IMPACT_X_H

#include "elements/All.H"
#include "Lattice.H"
#include "initialization/AmrCoreData.H"
#include "particles/distribution/All.H"
#include "tracking/TrackingState.H"
#ifdef ImpactX_ADJOINT
#include "particles/AdjointState.H"
#endif

#include <AMReX_REAL.H>

#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>


namespace impactx
{
    /** An ImpactX simulation
     *
     * This is the central ImpactX simulation class
     */
    class ImpactX
    {
      public:
        /** Construct an ImpactX simulation object
         */
        ImpactX ();

        // removed constructors/assignments
        ImpactX (ImpactX const&) = delete;
        ImpactX (ImpactX &&) = delete;
        void operator= (ImpactX const&) = delete;
        void operator= (ImpactX &&) = delete;

        /** Destruct the ImpactX simulation object
         */
        ~ImpactX ();

        /** Deallocate all contexts and data
         *
         * Finalizes the elements, empties the lattice, releases the hooks and shuts AMReX
         * down, in that order. Refuses while a tracking traversal is walking the lattice.
         *
         * Calls @see m_release_lattice_owners after emptying the lattice and before
         * shutting AMReX down, including when called from the destructor.
         */
        void finalize ();

        /** Finalize the lattice elements
         *
         * Runs each element's ``finalize()`` once per lattice position: a beam monitor
         * closes its output series, an element owning device arrays releases them, a
         * programmable element runs its finalize hook. Called by @see finalize.
         */
        void finalize_elements ();

        /** Initialize AMReX blocks/grids for domain decomposition & space charge mesh.
         *
         * This must come first, before particle beams and lattice elements are
         * initialized.
         */
        void init_grids ();

        /** Initialize the particle beam distribution
         *
         * This clears and initialized the particle beam from input file and
         * command-line options, as parsed by amrex::ParmParse.
         */
        void initBeamDistributionFromInputs ();

        /** Initialize the list of lattice elements
         *
         * This clears and initialized the accelerator lattice elements from
         * input file and command-line options, as parsed by amrex::ParmParse.
         */
        void initLatticeElementsFromInputs ();

        /** Generate and add n particles to the particle container
         *
         * Will also resize the geometry based on the updated particle
         * distribution's extent and then redistribute particles in according
         * AMReX grid boxes.
         *
         * @param bunch_charge bunch charge (C)
         * @param distr distribution function to draw from (object)
         * @param npart number of particles to draw
         * @param spin_distr optional spin distribution
         */
        void
        add_particles (
            amrex::ParticleReal bunch_charge,
            distribution::KnownDistributions distr,
            amrex::Long npart,
            std::optional<distribution::SpinvMF> spin_distr = std::nullopt
        );

        /** Validate the simulation is ready to run the particle tracking loop via @see track_particles
         */
        void validate ();

        /** Check inputs for unused parameters (e.g. typos) after step 1
         *
         * @return true if successful
         */
        bool early_param_check ();

        /** Run the main simulation loop
         */
        void evolve ();

        /** Run the particle tracking simulation loop
         */
        void track_particles ();

#ifdef ImpactX_ADJOINT
        /** Check that the simulation can be differentiated with track_particles_adjoint.
         *
         * @throws std::runtime_error if spin tracking or a collective effect is active,
         *         if the particle boundary condition is not open, if user hooks are
         *         registered (they run only in the forward pass), if a lattice element
         *         provides no VJP, or if a LinearMap is not symplectic
         */
        void validate_adjoint () const;

        /** Run the reverse-mode (adjoint / VJP) tracking loop.
         *
         * Walks the lattice and the reference particle backward with the inverse
         * maps, with no taped state. The beam's cotangent components
         * (@see add_cotangent_components) must hold the loss gradient w.r.t. the final
         * beam state. On return, the beam and the reference particle hold the
         * recovered initial state, and the cotangent components the gradient w.r.t.
         * it. MPI collective.
         *
         * @param[in] param_elements lattice positions (0-based) whose parameter
         *            gradients are needed; the other elements only propagate the
         *            state cotangents. Default: none.
         * @param[in,out] reference_energy the cotangent of the reference energy
         *            (@see ReferenceEnergyAdjoint): the elements whose parameters that
         *            change the reference energy are differentiated, the gradient of the
         *            loss w.r.t. the exit energy, and the gradient w.r.t. the entrance
         *            energy (out). Default (nullptr): all elements of param_elements
         *            that change the reference energy, no gradient w.r.t. the exit
         *            and the entrance energy.
         * @return per lattice position, in forward order: the element's parameter
         *         gradients, @c n_adjoint_params() values (zeros where not
         *         requested), summed over the MPI ranks
         * @throws std::runtime_error if validate_adjoint fails, the cotangent
         *         components are missing, or an element of reference_energy does not
         *         change the reference energy; std::out_of_range for a position outside
         *         the lattice. The beam state is then unchanged.
         * @throws std::logic_error if the pass pushed another number of slices than
         *         the lattice has, which the cotangent of the reference energy relies on
         *         (an internal error, found after the pass: the beam is then
         *         back-tracked)
         */
        std::vector<std::vector<amrex::ParticleReal>>
        track_particles_adjoint (
            std::vector<int> const & param_elements = {},
            ReferenceEnergyAdjoint * reference_energy = nullptr);
#endif

        /** Run the envelope tracking simulation loop
         *
         * Modeled as linear transport of the covariance matrix.
         */
        void track_envelope ();

        /** Run the reference orbit tracking simulation loop
         */
        void track_reference (RefPart & ref);

        /** Query input for warning logger variables and set up warning logger accordingly
         *
         * Input variables are: ``always_warn_immediately`` and ``abort_on_warning_threshold``.
         */
        void init_warning_logger ();

        /** The AMReX core object that contains AMR hierarchy, \see amrex::AmrCore
         *
         * Inside here, we store our particle containers and space charge fields.
         */
        std::unique_ptr<initialization::AmrCoreData> amr_data;

        /** Resize the mesh, based on the extent of the bunch of particle
         *
         * This only changes the physical extent of the mesh, but not the
         * number of grid cells.
         */
        void ResizeMesh ();

        /** The elements defining the accelerator lattice
         *
         * Held indirectly so that it has an address of its own. Python hands out a view of
         * this lattice and keys that view on where the lattice lives; a lattice that were
         * part of the simulation would give its address back when the simulation ended, and
         * a later simulation allocated in the same place would be handed the earlier view.
         * A share keeps the lattice where it is for as long as anyone refers to it.
         */
        std::shared_ptr<Lattice> m_lattice = std::make_shared<Lattice>();

        /** Release external lattice owners after emptying the lattice, before AMReX teardown.
         *
         * The Python bindings install a callback holding only a weak reference to the
         * lattice view, so it does not prevent garbage collection of the simulation.
         */
        std::function<void()> m_release_lattice_owners;

        /** Was init_grids already called?
         *
         * Some operations, like resizing a simulation in terms of cells and changing blocking
         * factors are not possible after they were initialized in AMReX. This keeps track
         * of this.
         */
        bool initialized ()
        {
            return m_grids_initialized;
        }

        /** Call user-defined functions while the simulation is running.
         *
         * Check if an optional, user-defined function is registered by
         * name and if yes, call it.
         *
         * @see m_hook for function signature:
         *   void user_defined_hook (ImpactX *);
         *
         * @param name the name of the hook
         * @return true if a user-defined function was called
         */
        bool call_hook (std::string const & name);

        std::unordered_map<
            std::string,
            std::function<void(ImpactX *)>
        > m_hook;  //! hooks that users can call, released by @see finalize

        /** A few states during tracking loops, useful to know in hooks (Python callback functions).
         */
        TrackingState m_tracking_state;

      private:
        /** Keeps track if init_grids was called.
         *
         * Some operations, like resizing a simulation in terms of cells and changing blocking
         * factors are not possible after they were initialized in AMReX. This keeps track
         * of this.
         */
        bool m_grids_initialized = false;
    };

} // namespace impactx

#endif // IMPACT_X_H
