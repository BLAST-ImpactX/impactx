#!/usr/bin/env python3
#
# Copyright 2022-2026 The ImpactX Community
#
# Authors: Axel Huebl
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

"""
Tests for element lifetime management with dynamic GPU data.

These tests verify that elements with dynamic GPU data (like SoftSolenoid,
RFCavity, etc.) can be:
1. Created before AMReX/ImpactX is initialized
2. Cleaned up properly even if never added to a lattice
3. Reused across multiple simulations (with AMReX finalize/init cycles)
"""

import numpy as np
import pytest

from impactx import ImpactX, distribution, elements


def run_minimal_simulation(sim, lattice_elements):
    """
    Run a minimal simulation with given lattice elements.

    Parameters
    ----------
    sim : ImpactX
        The simulation object (must be initialized with init_grids)
    lattice_elements : list
        List of beamline elements to add to the lattice
    """
    kin_energy_MeV = 250.0
    bunch_charge_C = 1.0e-9
    npart = 100

    ref = sim.beam.ref
    ref.set_charge_qe(1.0).set_mass_MeV(938.27208816).set_kin_energy_MeV(kin_energy_MeV)

    distr = distribution.Waterbag(
        lambdaX=1.0e-3,
        lambdaY=1.0e-3,
        lambdaT=1.0e-3,
        lambdaPx=1.0e-4,
        lambdaPy=1.0e-4,
        lambdaPt=1.0e-3,
    )
    sim.add_particles(bunch_charge_C, distr, npart)

    sim.lattice.extend(lattice_elements)
    sim.track_particles()


def create_soft_solenoid(name="sol"):
    """Create a SoftSolenoid element with minimal coefficients."""
    return elements.SoftSolenoid(
        name=name,
        ds=1.0,
        bscale=0.1,
        cos_coefficients=[0.5, 0.3, 0.1],
        sin_coefficients=[0.0, 0.0, 0.0],
        mapsteps=10,
        nslice=1,
    )


def create_soft_quadrupole(name="quad"):
    """Create a SoftQuadrupole element with minimal coefficients."""
    return elements.SoftQuadrupole(
        name=name,
        ds=0.5,
        gscale=1.0,
        cos_coefficients=[1.0, 0.5],
        sin_coefficients=[0.0, 0.0],
        mapsteps=10,
        nslice=1,
    )


def create_vector_potential(name="vp"):
    """Create an AppliedField element with a quadrupole potential."""
    return elements.AppliedField(
        name=name,
        ds=0.5,
        unit=0,
        dazdx="-x",
        dazdy="y",
        mapsteps=4,
        nslice=1,
    )


def create_sampled_field(name="sf"):
    """Create an AppliedField element with samples of a quadrupole field."""
    x = np.linspace(-0.1, 0.1, 5)
    X, Y, _ = np.meshgrid(x, x, np.arange(4), indexing="ij")
    return elements.AppliedField(
        name=name,
        ds=0.5,
        xmin=x[0],
        xmax=x[-1],
        ymin=x[0],
        ymax=x[-1],
        bx=Y,
        by=X,
        mapsteps=4,
        nslice=1,
    )


@pytest.mark.manages_amrex
def test_element_creation_before_amrex_init():
    """
    Test that elements with dynamic GPU data can be created before AMReX init.

    This verifies that host-side data storage works without AMReX being
    initialized, and that the element can be used once AMReX is started.
    """
    # Create element BEFORE AMReX/ImpactX is initialized
    sol = create_soft_solenoid("sol_pre_init")
    quad = create_soft_quadrupole("quad_pre_init")
    vp = create_vector_potential("vp_pre_init")
    sf = create_sampled_field("sf_pre_init")

    # Now initialize ImpactX (which initializes AMReX) and run simulation
    sim = ImpactX()
    sim.particle_shape = 2
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.init_grids()

    run_minimal_simulation(sim, [sol, quad, vp, sf])

    sim.finalize()


@pytest.mark.manages_amrex
def test_unused_element_cleanup():
    """
    Test that elements never added to lattice are cleaned up without error.

    This verifies that sim.finalize() handles elements that were created
    but never used in a simulation.
    """
    # Create elements before ImpactX init
    unused_sol = create_soft_solenoid("unused_sol")
    unused_quad = create_soft_quadrupole("unused_quad")
    unused_vp = create_vector_potential("unused_vp")
    unused_sf = create_sampled_field("unused_sf")

    sim = ImpactX()
    sim.particle_shape = 2
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.init_grids()

    # Create more elements after ImpactX init
    another_unused = create_soft_solenoid("another_unused")

    # Run simulation with DIFFERENT element, not the ones created above
    used_sol = create_soft_solenoid("used_sol")
    run_minimal_simulation(sim, [used_sol])

    # finalize() should NOT error even though unused_sol, unused_quad,
    # and another_unused were never added to lattice
    sim.finalize()

    # Keep references alive to ensure they weren't prematurely destroyed
    assert unused_sol is not None
    assert unused_quad is not None
    assert unused_vp is not None
    assert unused_sf is not None
    assert another_unused is not None


@pytest.mark.manages_amrex
def test_element_reuse_across_simulations():
    """
    Test that elements can be reused across multiple simulations.

    This verifies that release_gpu_data() preserves host data, allowing
    elements to be uploaded to GPU again in a subsequent simulation.
    """
    # Create element before first simulation
    reusable_sol = create_soft_solenoid("reusable_sol")
    reusable_vp = create_vector_potential("reusable_vp")
    reusable_sf = create_sampled_field("reusable_sf")

    # First simulation
    sim1 = ImpactX()
    sim1.particle_shape = 2
    sim1.space_charge = False
    sim1.diagnostics = False
    sim1.slice_step_diagnostics = False
    sim1.init_grids()

    run_minimal_simulation(sim1, [reusable_sol, reusable_vp, reusable_sf])

    sim1.finalize()

    # Second simulation - reuse the same element
    sim2 = ImpactX()
    sim2.particle_shape = 2
    sim2.space_charge = False
    sim2.diagnostics = False
    sim2.slice_step_diagnostics = False
    sim2.init_grids()

    # Use the SAME element again - its host data should still be valid
    run_minimal_simulation(sim2, [reusable_sol, reusable_vp, reusable_sf])

    sim2.finalize()


@pytest.mark.manages_amrex
@pytest.mark.parametrize(
    "cleanup",
    ["sim.finalize()", "del sim", "kept_view = sim.lattice\ndel sim"],
    ids=["finalize", "destructor", "kept_view"],
)
def test_python_side_element_data_is_released_before_amrex_shuts_down(cleanup):
    """An element's Python attributes may hold AMReX data, here a pinned ``MultiFab``.

    Shutting down releases the lattice's Python objects while AMReX is still up, so the
    buffer goes back to its arena and a subclass finalizer still sees AMReX initialized.
    Releasing them afterwards segfaults, hence the subprocess.
    """

    import subprocess
    import sys

    program = """
from impactx import ImpactX, elements
import amrex.space3d as amr

sim = ImpactX()
sim.particle_shape = 2
sim.diagnostics = False
sim.init_grids()

seen = []

class Holder(elements.Programmable):
    def __del__(self):
        seen.append(amr.initialized())

box = amr.Box([0, 0, 0], [3, 3, 3])
ba = amr.BoxArray(box)
dm = amr.DistributionMapping(ba)
holder = Holder()
holder.buffer = amr.MultiFab(ba, dm, 1, 0, amr.MFInfo().set_arena(amr.The_Pinned_Arena()))
sim.lattice.append(holder)
del holder, dm, ba, box

CLEANUP

assert seen == [True], seen
print("survived")
"""

    finished = subprocess.run(
        [sys.executable, "-c", program.replace("CLEANUP", cleanup)],
        capture_output=True,
        text=True,
        timeout=120,
    )

    assert finished.returncode == 0, finished.stdout + finished.stderr[-2000:]
    assert "survived" in finished.stdout


@pytest.mark.manages_amrex
def test_compiled_formulas_are_rebuilt_in_a_new_amrex_session():
    """A user-defined formula is compiled for one AMReX session.

    An element pushed outside the lattice is not finalized with it, yet must compile
    again in the next session. A stale compiled formula would keep the constant of the
    previous session and point into freed memory, hence the subprocess.
    """

    import subprocess
    import sys

    program = """
import amrex.space3d as amr
import impactx
import numpy as np
from impactx import ImpactX, elements

# as in conftest.py: MPI outlives both AMReX sessions
if impactx.Config.have_mpi:
    from mpi4py import MPI  # noqa


def session(g):
    sim = ImpactX()
    sim.particle_shape = 2
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.init_grids()
    # a constant of the formulas, resolved when they are compiled
    amr.ParmParse("").add("g", g)
    sim.beam.ref.set_species("proton").set_kin_energy_MeV(250.0)
    return sim


def push(sim, el):
    beam = sim.beam
    beam.clear_particles()
    x = np.linspace(-1.0e-3, 1.0e-3, 8)
    zero = np.zeros_like(x)
    beam.add_n_particles(x, -x, zero, zero, zero, zero, beam.ref.qm_ratio_SI, 1.0e-12)
    beam.ref.sedge = beam.ref.s
    el.push(beam)
    df = beam.to_df(local=True).reset_index(drop=True).sort_values("idcpu")
    return df["momentum_x"].to_numpy()


def quad():
    return elements.AppliedField(
        ds=0.5, dazdx="-g*x", dazdy="g*y", mapsteps=4
    )


vp = quad()

sim = session(1.0)
px_first = push(sim, vp)
sim.finalize()

sim = session(-1.0)
px_reused = push(sim, vp)
px_new = push(sim, quad())
sim.finalize()

assert not np.allclose(px_first, px_new), "the constant does not change the push"
assert np.array_equal(px_reused, px_new), (px_reused, px_new)
print("survived")
"""

    finished = subprocess.run(
        [sys.executable, "-c", program],
        capture_output=True,
        text=True,
        timeout=120,
    )

    assert finished.returncode == 0, finished.stdout + finished.stderr[-2000:]
    assert "survived" in finished.stdout
