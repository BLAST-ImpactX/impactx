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

import gc
import weakref

import pytest

from impactx import ImpactX, RefPart, distribution, elements, push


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

    # Now initialize ImpactX (which initializes AMReX) and run simulation
    sim = ImpactX()
    sim.particle_shape = 2
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.init_grids()

    run_minimal_simulation(sim, [sol, quad])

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

    # First simulation
    sim1 = ImpactX()
    sim1.particle_shape = 2
    sim1.space_charge = False
    sim1.diagnostics = False
    sim1.slice_step_diagnostics = False
    sim1.init_grids()

    run_minimal_simulation(sim1, [reusable_sol])

    sim1.finalize()

    # Second simulation - reuse the same element
    sim2 = ImpactX()
    sim2.particle_shape = 2
    sim2.space_charge = False
    sim2.diagnostics = False
    sim2.slice_step_diagnostics = False
    sim2.init_grids()

    # Use the SAME element again - its host data should still be valid
    run_minimal_simulation(sim2, [reusable_sol])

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


@pytest.mark.parametrize("hook", ["push", "beam_particles", "ref_particle"])
def test_programmable_with_a_hook_that_refers_to_it_is_collected(hook):
    """A hook often refers back to its element, which must not leak the element."""

    def create():
        element = elements.Programmable(name="cycle")
        setattr(element, hook, lambda *args: element.name)
        return weakref.ref(element)

    element = create()
    gc.collect()
    assert element() is None


def test_programmable_keeps_its_hooks_while_it_is_in_a_lattice():
    """The garbage collector must not break up an element that the lattice still holds."""
    lattice = elements.KnownElementsList()

    def fill():
        element = elements.Programmable(name="cycle")
        element.push = lambda *args: element.name
        lattice.append(element)

    fill()
    gc.collect()
    assert lattice[0].push() == "cycle"


def test_python_mixin_classes():
    """Users can combine an element with their own Python classes."""

    class Tagged:
        tag = "none"

        def describe(self):
            return f"{self.name}: {self.tag}"

    class TaggedQuad(Tagged, elements.Quad):
        def __init__(self, tag, **kwargs):
            super().__init__(**kwargs)
            self.tag = tag

    lattice = elements.KnownElementsList(
        [TaggedQuad("focus", name="q1", ds=0.1, k=2.0)]
    )
    gc.collect()
    assert type(lattice[0]) is TaggedQuad
    assert lattice[0].describe() == "q1: focus"
    assert isinstance(lattice[0], elements.mixin.Thick)


def test_programmable_hook_modifies_the_reference_particle():
    """Hooks receive the reference particle of the beam and not a copy of it."""
    element = elements.Programmable()

    def advance(refpart):
        refpart.s += 0.5

    element.ref_particle = advance
    ref = RefPart()
    push(ref, element)
    push(ref, element)
    assert ref.s == 1.0


@pytest.mark.parametrize("hook", ["push", "beam_particles", "ref_particle"])
def test_programmable_hook_can_be_removed(hook):
    element = elements.Programmable()
    assert getattr(element, hook) is None
    setattr(element, hook, print)
    assert getattr(element, hook) is print
    setattr(element, hook, None)
    assert getattr(element, hook) is None
