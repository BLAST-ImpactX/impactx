#!/usr/bin/env python3
#
# Copyright 2022-2026 The ImpactX Community
#
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

"""``sim.finalize()`` only shuts down AMReX if ImpactX started it and nobody uses it."""

import pytest

import amrex.space3d as amr
from impactx import Config, ImpactX, distribution, elements

DS = 0.5  # m


def create_sim():
    """A small simulation that is ready to track."""
    sim = ImpactX()
    sim.particle_shape = 2
    sim.n_cell = [8, 8, 8]
    sim.slice_step_diagnostics = False
    sim.diagnostics = False
    sim.init_grids()

    sim.beam.ref.set_species("electron").set_kin_energy_MeV(100.0)
    sim.add_particles(
        1.0e-9,
        distribution.Waterbag(
            lambdaX=1.0e-4,
            lambdaY=1.0e-4,
            lambdaT=1.0e-3,
            lambdaPx=1.0e-5,
            lambdaPy=1.0e-5,
            lambdaPt=1.0e-3,
        ),
        16,
    )
    sim.lattice.append(elements.Drift(ds=DS))
    return sim


def assert_tracks(sim):
    """Tracking uses the particles, the mesh and the MPI communicator of AMReX."""
    sim.track_particles()
    assert sim.beam.ref.s == pytest.approx(DS)
    assert sim.beam.total_number_of_particles() == 16


def test_amrex_of_the_caller_stays_initialized():
    # AMReX is initialized in conftest.py
    assert amr.initialized()

    for _ in range(2):
        sim = create_sim()
        assert_tracks(sim)
        sim.finalize()
        assert amr.initialized()

    # the destructor finalizes, too
    sim = create_sim()
    del sim
    assert amr.initialized()


@pytest.mark.manages_amrex
def test_amrex_of_impactx_is_finalized():
    assert not amr.initialized()

    for _ in range(2):
        sim = create_sim()
        assert_tracks(sim)
        sim.finalize()
        assert not amr.initialized()

        # finalizing again is harmless
        sim.finalize()


@pytest.mark.manages_amrex
@pytest.mark.parametrize("first_to_finalize", [0, 1])
def test_amrex_of_impactx_is_finalized_with_the_last_simulation(first_to_finalize):
    """Regardless of which simulation initialized AMReX."""
    sims = [create_sim(), create_sim()]

    sims.pop(first_to_finalize).finalize()
    assert amr.initialized()

    (remaining,) = sims
    assert_tracks(remaining)

    # initializing the grids again does not count as another simulation
    remaining.init_grids()
    remaining.finalize()
    assert not amr.initialized()


@pytest.mark.manages_amrex
def test_amrex_reinitialized_by_the_caller_stays_initialized():
    """AMReX is not ours anymore once the caller finalized and initialized it again."""
    sim = ImpactX()
    sim.n_cell = [8, 8, 8]
    sim.space_charge = "3D"
    with pytest.raises(RuntimeError, match="particle_shape is not set"):
        sim.init_grids()  # fails after it initialized AMReX
    del sim
    assert amr.initialized()
    amr.finalize()

    amr.initialize([f"particles.do_tiling={0 if Config.have_gpu else 1}"])
    sim = create_sim()
    sim.finalize()
    assert amr.initialized()
    amr.finalize()
