#!/usr/bin/env python3
#
# Copyright 2022-2026 The ImpactX Community
#
# Authors: Axel Huebl
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-
"""
Particles lost in an aperture before the space-charge kick of a slice must not
deposit charge.

With the default Strang split, the first half of an element slice can mark
particles as lost. They stay in the particle container until the end of the
slice, so the charge density of the space-charge kick in the middle of the slice
must only include the particles that are still in the beam.
"""

import math

import numpy as np
import pytest

from impactx import Config, ImpactX, distribution, elements

BUNCH_CHARGE_C = 1.0e-9
NPART = 10000


@pytest.mark.parametrize("max_grid_size", [64, 16])
def test_lost_particles_do_not_deposit(max_grid_size):
    """rho of the space-charge kick only includes the particles in the beam.

    :param max_grid_size: 64 gives a single box, 16 gives several boxes
    """
    sim = ImpactX()

    sim.n_cell = [32, 32, 32]
    sim.max_grid_size_x = [max_grid_size]
    sim.max_grid_size_y = [max_grid_size]
    sim.max_grid_size_z = [max_grid_size]
    sim.particle_shape = 2
    sim.space_charge = "3D"
    sim.poisson_solver = "fft"
    sim.prob_relative = [1.1]
    sim.slice_step_diagnostics = False
    sim.tiny_profiler = False
    sim.init_grids()

    ref = sim.beam.ref
    ref.set_species("proton").set_kin_energy_MeV(2.0e3)

    # a beam without momentum spread: no particle crosses the aperture
    # during the short slice, only those outside of it from the start are lost
    distr = distribution.Waterbag(
        lambdaX=1.0e-3,
        lambdaY=1.0e-3,
        lambdaT=1.0e-3,
        lambdaPx=0.0,
        lambdaPy=0.0,
        lambdaPt=0.0,
    )
    sim.add_particles(BUNCH_CHARGE_C, distr, NPART)

    # one slice: the aperture is checked in the first half of the slice,
    # before the space-charge kick
    sim.lattice.append(
        elements.Drift(
            name="d1", ds=1.0e-4, nslice=1, aperture_x=1.0e-3, aperture_y=1.0e-3
        )
    )

    try:
        sim.track_particles()
    except Exception as e:
        if "fft" in str(e).lower():
            sim.finalize()
            pytest.skip("ImpactX built without FFT support")
        raise

    num_kept = sim.beam.total_number_of_particles()
    assert 0 < num_kept < NPART, "the aperture must remove some, but not all, particles"

    # charge on the grid of the space-charge kick
    rho_sum = sim.rho(lev=0).sum_unique(comp=0, local=False)
    dV = float(np.prod(sim.Geom(lev=0).data().CellSize()))
    q_on_grid = abs(dV * rho_sum)

    q_kept = BUNCH_CHARGE_C * num_kept / NPART
    rel_tol = 1e-4 if Config.precision == "SINGLE" else 1e-6
    assert math.isclose(q_on_grid, q_kept, rel_tol=rel_tol), (
        f"charge on the grid {q_on_grid:.6e} C does not match the charge of the "
        f"{num_kept} particles in the beam, {q_kept:.6e} C "
        f"(all {NPART} particles: {BUNCH_CHARGE_C:.6e} C)"
    )

    sim.finalize()


if __name__ == "__main__":
    test_lost_particles_do_not_deposit(64)
    test_lost_particles_do_not_deposit(16)
