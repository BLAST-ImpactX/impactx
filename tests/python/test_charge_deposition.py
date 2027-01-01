#!/usr/bin/env python3
#
# Copyright 2022-2026 The ImpactX Community
#
# Authors: Axel Huebl
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

import math

import matplotlib.pyplot as plt
import numpy as np
from conftest import basepath

from impactx import Config, ImpactX, amr, flatten_charge_to_2D


def test_charge_deposition(save_png=True):
    """
    Deposit charge and access/plot it
    """
    sim = ImpactX()

    sim.n_cell = [16, 24, 32]
    sim.particle_shape = 2  # B-spline order
    sim.load_inputs_file(basepath + "/examples/fodo/input_fodo.in")
    sim.slice_step_diagnostics = False

    # Future:
    # sim.domain = amr.RealBox([1., 2., 3.], [4., 5., 6.])
    print(f"sim.n_cell={sim.n_cell}")

    sim.init_grids()
    assert sim.n_cell == [16, 24, 32]
    print(f"sim.domain={sim.domain}")

    sim.init_beam_distribution_from_inputs()
    sim.init_lattice_elements_from_inputs()

    sim.track_particles()

    sim.deposit_charge()

    rho = sim.rho(lev=0)
    rs = rho.sum_unique(comp=0, local=False)

    gm = sim.Geom(lev=0)
    dr = gm.data().CellSize()
    dV = np.prod(dr)

    beam_charge = dV * rs  # in C
    if Config.precision == "SINGLE":
        assert math.isclose(beam_charge, -1.0e-9, rel_tol=1e-6)
    else:
        assert math.isclose(beam_charge, -1.0e-9, rel_tol=1e-8)

    half_z = sim.n_cell[2] // 2  # order: x,y,z

    # plot data slices
    f = plt.figure()
    ax = f.gca()
    ng = rho.n_grow_vect
    for mfi in rho:
        bx = mfi.validbox()
        rbx = amr.RealBox(bx, dr, gm.ProbLo())

        arr_np = rho.array(mfi).to_numpy(copy=True)  # indices x, y, z, comp

        # shift box to zero-based local mfi index space
        half_z_local = half_z - bx.lo_vect[2]
        bx.shift(bx.lo_vect * -1)
        # check if the current tile contains the half-z plane
        if half_z_local < 0 or half_z_local > arr_np.shape[2]:
            continue

        comp = 0
        mu = 1.0e6  # m->mu
        im = ax.imshow(
            # arr_np[..., half_z, comp] * dV,  # including guard
            arr_np[ng[0] : -ng[0], ng[1] : -ng[1], half_z_local, comp]
            * dV,  # w/o guard
            origin="lower",
            aspect="auto",
            extent=[rbx.lo(1) * mu, rbx.hi(1) * mu, rbx.lo(0) * mu, rbx.hi(0) * mu],
        )
        cb = f.colorbar(im)
        cb.set_label(r"charge density  [C/m$^3$]")
        ax.set_xlabel(r"$x$  [$\mu$m]")
        ax.set_ylabel(r"$y$  [$\mu$m]")
        if save_png:
            plt.savefig("charge_deposition.png")
        else:
            plt.show()

    # finalize simulation
    sim.finalize()


def test_flatten_charge_to_2D():
    """
    Integrate the charge density along z
    """
    sim = ImpactX()

    sim.n_cell = [16, 24, 32]
    sim.particle_shape = 2  # B-spline order
    sim.load_inputs_file(basepath + "/examples/fodo/input_fodo.in")
    sim.slice_step_diagnostics = False

    sim.init_grids()
    sim.init_beam_distribution_from_inputs()
    sim.init_lattice_elements_from_inputs()
    sim.track_particles()
    sim.deposit_charge()

    rho_3d = sim.rho(lev=0).sum_unique(comp=0, local=False)
    rho_2d = flatten_charge_to_2D(sim)
    assert list(rho_2d) == [0]
    values = [mf.sum_unique(comp=0, local=False) for mf in rho_2d[0]]
    print(f"3D sum: {rho_3d}, 2D sums: {values}")
    assert np.allclose(values, rho_3d, rtol=1e-5, atol=0.0)

    del rho_2d
    sim.finalize()


# implement a direct script run mode, so we can run this directly too,
# with interactive matplotlib windows, w/o pytest
if __name__ == "__main__":
    amr.initialize([])

    test_charge_deposition(save_png=False)

    if amr.initialized():
        amr.finalize()
