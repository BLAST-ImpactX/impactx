#!/usr/bin/env python3
#
# Copyright 2022-2026 The ImpactX Community
#
# Authors: Axel Huebl
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

import numpy as np
import pytest

from impactx import Config, ImpactX, Map3x6, Vector3, elements

SPIN_COLS = ["spin_x", "spin_y", "spin_z"]


def rotate(spin, rotation_vector):
    """Exact rotation of spins (N, 3) by |rotation_vector| about its direction."""
    angle = np.linalg.norm(rotation_vector)
    axis = rotation_vector / angle
    parallel = np.outer(spin @ axis, axis)
    return (
        parallel
        + np.cos(angle) * (spin - parallel)
        + np.sin(angle) * np.cross(axis, spin)
    )


@pytest.mark.parametrize(
    "rotation_vector",
    [(0.011, 0.006, -0.009), (-0.02, 0.03, 0.01), (0.0006, 0.0005, 0.0007)],
)
def test_many_small_rotations(rotation_vector):
    """Many small rotations add up to one large rotation and keep the spin length."""
    num_rotations = 10_000
    # The round-off of the length adds up like a random walk, sqrt(num_rotations) * eps. A
    # rotation that always changes the length in the same direction exceeds these tolerances.
    length_atol = 2.0e-5 if Config.precision == "SINGLE" else 4.0e-14
    # also from the round-off of the rotation vector, times the angle of all rotations
    spin_atol = 1.0e-4 if Config.precision == "SINGLE" else 1.0e-13

    sim = ImpactX()
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.spin = True
    sim.init_grids()

    beam = sim.beam
    beam.ref.set_species("electron").set_kin_energy_MeV(1.0e3)

    # spins of unit length in random directions
    rng = np.random.default_rng(seed=1)
    npart = 200
    spin = rng.normal(size=(npart, 3))
    spin /= np.linalg.norm(spin, axis=1)[:, None]
    zeros = np.zeros(npart)
    beam.add_n_particles(
        zeros,
        zeros,
        zeros,
        zeros,
        zeros,
        zeros,
        1.0 / 0.510998950e6,
        1.0e-9,
        sx=spin[:, 0],
        sy=spin[:, 1],
        sz=spin[:, 2],
    )
    initial = beam.to_df()[SPIN_COLS].to_numpy(dtype=np.float64)

    v = Vector3()
    for i, value in enumerate(rotation_vector):
        v[i + 1] = value
    spin_map = elements.SpinMap(v=v, A=Map3x6())
    for _ in range(num_rotations):
        spin_map.push(beam)

    final = beam.to_df()[SPIN_COLS].to_numpy(dtype=np.float64)
    sim.finalize()

    length_error = np.linalg.norm(final, axis=1) - np.linalg.norm(initial, axis=1)
    expected = rotate(initial, num_rotations * np.array(rotation_vector))
    print(
        f"max error: length={np.abs(length_error).max():.2e} "
        f"spin={np.abs(final - expected).max():.2e}"
    )
    np.testing.assert_allclose(length_error, 0.0, atol=length_atol)
    np.testing.assert_allclose(final, expected, rtol=0, atol=spin_atol)
