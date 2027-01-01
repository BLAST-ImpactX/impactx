#!/usr/bin/env python3
#
# Copyright 2026 The ImpactX Community
#
# Authors: Axel Huebl
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

import os
import subprocess
import sys

import pytest

PROGRAM = """
import numpy as np

from impactx import ImpactX, Map3x6, Vector3, elements

sim = ImpactX()
sim.space_charge = False
sim.diagnostics = False
sim.spin = True
sim.init_grids()

beam = sim.beam
beam.ref.set_species("electron").set_kin_energy_MeV(1.0e3)
# every other particle is on the axis, also within one SIMD vector
x = np.tile([0.0, 1.0e-3], 8)
zero = np.zeros_like(x)
beam.add_n_particles(
    x, zero, zero, zero, zero, zero, beam.ref.qm_ratio_SI, 1.0e-12,
    sx=zero + 0.6, sy=zero, sz=zero + 0.8,
)
elements.ELEMENT.push(beam)

df = beam.to_df(local=True)
on_axis = (df["position_x"] == 0.0).to_numpy()
spin = df[["spin_x", "spin_y", "spin_z"]].to_numpy()
initial = np.array([0.6, 0.0, 0.8], dtype=spin.dtype)
assert on_axis.sum() == 8
np.testing.assert_array_equal(spin[on_axis], np.tile(initial, (8, 1)))
rotated = np.abs(spin[~on_axis] - initial).max(axis=1) > 1.0e-5
assert rotated.all() == ROTATES and rotated.any() == ROTATES, spin

sim.finalize()
print("survived")
"""


@pytest.mark.manages_amrex
@pytest.mark.parametrize(
    ("element", "rotates"),
    [
        ("SpinMap(v=Vector3(), A=Map3x6())", False),
        ("Quad(ds=0.1, k=1.0)", True),
    ],
    ids=["SpinMap", "Quad"],
)
def test_zero_rotation(element, rotates):
    """A rotation by zero keeps the spin and is not an invalid floating point operation.

    There is no rotation, e.g., for particles on the axis of a quadrupole. Trapping invalid
    operations aborts the process, hence the subprocess.
    """
    program = PROGRAM.replace("ELEMENT", element).replace("ROTATES", str(rotates))
    finished = subprocess.run(
        [sys.executable, "-c", program],
        capture_output=True,
        text=True,
        timeout=120,
        env={**os.environ, "AMREX_DEFAULT_INIT": "amrex.fpe_trap_invalid=1"},
    )

    assert finished.returncode == 0, finished.stdout + finished.stderr[-2000:]
    assert "survived" in finished.stdout
