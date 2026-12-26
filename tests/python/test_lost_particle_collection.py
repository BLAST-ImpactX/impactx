#!/usr/bin/env python3
#
# Copyright 2022-2026 The ImpactX Community
#
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

"""Particles marked lost leave the beam, for every way to mark them lost.

Each case tracks a beam through a drift that cannot lose particles, then through an
operation that marks particles lost. The marking happens after the first collection of
lost particles, so it is collected only if the operation records that particles may have
been marked lost. Lost particles that are not collected stay in the beam, marked invalid.
"""

import numpy as np
import pytest

import amrex.space3d as amr
from impactx import ImpactX, ImpactXParIter, elements

KIN_ENERGY_MEV = 250.0
BUNCH_CHARGE_C = 1.0e-9
NPART = 1000
QM_EEV = 1.0 / 938.27208943e6  # proton charge/mass in e / eV

# AMReX marks a particle lost by clearing the sign bit of its idcpu
VALID_BIT = np.uint64(1) << np.uint64(63)


def _beam(pt_spread=0.0):
    """A reproducible beam, relative to the reference particle.

    The transverse momenta are zero, so x and y stay constant in a drift.

    :param pt_spread: standard deviation of pt; zero keeps t constant in a drift
    """
    rng = np.random.default_rng(seed=42)

    x = rng.normal(0.0, 1.0e-3, NPART)
    y = rng.normal(0.0, 1.0e-3, NPART)
    t = rng.normal(0.0, 1.0e-3, NPART)
    px = np.zeros(NPART)
    py = np.zeros(NPART)
    pt = rng.normal(0.0, pt_spread, NPART)

    return x, y, t, px, py, pt


def _mark_lost_x_positive(pti):
    """Mark the particles with x > 0 on a tile lost."""
    soa = pti.soa().to_xp()
    x = soa.real["position_x"]
    idcpu = soa.idcpu
    idcpu[x > 0.0] &= ~VALID_BIT


def _mark_lost_x_positive_all(pc):
    """Mark the particles with x > 0 lost, on all tiles of a particle container."""
    for lvl in range(pc.finest_level + 1):
        for pti in ImpactXParIter(pc, level=lvl):
            _mark_lost_x_positive(pti)


def _programmable_particles():
    """A Programmable element whose particle push marks particles lost."""
    pge = elements.Programmable(name="mark")
    pge.beam_particles = lambda pti, refpart: _mark_lost_x_positive(pti)
    pge.ref_particle = lambda refpart: None
    return pge


def _programmable_container():
    """A Programmable element whose particle-container push marks particles lost."""
    pge = elements.Programmable(name="mark")
    pge.push = lambda pc, step, period: _mark_lost_x_positive_all(pc)
    return pge


def _drift_then(element):
    """A lattice of a drift that cannot lose particles, followed by element."""
    return [elements.Drift(name="d1", ds=1.0, nslice=2), element]


@pytest.mark.parametrize(
    "case",
    [
        "aperture",
        "pipe_aperture",
        "programmable_particles",
        "programmable_container",
        "hook",
        "absorbing",
        "shortrf",
    ],
)
def test_lost_particle_collection(case):
    sim = ImpactX()

    sim.particle_shape = 2
    sim.space_charge = False
    sim.slice_step_diagnostics = False
    sim.diagnostics = False
    sim.init_grids()

    ref = sim.beam.ref
    ref.set_species("proton").set_kin_energy_MeV(KIN_ENERGY_MEV)

    x, y, t, px, py, pt = _beam(pt_spread=1.0e-3 if case == "absorbing" else 0.0)
    if case == "shortrf":
        # some particles have only 30% of the kinetic energy of the reference particle
        pt[:3] = 0.7 * (ref.gamma - 1.0) / ref.beta_gamma
    if amr.ParallelDescriptor.IOProcessor():
        sim.beam.add_n_particles(
            x, y, t, px, py, pt, QM_EEV, bunch_charge=BUNCH_CHARGE_C
        )

    ax, ay = 1.0e-3, 1.5e-3  # half-apertures in m

    if case == "aperture":
        # its push marks particles lost
        sim.lattice.extend(
            _drift_then(
                elements.Aperture(
                    name="mark", aperture_x=ax, aperture_y=ay, shape="elliptical"
                )
            )
        )
        survive = (x / ax) ** 2 + (y / ay) ** 2 <= 1.0
    elif case == "pipe_aperture":
        # a drift, which can lose particles only through an aperture that is set
        sim.lattice.extend(
            _drift_then(
                elements.Drift(name="mark", ds=1.0, aperture_x=ax, aperture_y=ay)
            )
        )
        survive = (x / ax) ** 2 + (y / ay) ** 2 <= 1.0
    elif case == "programmable_particles":
        sim.lattice.extend(_drift_then(_programmable_particles()))
        survive = x <= 0.0
    elif case == "programmable_container":
        sim.lattice.extend(_drift_then(_programmable_container()))
        survive = x <= 0.0
    elif case == "hook":

        def mark_lost(sim):
            if sim.tracking_element.name == "d2":
                _mark_lost_x_positive_all(sim.beam)

        sim.hook["before_element"] = mark_lost
        sim.lattice.extend(_drift_then(elements.Drift(name="d2", ds=1.0)))
        survive = x <= 0.0
    elif case == "absorbing":
        # t changes in the drifts; at the end of each slice, the boundary marks the
        # particles outside the bucket lost
        sim.lattice.extend(_drift_then(elements.Drift(name="d2", ds=2.0, nslice=4)))
        slice_ends = np.array([0.5, 1.0, 1.5, 2.0, 2.5, 3.0])  # in m
        t_at = t[:, np.newaxis] + slice_ends / ref.beta_gamma**2 * pt[:, np.newaxis]

        # none outside after the first slice, which is collected in any case
        half = 1.0001 * np.max(np.abs(t_at[:, 0]))
        sim.beam.set_bucket_length(2.0 * half * ref.beta)
        sim.particle_bc = "absorbing"

        survive = np.all(np.abs(t_at) < half, axis=1)
    elif case == "shortrf":
        # takes 40% of the kinetic energy of the reference particle from every particle
        V = -0.4 * (ref.gamma - 1.0)
        sim.lattice.extend(_drift_then(elements.ShortRF(V=V, freq=1.0e3, phase=0.0)))
        survive = pt == 0.0
    else:
        raise ValueError(f"unknown case: {case}")

    sim.track_particles()

    num_valid = sim.beam.total_number_of_particles(only_valid=True)
    num_all = sim.beam.total_number_of_particles(only_valid=False)

    sim.finalize()

    # the case loses some particles, but not all
    assert 0 < np.count_nonzero(survive) < NPART
    # the particles marked lost left the beam
    assert num_all == num_valid
    assert num_valid == np.count_nonzero(survive)


def test_shortrf_stops_reference_particle():
    """Tracking stops with an error if the reference particle is decelerated to rest."""
    sim = ImpactX()
    sim.space_charge = False
    sim.diagnostics = False
    sim.init_grids()
    ref = sim.beam.ref
    ref.set_species("proton").set_kin_energy_MeV(KIN_ENERGY_MEV)
    if amr.ParallelDescriptor.IOProcessor():
        sim.beam.add_n_particles(*_beam(), QM_EEV, bunch_charge=BUNCH_CHARGE_C)
    V = -1.1 * (ref.gamma - 1.0)
    sim.lattice.append(elements.ShortRF(V=V, freq=1.0e3, phase=0.0))
    with pytest.raises(RuntimeError, match="reference particle is decelerated to rest"):
        sim.track_particles()
    sim.finalize()


if __name__ == "__main__":
    for case in [
        "aperture",
        "pipe_aperture",
        "programmable_particles",
        "programmable_container",
        "hook",
        "absorbing",
        "shortrf",
    ]:
        test_lost_particle_collection(case)
