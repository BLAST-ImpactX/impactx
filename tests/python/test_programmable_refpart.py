#!/usr/bin/env python3
#
# Copyright 2026 The ImpactX Community
#
# Authors: Axel Huebl
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

import pytest

from impactx import ImpactX, distribution, elements

DS = 1.0  # element length in m
NSLICE = 2


def _programmable():
    """An element that advances s, and a list of the s values its beam hook sees."""
    element = elements.Programmable(name="p1", ds=DS, nslice=NSLICE)
    s_in_beam_hook = []

    def ref_particle(refpart):
        refpart.s += DS / NSLICE

    def beam_particles(pti, refpart):
        s_in_beam_hook.append(refpart.s)
        refpart.s += 100.0  # must have no effect

    element.ref_particle = ref_particle
    element.beam_particles = beam_particles

    return element, s_in_beam_hook


@pytest.mark.parametrize("keep_variable", [False, True])
def test_programmable_advances_refpart_once_per_slice(keep_variable):
    """Only the ref_particle hook advances the reference particle, once per slice.

    The beam_particles hook is called for every tile. It sees the reference particle as
    advanced for the current slice, and cannot change it.

    pybind11 can pass an existing Python object to a hook instead of a copy, so the result
    must not depend on whether the script keeps a variable for the reference particle.
    """
    sim = ImpactX()
    sim.space_charge = False
    sim.slice_step_diagnostics = False
    sim.diagnostics = False
    sim.init_grids()

    ref = sim.beam.ref
    ref.set_species("electron").set_kin_energy_MeV(2.0e3)
    if not keep_variable:
        del ref

    distr = distribution.Waterbag(
        lambdaX=4.0e-5,
        lambdaY=4.0e-5,
        lambdaT=1.0e-3,
        lambdaPx=2.7e-5,
        lambdaPy=2.7e-5,
        lambdaPt=2.0e-3,
    )
    sim.add_particles(1.0e-9, distr, 1000)

    element, s_in_beam_hook = _programmable()
    sim.lattice.append(element)
    sim.track_particles()

    s = sim.beam.ref.s
    sim.finalize()

    assert s == DS
    assert set(s_in_beam_hook) == {DS / NSLICE, DS}


def test_programmable_advances_refpart_in_map_trace():
    """The ref_particle hook also advances the reference particle of a map trace."""
    sim = ImpactX()
    sim.space_charge = False
    sim.init_grids()

    ref = sim.beam.ref
    ref.set_species("electron").set_kin_energy_MeV(2.0e3)

    element, _ = _programmable()
    sim.lattice.append(element)
    s_trace = [entry["s"] for entry in sim.lattice.map_trace(ref)]
    s = ref.s
    sim.finalize()

    assert s_trace == [0.0, DS]
    assert s == 0.0  # a trace does not change the reference particle of the beam
