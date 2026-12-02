#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Axel Huebl
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

"""
Tests for ``unroll_impactx_lattice`` of the optional ``synmadx`` MAD-X parser.
"""

import pytest

import impactx
from impactx import elements

synmadx = pytest.importorskip("impactx.synmadx")


def test_unroll_keeps_unnamed_elements_unnamed():
    """An element without a name is recreated without a name, not named "None"."""
    lattice = [
        elements.Drift(ds=1.0),
        elements.Quad(ds=0.5, k=1.0, name="q1"),
        elements.Sbend(ds=0.5, rc=10.0),
        elements.DipEdge(psi=0.1, rc=10.0, g=0.0, K2=0.0),
    ]

    source = synmadx.unroll_impactx_lattice(lattice)
    rebuilt = eval(source, {"impactx": impactx})

    assert [type(e).__name__ for e in rebuilt] == [type(e).__name__ for e in lattice]
    assert [e.name for e in rebuilt] == [None, "q1", None, None]
    assert [e.has_name for e in rebuilt] == [False, True, False, False]


def test_kick_element_string_arguments():
    """The unit argument of the Kicker element needs to be quoted.
    The default name value is None and should be retained as none.
    The default value of unit is the string dimensionless. """

    lattice = [elements.Kicker(xkick=0.01, ykick=-0.01)]
    source = synmadx.unroll_impactx_lattice(lattice)

    rebuilt = eval(source, {"impactx": impactx})

    for e in rebuilt:
        if e.to_dict()["type"] == "Kicker":
            assert not e.has_name
            assert e.to_dict()["name"] is None
            assert e.to_dict()["unit"] == "dimensionless"

def test_beammonitor_element():
    """Test BeamMonitor elements now supported."""

    lattice = [
        elements.BeamMonitor(
            "monitor", backend="bp5", encoding="v", period_sample_intervals=10000
        )
    ]

    source = synmadx.unroll_impactx_lattice(lattice)
    rebuilt = eval(source, {"impactx": impactx})

    gotit = None
    for e in rebuilt:
        if e.to_dict()["type"] == "BeamMonitor":
            gotit = e
    assert gotit
    assert gotit.to_dict()["name"] == "monitor"
    assert gotit.to_dict()["encoding"] == "v"
    assert gotit.to_dict()["backend"] == "bp5"


rbend_fixture = """
rb: rbend, l=1.0, angle=0.1, k1=0.01, k1s=0.001;
machine: sequence, l=1.0;
rb, at=0.5;
endsequence;
beam, particle=proton, pc=0.7;
"""

tilted_rbend_fixture = """
rb: rbend, l=1.0, angle=0.1, k1=0.01, k1s=0.001, tilt=pi/4;
machine: sequence, l=1.0;
rb, at=0.5;
endsequence;
beam, particle=proton, pc=0.7;
"""

sbend_fixture = """
sb: sbend, l=1.0, angle=0.1, k1=0.01, k1s=1/32, k2=0.2;
machine: sequence, l=1.0;
sb, at=0.5;
endsequence;
beam, particle=proton, pc=0.7;
"""

tilted_sbend_fixture = """
sb: sbend, l=1.0, angle=0.1, k1=0.01, k1s=1/32, k2=0.2, tilt=pi/4;
machine: sequence, l=1.0;
sb, at=0.5;
endsequence;
beam, particle=proton, pc=0.7;
"""


def test_rbend_dipedge():
    """Test that the dipedges on RBEND elements have the correct location."""

    reader = impactx.synmadx.MadX_reader()
    reader.parse(rbend_fixture)
    synlattice = reader.get_lattice("machine")

    ixlattice = impactx.synmadx.syn2_to_impactx(synlattice)

    dipedges = []
    for elem in ixlattice:
        if elem.to_dict()["type"] == "DipEdge":
            dipedges.append(elem)
    assert len(dipedges) == 2
    assert dipedges[0].to_dict()["location"] == "entry"
    assert dipedges[1].to_dict()["location"] == "exit"


def test_sbend_linear_k1s():
    """Test that the k1s attribute comes out in linear order."""

    reader = impactx.synmadx.MadX_reader()
    reader.parse(sbend_fixture)
    synlattice = reader.get_lattice("machine")

    ixlattice = synmadx.syn2_to_impactx(synlattice, order=synmadx.Order.linear)

    got_sbend = None
    for elem in ixlattice:
        if elem.to_dict()["type"] == "ExactCFbend":
            got_sbend = elem
            break

    # I should have found the ExactCFbend
    assert got_sbend
    assert hasattr(got_sbend, "k_skew")
    k_skew = got_sbend.k_skew
    # linear order should truncate sextupole component
    assert len(k_skew) == 2
    assert k_skew[1] == 1 / 32


def test_tilted_linear_rbend():
    """Test that a tilted rbend in linear made has a rotated impactx element"""

    reader = impactx.synmadx.MadX_reader()
    reader.parse(tilted_rbend_fixture)
    synlattice = reader.get_lattice("machine")

    ixlattice = impactx.synmadx.syn2_to_impactx(
        synlattice, order=impactx.synmadx.Order.linear
    )

    got_rbend = None
    for elem in ixlattice:
        if elem.to_dict()["type"] == "ExactCFbend":
            got_rbend = elem
            break

    # I should have found the ExactCFbend
    assert got_rbend
    # The k_normal and k_skew elements should be length 2
    assert len(got_rbend.to_dict()["k_normal"]) == 2
    assert len(got_rbend.to_dict()["k_skew"]) == 2

    # It should have a correct rotation specified
    assert got_rbend.to_dict()["rotation"] == pytest.approx(45.0)


def test_tilted_linear_sbend():
    """Test that a tilted sbend in linear made has a rotated impactx element"""

    reader = impactx.synmadx.MadX_reader()
    reader.parse(tilted_sbend_fixture)
    synlattice = reader.get_lattice("machine")

    ixlattice = impactx.synmadx.syn2_to_impactx(
        synlattice, order=impactx.synmadx.Order.linear
    )

    got_sbend = None
    for elem in ixlattice:
        if elem.to_dict()["type"] == "ExactCFbend":
            got_sbend = elem
            break

    # I should have found the ExactCFbend
    assert got_sbend
    # The k_normal and k_skew elements should be length 2
    assert len(got_sbend.to_dict()["k_normal"]) == 2
    assert len(got_sbend.to_dict()["k_skew"]) == 2

    # It should have a correct rotation specified
    assert got_sbend.to_dict()["rotation"] == pytest.approx(45.0)


if __name__ == "__main__":
    test_tilted_linear_rbend()
