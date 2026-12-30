#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

import pytest
from scipy import constants

from impactx import Config, RefPart

r_e = constants.physical_constants["classical electron radius"][0]
m_e_MeV = constants.physical_constants["electron mass energy equivalent in MeV"][0]
m_p_MeV = constants.physical_constants["proton mass energy equivalent in MeV"][0]

# CODATA editions of SciPy and ABLASTR may differ at the 1e-9 level
# (abs=0.0 below: the default absolute tolerance of 1e-12 is larger than the radii)
rel = 1.0e-5 if Config.precision == "SINGLE" else 1.0e-8


@pytest.mark.parametrize(
    "species, r_c",
    [
        ("electron", r_e),
        ("positron", r_e),
        ("proton", r_e * m_e_MeV / m_p_MeV),
    ],
)
def test_radius_classical_species(species, r_c):
    """Classical radius of named species"""
    ref = RefPart()
    ref.set_species(species)

    assert ref.radius_classical_m == pytest.approx(r_c, rel=rel, abs=0.0)


def test_radius_classical_scaling():
    """Classical radius scales as q^2 / m"""
    ref = RefPart()
    ref.set_charge_qe(-2.0).set_mass_MeV(3.0 * m_e_MeV)

    assert ref.radius_classical_m == pytest.approx(r_e * 2.0**2 / 3.0, rel=rel, abs=0.0)
