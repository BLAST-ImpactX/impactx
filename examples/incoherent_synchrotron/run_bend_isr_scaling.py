#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

from scipy import constants

from impactx import ImpactX, distribution, elements

sim = ImpactX()

# set numerical parameters and IO control
sim.space_charge = False
sim.isr = True
sim.isr_order = 1
sim.slice_step_diagnostics = True

# domain decomposition & space charge mesh
sim.init_grids()

# load a cold beam with charge -2 e and mass 3 m_e,
# at the same gamma as a 100 GeV electron beam
electron_kin_energy_MeV = 100.0e3  # reference energy
bunch_charge_C = 1.0e-12  # used with space charge
npart = 100000  # number of macro particles

# electron rest energy for scaling tests
electron_rest_energy_MeV = constants.physical_constants[
    "electron mass energy equivalent in MeV"
][0]

# mass and charge scaling
charge_scale = 2.0
mass_scale = 3.0

charge_qe = charge_scale * -1
mass_MeV = mass_scale * electron_rest_energy_MeV
kin_energy_MeV = (
    mass_scale * electron_kin_energy_MeV
)  # we scale energy to keep gamma fixed

#   reference particle
ref = sim.beam.ref
ref.set_charge_qe(charge_qe).set_mass_MeV(mass_MeV).set_kin_energy_MeV(kin_energy_MeV)

#   particle bunch
distr = distribution.Gaussian(
    lambdaX=1.0e-4,
    lambdaY=1.0e-4,
    lambdaT=1.0e-4,
    lambdaPx=0.0,
    lambdaPy=0.0,
    lambdaPt=0.0,
    muxpx=0.0,
    muypy=0.0,
    mutpt=0.0,
)
sim.add_particles(bunch_charge_C, distr, npart)

# add beam diagnostics
monitor = elements.BeamMonitor("monitor", backend="h5")

# design the accelerator lattice
ns = 6  # number of slices per ds in the element

bend = elements.ExactSbend(
    name="sbend_exact", ds=0.1, phi=0.5729577951308232, nslice=ns
)

lattice_line = [monitor, bend, monitor]

# define the lattice
sim.lattice.extend(lattice_line)

# run simulation
sim.track_particles()

# clean shutdown
sim.finalize()
