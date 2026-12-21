#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

from impactx import ImpactX, distribution, elements

sim = ImpactX()

# set numerical parameters and IO control
sim.space_charge = False
sim.isr = True
sim.isr_order = 4
sim.isr_on_ref_part = False
sim.slice_step_diagnostics = True

# domain decomposition & space charge mesh
sim.init_grids()

# load a 2 GeV electron beam with an initial
# unnormalized rms emittance of 2 nm
kin_energy_MeV = 919.287112291310016  # reference energy (corresponding gamma = 1800)
bunch_charge_C = 1.0e-12  # used with space charge
npart = 10000  # number of macro particles

#   reference particle
ref = sim.beam.ref
ref.set_species("electron").set_kin_energy_MeV(kin_energy_MeV)

#   particle bunch
distr = distribution.Gaussian(
    lambdaX=0.0,
    lambdaY=0.0,
    lambdaT=0.0,
    lambdaPx=0.0,
    lambdaPy=0.0,
    lambdaPt=0.05,  # corresponding to sigE = 46 MeV
    muxpx=0.0,
    muypy=0.0,
    mutpt=0.0,
)
sim.add_particles(bunch_charge_C, distr, npart)

# add beam diagnostics
monitor = elements.BeamMonitor("monitor", backend="h5")

# design the accelerator lattice)
ns = 200  # number of slices per ds in the element

# Case 1:  chi=1.0e-3
bend1 = elements.ExactSbend(
    name="sbend_exact1",
    ds=0.024544926215425,
    phi=1145.915590261646440,
    B=2.5e3,
    nslice=ns,
)

# Case 2:  chi=1.0e-2
bend2 = elements.ExactSbend(
    name="sbend_exact2",
    ds=0.002454492621542,
    phi=1145.915590261646418,
    B=25.0e3,
    nslice=ns,
)

# Case 3:  chi=0.1
bend3 = elements.ExactSbend(
    name="sbend_exact3",
    ds=6.1362315539e-5,
    phi=286.478897565411604,
    B=250.0e3,
    nslice=ns,
)

# Case 4:  chi=1.0
bend4 = elements.ExactSbend(
    name="sbend_exact4", ds=3.681738932e-6, phi=171.887338539246959, B=2.5e6, nslice=ns
)

lattice_line = [monitor, bend4, monitor]

# define the lattice
sim.lattice.extend(lattice_line)

# run simulation
sim.track_particles()

# clean shutdown
sim.finalize()
