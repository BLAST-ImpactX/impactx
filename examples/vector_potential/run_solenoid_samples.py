#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Chad Mitchell, Axel Huebl
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

import numpy as np

from impactx import ImpactX, distribution, elements

sim = ImpactX()

# set numerical parameters and IO control
sim.space_charge = False
sim.spin = True
# sim.diagnostics = False  # benchmarking
sim.slice_step_diagnostics = True

# domain decomposition & space charge mesh
sim.init_grids()

# load a 250 MeV proton beam with an initial
# horizontal rms emittance of 1 um and an
# initial vertical rms emittance of 2 um
kin_energy_MeV = 250.0  # reference energy
bunch_charge_C = 1.0e-9  # used with space charge
npart = 10000  # number of macro particles

#   reference particle
ref = sim.particle_container().ref_particle()
ref.set_species("proton").set_kin_energy_MeV(kin_energy_MeV)

#   particle bunch
distr = distribution.Waterbag(
    lambdaX=1.559531175539e-3,
    lambdaY=2.205510139392e-3,
    lambdaT=1.0e-3,
    lambdaPx=6.41218345413e-4,
    lambdaPy=9.06819680526e-4,
    lambdaPt=1.0e-3,
)
#   spin polarization
spin = distribution.SpinvMF(0.6, 0.0, 0.7)
sim.add_particles(bunch_charge_C, distr, npart, spin)

# samples of the magnetic field of the solenoid in T, e.g., from a field solver:
# the grid contains the whole beam, and spans the element from its entrance to its exit
ds = 6.0
half_width = 0.03
X, Y, Z = np.meshgrid(
    np.linspace(-half_width, half_width, 5),
    np.linspace(-half_width, half_width, 5),
    np.linspace(-0.5 * ds, 0.5 * ds, 301),
    indexing="ij",
)
up, um = 1.0 + 2.0 * Z, 1.0 - 2.0 * Z
# B_z on the axis, and its derivative in z
bz = 1.58117 * (um / np.sqrt(0.111156 + um**2) + up / np.sqrt(0.111156 + up**2))
dbz_dz = 0.351514 * ((0.111156 + up**2) ** -1.5 - (0.111156 + um**2) ** -1.5)

# design the accelerator lattice
ns = 1

sol = elements.AppliedField(
    name="sol1",
    ds=ds,
    unit=1,
    xmin=-half_width,
    xmax=half_width,
    ymin=-half_width,
    ymax=half_width,
    bx=-0.5 * X * dbz_dz,
    by=-0.5 * Y * dbz_dz,
    bz=bz,
    int_order=2,
    mapsteps=40,
    nslice=ns,
)

# add beam diagnostics
monitor = elements.BeamMonitor("monitor", backend="h5")

sim.lattice.extend(
    [
        monitor,
        sol,
        monitor,
    ]
)

# run simulation
sim.track_particles()

# clean shutdown
sim.finalize()
