#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#

import numpy as np
import openpmd_api as io
import scipy.constants as sc
from scipy.integrate import cumulative_trapezoid

# initial/final beam
series = io.Series("diags/openPMD/monitor.h5", io.Access.read_only)
last_step = list(series.iterations)[-1]
beam_initial = series.iterations[1].particles["beam"]
initial_sort = beam_initial.to_df().set_index("id")
beam_final = series.iterations[last_step].particles["beam"]
# same particle order as in the initial beam
final_sort = beam_final.to_df().set_index("id").loc[initial_sort.index]

# Basic beam parameters
bunch_charge_C = sc.e * 6.7e12 / 81
kin_energy_MeV = 800.0
mp_eV = sc.m_p * sc.c**2 / sc.e
gamma = 1.0e6 * kin_energy_MeV / mp_eV + 1.0
beta = np.sqrt(1.0 - 1.0 / gamma**2)
p0_eVc = mp_eV * beta * gamma

# Beam distribution parameters: uniform (KVdist) along z, with half length a
sigmact = 1.0e-3
a = np.sqrt(3.0) * beta * sigmact

# Simulation slice length
L = 2.889612

# Tabulated wake function in V/(C m) at the separations z in m
Z0 = sc.physical_constants["characteristic impedance of vacuum"][0]
data_in = np.loadtxt("Fwake.dat")
z_wake = data_in[:, 0]
wake_z = data_in[:, 4] * Z0

# Predicted energy loss: integral of the wake over the charge ahead of each particle
separation = np.linspace(0.0, 2.0 * a, 10001)
wake_integral = cumulative_trapezoid(
    np.interp(separation, z_wake, wake_z), separation, initial=0.0
)

ti = initial_sort["position_t"].to_numpy(dtype=np.float64)
distance_to_head = beta * ti + a
dE_eV = (
    bunch_charge_C
    / (2.0 * a)
    * L
    * np.interp(distance_to_head, separation, wake_integral)
)

# Predicted particle kick: the wake decelerates
pt_predicted = dE_eV / p0_eVc
pt_max = np.abs(pt_predicted).max()

# Difference between value and prediction
ptf = final_sort["momentum_t"].to_numpy(dtype=np.float64)
dpt_max = np.abs(ptf - pt_predicted).max()
dpt_rms = np.sqrt(np.mean(np.square(ptf - pt_predicted)))

print()
print("Maximum predicted momentum kick:")
print("pt_max", pt_max)

print()
print("Difference between predicted and computed final momentum (rms), relative:")
print("dpt_rms/pt_max", dpt_rms / pt_max)
rtol = 0.005
print(f"  tol={rtol}")
assert dpt_rms / pt_max < rtol

print()
print("Difference between predicted and computed final momentum (max), relative:")
print("dpt_max/pt_max", dpt_max / pt_max)
rtol = 0.01
print(f"  tol={rtol}")
assert dpt_max / pt_max < rtol
