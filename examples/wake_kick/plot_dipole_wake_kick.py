#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#

import argparse

import matplotlib.pyplot as plt
import numpy as np
import openpmd_api as io
import scipy.constants as sc
from scipy.integrate import cumulative_trapezoid

# options to run this script
parser = argparse.ArgumentParser(
    description="Plot the wake-induced energy kick for a bunch propagating in a combined-function dipole."
)
parser.add_argument(
    "--save-png", action="store_true", help="non-interactive run: save to PNGs"
)
args = parser.parse_args()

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

# Plotting
sigmaz = beta * sigmact
zi_scaled = -beta * ti / sigmaz
order = np.argsort(zi_scaled)
ptf = final_sort["momentum_t"].to_numpy(dtype=np.float64)

plt.figure(figsize=(10, 6))
plt.xlabel(r"initial $z/\sigma_z$", fontsize=25)
plt.ylabel(r"$\Delta E/cp_0$", fontsize=25)
plt.xticks(fontsize=20)
plt.yticks(fontsize=20)
plt.grid(True)

# Plot the data: every 1000th particle
plt.plot(zi_scaled[::1000], -ptf[::1000], "bo", label="computed")
plt.plot(zi_scaled[order], -pt_predicted[order], "r-", label="predicted")
plt.legend(fontsize=20)
plt.tight_layout()
if args.save_png:
    plt.savefig("Dipole_wake_longitudinal_kick.png")
else:
    plt.show()
