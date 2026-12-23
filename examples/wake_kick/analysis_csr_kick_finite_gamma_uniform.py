#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#

import numpy as np
import openpmd_api as io
import scipy.constants as sc

# initial/final beam
series = io.Series("diags/openPMD/monitor.h5", io.Access.read_only)
last_step = list(series.iterations)[-1]
beam_initial = series.iterations[1].particles["beam"]
initial_sort = beam_initial.to_df().set_index("id")
beam_final = series.iterations[last_step].particles["beam"]
final_sort = beam_final.to_df().set_index("id")

# Physical constants
qe = sc.elementary_charge
me = sc.electron_mass
clite = sc.speed_of_light
eps0 = sc.epsilon_0
me_eV = me * clite**2 / qe
r_e = 1.0 / (4.0 * np.pi * eps0) * qe**2 / (me * clite**2)

# Basic beam parameters
bunch_charge_C = 1.0e-9
kin_energy_MeV = 30.0
gamma = 1.0e6 * kin_energy_MeV / me_eV + 1.0
beta_gamma_2 = gamma**2 - 1.0
beta = np.sqrt(beta_gamma_2) / gamma
Nb = bunch_charge_C / qe
p0_eVc = me_eV * beta * gamma

# Bend parameters
radius = 10.3462283686195526

# Beam distribution parameters
sigmact = 2.0e-4
sigmaz = beta * sigmact

# Simulation slice length
L = 0.500194828041958

# CSR intensity parameter
kappa_eV_m13 = 2.0 * r_e * me_eV / (3.0 ** (1.0 / 3.0) * radius ** (2.0 / 3.0))
Kscale_eV_per_m = Nb * kappa_eV_m13 / sigmaz ** (4.0 / 3.0)

# Initial particle data

ti = initial_sort["position_t"]
pti = initial_sort["momentum_t"]
zi = -beta * ti
zi_scaled = zi / sigmaz

# Predicted momentum kick, from E. L. Saldin et al., NIMA 398, 373 (1997), eq. (40): the integral of
# eq. (32) from the tail of the bunch to the particle, where u is the root of zeta = u/2 + u^3/24, eq. (33).
Lb = sigmaz * np.sqrt(12.0)
zeta = (zi + Lb / 2) * gamma**3 / radius
term1 = 3.0 * zeta + np.sqrt(4.0 + 9.0 * zeta**2)
term1_rt = term1 ** (1.0 / 3.0)
u = 2.0 ** (2.0 / 3.0) * term1_rt - 2.0 * 2.0 ** (1.0 / 3.0) / term1_rt
ICSR_dimensionless = -4.0 * u * (u**2 + 8.0) / ((u**2 + 4.0) * (u**2 + 12.0))
ICSR = ICSR_dimensionless * gamma * r_e * me_eV / radius
wake = Nb / Lb * ICSR

dE_predicted = wake * L / p0_eVc
pt_predicted = -dE_predicted

# Maximum momentum kick
pt_max = pt_predicted.abs().max()

# Final particle data

tf = final_sort["position_t"]
ptf = final_sort["momentum_t"]
dEf = -ptf


# Difference between value and prediction

dpt_max = (ptf - pt_predicted).abs().max()
dpt_rms = np.sqrt(np.mean(np.square(ptf - pt_predicted)))

print()
print("Difference between predicted and computed final momentum, absolute rms:")
print("dpt_rms", dpt_rms)

print()
print("Difference between predicted and computed final momentum, absolute max:")
print("dpt_max", dpt_max)

print()
print("Difference between predicted and computed final momentum (rms), relative:")
print("dpt_rms/pt_max", dpt_rms / pt_max)

# Test rms error:
atol = 0.01
print(f"  tol={atol}")

assert np.allclose(
    [dpt_rms / pt_max],
    [0.0],
    atol=atol,
)


print()
print("Difference between predicted and computed final momentum (max), relative:")
print("dpt_max/pt_max", dpt_max / pt_max)

# Test maximum error:
atol = 0.06
print(f"  tol={atol}")

assert np.allclose(
    [dpt_max / pt_max],
    [0.0],
    atol=atol,
)
