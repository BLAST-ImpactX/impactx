#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#

import numpy as np
import openpmd_api as io
from scipy.constants import c
from scipy.stats import moment


def get_moments(beam):
    """Calculate standard deviations of beam position & momenta
    and emittance values

    Returns
    -------
    sigx, sigy, sigt, emittance_x, emittance_y, emittance_t
    """
    # float64 arithmetic, also for single-precision data
    beam = beam.select_dtypes(np.floating).astype(np.float64)

    sigx = moment(beam["position_x"], moment=2) ** 0.5  # variance -> std dev.
    sigpx = moment(beam["momentum_x"], moment=2) ** 0.5
    sigy = moment(beam["position_y"], moment=2) ** 0.5
    sigpy = moment(beam["momentum_y"], moment=2) ** 0.5
    sigt = moment(beam["position_t"], moment=2) ** 0.5
    sigpt = moment(beam["momentum_t"], moment=2) ** 0.5

    epstrms = beam.cov(ddof=0)
    emittance_x = (sigx**2 * sigpx**2 - epstrms["position_x"]["momentum_x"] ** 2) ** 0.5
    emittance_y = (sigy**2 * sigpy**2 - epstrms["position_y"]["momentum_y"] ** 2) ** 0.5
    emittance_t = (sigt**2 * sigpt**2 - epstrms["position_t"]["momentum_t"] ** 2) ** 0.5

    return (sigx, sigy, sigt, emittance_x, emittance_y, emittance_t)


def push(beam, gamma_ref):
    """Push particles analytically through the RF cavity and the drift of this example

    Returns
    -------
    particles and gamma of the reference particle behind the drift
    """
    V = 100.0  # maximum energy gain / (m c^2)
    k = 2.0 * np.pi * 1.3e9 / c  # RF wavenumber in 1/m
    phase = np.radians(-85.0)
    ds = 17.0  # length of the drift in m

    beam = beam.select_dtypes(np.floating).astype(np.float64)
    gamma_final = gamma_ref + V * np.cos(phase)
    bg, bg_final = np.sqrt(np.array([gamma_ref, gamma_final]) ** 2 - 1.0)

    # RF cavity: energy gain relative to the reference particle
    dgamma = V * (np.cos(k * beam["position_t"] + phase) - np.cos(phase))
    beam["momentum_t"] = (beam["momentum_t"] * bg - dgamma) / bg_final
    beam["momentum_x"] *= bg / bg_final
    beam["momentum_y"] *= bg / bg_final

    # drift
    beam["position_x"] += ds * beam["momentum_x"]
    beam["position_y"] += ds * beam["momentum_y"]
    beam["position_t"] += ds / bg_final**2 * beam["momentum_t"]

    return beam, gamma_final


# openPMD data series at the beam monitors
series = io.Series("diags/openPMD/monitor.h5", io.Access.read_only)

# first and last step
final_step = list(series.iterations)[-1]
first_it = series.iterations[1]
final_it = series.iterations[final_step]

# initial beam & reference particle gamma
initial = first_it.particles["beam"].to_df()
is_double = initial["position_x"].dtype == np.float64
initial_gamma_ref = first_it.particles["beam"].get_attribute("gamma_ref")

# final beam & reference particle gamma
final = final_it.particles["beam"].to_df()
final_gamma_ref = final_it.particles["beam"].get_attribute("gamma_ref")

# compare number of particles
num_particles = 40000
assert num_particles == len(initial)
assert num_particles == len(final)

print("Initial Beam:")
sigx, sigy, sigt, emittance_x, emittance_y, emittance_t = get_moments(initial)
print(f"  sigx={sigx:e} sigy={sigy:e} sigt={sigt:e}")
print(
    f"  emittance_x={emittance_x:e} emittance_y={emittance_y:e} emittance_t={emittance_t:e}"
)
print(f"  gamma={initial_gamma_ref:e}")

atol = 0.0  # ignored
# from random sampling of a smooth distribution: almost 5 standard deviations
rtol = 3.8 * num_particles**-0.5
print(f"  rtol={rtol} (ignored: atol~={atol})")

assert np.allclose(
    [sigx, sigy, sigt, emittance_x, emittance_y, emittance_t, initial_gamma_ref],
    [
        5.0e-04,
        5.0e-04,
        5.0e-03,
        5.0e-09,
        5.0e-09,
        2.0e-08,
        40.1389432485322889,
    ],
    rtol=rtol,
    atol=atol,
)


print("")
print("Final Beam:")
sigx, sigy, sigt, emittance_x, emittance_y, emittance_t = get_moments(final)
print(f"  sigx={sigx:e} sigy={sigy:e} sigt={sigt:e}")
print(
    f"  emittance_x={emittance_x:e} emittance_y={emittance_y:e} emittance_t={emittance_t:e}"
)
print(f"  gamma={final_gamma_ref:e}")


# the initial particles, pushed analytically: independent of the random sampling
expected, expected_gamma_ref = push(initial, initial_gamma_ref)

atol = 0.0  # ignored
rtol = 1.0e-8 if is_double else 1.0e-3
print(f"  rtol={rtol} (ignored: atol~={atol})")

assert np.allclose(
    [sigx, sigy, sigt, emittance_x, emittance_y, emittance_t, final_gamma_ref],
    [*get_moments(expected), expected_gamma_ref],
    rtol=rtol,
    atol=atol,
)
