#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Peter Kicsiny
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-
"""One weak-strong 6D beam-beam collision for several colliders.

For FCC-ee at the Z pole and at the ttbar threshold, a 10 TeV muon collider, HL-LHC and
SuperKEKB (asymmetric beams, in both directions), a weak bunch collides once with a sliced
Gaussian strong bunch (element BeamBeam3D). The luminosity per bunch crossing is recorded.

The results are written to beambeam_results.npz for the analysis and plot scripts.
"""

import numpy as np
from beambeam_parameters import (
    CASES,
    N_PARTICLES,
    N_SLICES,
    SEED,
    SLICING_MODE,
    n_slices_required,
    weak_bunch,
)

from impactx import ImpactX, elements


def strong_beam_element(weak, strong, n_slices):
    """The strong bunch, sliced by the element, with the luminosity recorded"""
    return elements.BeamBeam3D(
        phi=weak["phi"],
        other_beam_charge_qe=strong["q"],
        num_particles=strong["N"],
        sigma_z=strong["sigma_z"],
        n_slices=n_slices,
        slicing_mode=SLICING_MODE,
        slices_Sigma_11=strong["emit_x"] * strong["beta_x"],
        slices_Sigma_22=strong["emit_x"] / strong["beta_x"],
        slices_Sigma_33=strong["emit_y"] * strong["beta_y"],
        slices_Sigma_44=strong["emit_y"] / strong["beta_y"],
        flag_luminosity=True,
        name="ip",
    )


sim = ImpactX()

# set numerical parameters and IO control
sim.space_charge = False
sim.diagnostics = False
sim.slice_step_diagnostics = False
sim.spin = False

# domain decomposition & space charge mesh
sim.init_grids()

results = {}
for name, (weak, strong) in CASES.items():
    beam = sim.beam
    beam.clear_particles()

    # reference particle of the weak beam
    kin_energy_MeV = (np.hypot(weak["p0c"], weak["mass"]) - weak["mass"]) * 1e-6
    beam.ref.set_charge_qe(weak["q"]).set_mass_MeV(weak["mass"] * 1e-6)
    beam.ref.set_kin_energy_MeV(kin_energy_MeV)
    beta0 = beam.ref.beta

    # weak bunch: same random draws for all colliders; delta -> pt (zeta -> t)
    x, px, y, py, zeta, delta = weak_bunch(weak, N_PARTICLES)
    # pzeta = (E - E0) / (beta0 P0 c), with E / (P0 c) = sqrt((1 + delta)^2 + 1 / (beta0 gamma0)^2)
    pzeta = (np.sqrt(delta**2 + 2 * delta + 1 / beta0**2) - 1 / beta0) / beta0
    t, pt = -zeta / beta0, -beta0 * pzeta
    qm_eev = beam.ref.charge_qe / (beam.ref.mass_MeV * 1e6)
    bunch_charge_C = (
        weak["N"] * 1.602176634e-19 * abs(weak["q"])
    )  # weight N / n per particle
    arr = [np.ascontiguousarray(v) for v in (x, y, t, px, py, pt)]
    beam.add_n_particles(*arr, qm_eev, bunch_charge_C)

    # one collision
    n_slices = N_SLICES.get(name, n_slices_required(weak, strong))
    bb = strong_beam_element(weak, strong, n_slices)
    df_in = beam.to_df(local=True).reset_index(drop=True).sort_values("idcpu")
    bb.push(beam)
    df_out = beam.to_df(local=True).reset_index(drop=True).sort_values("idcpu")

    cols = [
        "position_x",
        "momentum_x",
        "position_y",
        "momentum_y",
        "position_t",
        "momentum_t",
    ]
    results[name] = dict(
        initial=df_in[cols].to_numpy(),
        final=df_out[cols].to_numpy(),
        weight=df_in["weighting"].to_numpy(),
        beta0=beta0,
        n_slices=n_slices,
        luminosity=bb.luminosity[0],
    )
    print(
        f"{name:22s}: {n_slices:4d} slices, luminosity per crossing = "
        f"{bb.luminosity[0]:.6e} 1/m^2"
    )

# save for the analysis and plot scripts
np.savez(
    "beambeam_results.npz",
    names=np.array(list(results)),
    slicing_mode=SLICING_MODE,
    seed=SEED,
    **{f"{k}__{i}": v for i, r in enumerate(results.values()) for k, v in r.items()},
)

# clean shutdown
sim.finalize()
