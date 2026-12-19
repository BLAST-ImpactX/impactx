#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Peter Kicsiny
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-
"""Collider parameters and formulas shared by the beam-beam example scripts."""

import numpy as np

SEED = 12345  # random draws of the weak bunch
N_PARTICLES = 10_000  # weak macroparticles per collider
SLICING_MODE = "shatilov"  # strong-bunch slicing: "unibin", "unicharge" or "shatilov"
# number of strong-beam slices set explicitly instead of the estimate of n_slices_required:
# HL-LHC: the estimate is one slice (sigma_z << beta*), 20 resolve the long bunch;
# FCC-ee Z: 256 instead of the estimated 343 -> 512
N_SLICES = {"HL-LHC": 20, "FCC-ee Z": 256}

M_E_EV = 0.511e6  # electron mass used in the parameter tables [eV]
M_P_EV = 938.27208816e6  # proton mass [eV]
M_MU_EV = 105.6583755e6  # muon mass [eV]

# fmt: off
# Beam parameters at the interaction point, at equilibrium with beamstrahlung where it matters
# (FCC-ee: bunch length, energy spread and vertical emittance with beamstrahlung).
#   q: charge [e], mass [eV], p0c [eV], N: bunch intensity, emit_x/y [m], beta_x/y [m],
#   sigma_z [m], sigma_delta [1], phi: half crossing angle [rad] (horizontal crossing)
FCC_Z = dict(  # FCC-ee Z, LCC lattice v106 (K. Oide, 2026)
    q=-1, mass=M_E_EV, p0c=45.6e9, N=2.79e11, emit_x=0.72e-9, emit_y=2.38e-12,
    beta_x=0.09, beta_y=0.7e-3, sigma_z=18.4e-3, sigma_delta=1.41e-3, phi=15e-3,
)
FCC_T = dict(  # FCC-ee ttbar, LCC lattice v106 (K. Oide, 2026)
    q=-1, mass=M_E_EV, p0c=182.5e9, N=1.38e11, emit_x=2.11e-9, emit_y=0.95e-12,
    beta_x=0.9, beta_y=1.4e-3, sigma_z=2.37e-3, sigma_delta=1.64e-3, phi=15e-3,
)
MUON_10TEV = dict(  # IMCC 10 TeV design, 5 TeV per beam (arXiv:2407.12450), head-on
    q=-1, mass=M_MU_EV, p0c=5e12, N=1.8e12,
    emit_x=25e-6 / (np.hypot(5e12, M_MU_EV) / M_MU_EV),
    emit_y=25e-6 / (np.hypot(5e12, M_MU_EV) / M_MU_EV),
    beta_x=1.5e-3, beta_y=1.5e-3, sigma_z=1.5e-3, sigma_delta=1e-3, phi=0.0,
)
HL_LHC = dict(  # HL-LHC protons, normalized emittance 2.5 um, beta* = 1.5 m, head-on
    q=1, mass=M_P_EV, p0c=7e12, N=2.2e11,
    emit_x=2.5e-6 / (7e12 / M_P_EV), emit_y=2.5e-6 / (7e12 / M_P_EV),
    beta_x=1.5, beta_y=1.5, sigma_z=7.55e-2, sigma_delta=1.13e-4, phi=0.0,
)
SKEKB_LER = dict(  # SuperKEKB low-energy ring (e+), operation parameters
    q=1, mass=M_E_EV, p0c=4.0e9, N=4.459e10, emit_x=4.0e-9, emit_y=20e-12,
    beta_x=80e-3, beta_y=1.0e-3, sigma_z=4.6e-3, sigma_delta=3.4625e-6 / 4.6e-3, phi=41.5e-3,
)
SKEKB_HER = dict(  # SuperKEKB high-energy ring (e-), operation parameters
    q=-1, mass=M_E_EV, p0c=7.00729e9, N=3.579e10, emit_x=4.6e-9, emit_y=35e-12,
    beta_x=60e-3, beta_y=1.0e-3, sigma_z=5.1e-3, sigma_delta=3.1824e-6 / 5.1e-3, phi=41.5e-3,
)
# fmt: on

# name: (weak beam, strong beam); symmetric colliders collide with an opposite beam of the
# same parameters and opposite charge (same charge for HL-LHC)
CASES = {
    "FCC-ee Z": (FCC_Z, dict(FCC_Z, q=1)),
    "FCC-ee ttbar": (FCC_T, dict(FCC_T, q=1)),
    "Muon collider 10 TeV": (MUON_10TEV, dict(MUON_10TEV, q=1)),
    "HL-LHC": (HL_LHC, HL_LHC),
    "SuperKEKB LER <- HER": (SKEKB_LER, SKEKB_HER),
    "SuperKEKB HER <- LER": (SKEKB_HER, SKEKB_LER),
}


def sigma(b, u):
    """Rms beam size at the IP [m] (alpha* = 0)"""
    return np.sqrt(b[f"emit_{u}"] * b[f"beta_{u}"])


def n_slices_required(weak, strong):
    """Number of strong-beam slices: 10 sigma_z / min(L_i, beta_y*) of the strong bunch, with the
    length of the luminous region L_i = sigma_z / Phi (infinite head-on), rounded up to the next
    power of 2. The Piwinski angle Phi of the luminous region depends on both bunches."""
    piwi = (
        weak["phi"]
        * np.hypot(weak["sigma_z"], strong["sigma_z"])
        / np.hypot(sigma(weak, "x"), sigma(strong, "x"))
    )
    L_i = strong["sigma_z"] / piwi if piwi > 0 else np.inf
    n_predict = 10 * strong["sigma_z"] / min(L_i, strong["beta_y"])
    n_slices = int(2 ** max(0, int(np.ceil(np.log2(n_predict)))))
    if SLICING_MODE == "unibin":
        n_slices = max(n_slices, 2)  # unibin is not defined for one slice
    return n_slices


def weak_bunch(w, n):
    """Matched 6D Gaussian at the IP, xsuite coordinates: x, px, y, py, zeta, delta"""
    g = np.random.default_rng(SEED).standard_normal((6, n))
    return np.array(
        [
            sigma(w, "x") * g[0],
            np.sqrt(w["emit_x"] / w["beta_x"]) * g[1],
            sigma(w, "y") * g[2],
            np.sqrt(w["emit_y"] / w["beta_y"]) * g[3],
            w["sigma_z"] * g[4],
            w["sigma_delta"] * g[5],
        ]
    )


def lumi_ip(beam_1, beam_2):
    """Analytic luminosity per bunch crossing [1/m^2] of two Gaussian bunches crossing at half
    angle phi in the horizontal plane, without hourglass effect and pinch.

    Every beam has its own Piwinski angle and effective horizontal size: asymmetric beams (e.g.
    the SuperKEKB LER and HER) use the parameters of both; for symmetric beams both are the same.
    """

    def sigma_x_eff(b):
        piwi = b["sigma_z"] / sigma(b, "x") * np.tan(b["phi"])
        return sigma(b, "x") * np.sqrt(1 + piwi**2)

    return (
        beam_1["N"]
        * beam_2["N"]
        / (
            2
            * np.pi
            * np.hypot(sigma_x_eff(beam_1), sigma_x_eff(beam_2))
            * np.hypot(sigma(beam_1, "y"), sigma(beam_2, "y"))
        )
    )
