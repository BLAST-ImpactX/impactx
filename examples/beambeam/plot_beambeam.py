#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Peter Kicsiny
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-
"""Plot the beam-beam example: kicks of the weak particles and luminosity per collider."""

import argparse

import matplotlib.pyplot as plt
import numpy as np
from beambeam_parameters import CASES, lumi_ip

# options to run this script
parser = argparse.ArgumentParser(description="Plot the beam-beam example.")
parser.add_argument(
    "--save-png", action="store_true", help="non-interactive run: save to PNGs"
)
args = parser.parse_args()

data = np.load("beambeam_results.npz")
names = list(data["names"])

ncase = len(names)
fig, axs = plt.subplots(2, ncase, figsize=(3.4 * ncase, 6.0), layout="constrained")
for k, name in enumerate(names):
    initial, final = data[f"initial__{k}"], data[f"final__{k}"]

    # horizontal and vertical kick vs. position
    for row, (j, u) in enumerate([(0, "x"), (2, "y")]):
        ax = axs[row, k]
        ax.plot(
            1e6 * initial[:, j], 1e6 * (final[:, j + 1] - initial[:, j + 1]), ".", ms=1
        )
        ax.set_xlabel(rf"${u}$ [µm]")
        if k == 0:
            ax.set_ylabel(rf"$\Delta p_{u}$ [µrad]")
    weak, strong = CASES[name]
    ratio = float(data[f"luminosity__{k}"]) / lumi_ip(weak, strong)
    axs[0, k].set_title(f"{name}\n$L/L_{{IP}}$ = {ratio:.3f}", fontsize=10)

if args.save_png:
    plt.savefig("beambeam_kicks.png", dpi=120)
else:
    plt.show()
