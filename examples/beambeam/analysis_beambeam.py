#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Peter Kicsiny
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-
"""Analysis of the beam-beam example: luminosity and kicks, optionally against Xsuite."""

import importlib.util

import numpy as np
from beambeam_parameters import CASES, lumi_ip

data = np.load("beambeam_results.npz")
names = list(data["names"])
results = {
    name: {k: data[f"{k}__{i}"] for k in ("initial", "final", "weight", "beta0", "n_slices", "luminosity")}
    for i, name in enumerate(names)
}  # fmt: skip
assert names == list(CASES), names

# luminosity per crossing for SEED = 12345, 10000 particles, shatilov slicing and the
# numbers of slices of run_beambeam.py: regression values
LUMINOSITY_REFERENCE = {
    "FCC-ee Z": 5.234406e32,
    "FCC-ee ttbar": 6.386973e32,
    "Muon collider 10 TeV": 2.681664e35,
    "HL-LHC": 7.648722e30,
    "SuperKEKB LER <- HER": 3.723339e30,
    "SuperKEKB HER <- LER": 3.769890e30,
}

print(
    f"{'case':22s} {'slices':>6s} {'L [1/m^2]':>12s} {'L_IP [1/m^2]':>12s} {'L / L_IP':>8s}"
)
for name, r in results.items():
    weak, strong = CASES[name]
    L = float(r["luminosity"])
    L_ip = lumi_ip(weak, strong)
    print(f"{name:22s} {int(r['n_slices']):6d} {L:12.6e} {L_ip:12.6e} {L / L_ip:8.4f}")

    # the weights carry the bunch intensity
    assert np.isclose(np.sum(r["weight"]), weak["N"], rtol=1e-12)

    # luminosity: the hourglass effect lowers it below the analytic estimate when the luminous
    # region is not short compared to beta_y*, the pinch of the weak beam can raise it slightly
    assert 0.75 < L / L_ip < 1.02, (name, L / L_ip)
    # regression value of this setup
    assert np.isclose(L, LUMINOSITY_REFERENCE[name], rtol=1e-6, atol=0), (name, L)

    # kicks: focusing for opposite charges, defocusing for equal charges
    x0, px0, y0, py0 = r["initial"][:, :4].T
    dpx = r["final"][:, 1] - px0
    dpy = r["final"][:, 3] - py0
    sign = np.sign(weak["q"] * strong["q"])
    assert sign * np.mean(x0 * dpx) > 0, name
    assert sign * np.mean(y0 * dpy) > 0, name

# HL-LHC: short luminous region (sigma_z << beta*): the analytic estimate holds within the
# statistical error of 10000 particles
r = results["HL-LHC"]
assert np.isclose(float(r["luminosity"]), lumi_ip(*CASES["HL-LHC"]), rtol=0.01)

# symmetric in the two beams: same analytic luminosity for both SuperKEKB directions
assert np.isclose(
    lumi_ip(*CASES["SuperKEKB LER <- HER"]),
    lumi_ip(*CASES["SuperKEKB HER <- LER"]),
    rtol=1e-14,
)


# Optional: comparison with the BeamBeamBiGaussian3D element of Xfields (Xsuite), which this
# element is ported from. The two codes use different physical constants (Xfields: e and
# epsilon_0 of CODATA 2014/2010), so the kicks differ by a factor of 1 + 8.6e-9.
if importlib.util.find_spec("xfields") is None:
    print("Xsuite (xfields) not installed: skipping the comparison with Xsuite.")
else:
    import xfields as xf
    import xtrack as xt
    from beambeam_parameters import SLICING_MODE

    print("\nComparison with Xsuite, relative to the largest kick:")
    for name, r in results.items():
        weak, strong = CASES[name]
        beta0 = float(r["beta0"])
        n_slices = int(r["n_slices"])
        x, px, y, py, t, pt = r["initial"].T
        p = xt.Particles(
            p0c=weak["p0c"],
            mass0=weak["mass"],
            q0=weak["q"],
            weight=r["weight"],
            x=x,
            px=px,
            y=y,
            py=py,
            zeta=-beta0 * t,
            pzeta=-pt / beta0,
        )
        slicer = xf.TempSlicer(
            n_slices=n_slices, sigma_z=strong["sigma_z"], mode=SLICING_MODE
        )
        sig = {
            "11": strong["emit_x"] * strong["beta_x"],
            "22": strong["emit_x"] / strong["beta_x"],
            "33": strong["emit_y"] * strong["beta_y"],
            "44": strong["emit_y"] / strong["beta_y"],
        }
        for k in ("12", "13", "14", "23", "24", "34"):
            sig[k] = 0.0
        el = xf.BeamBeamBiGaussian3D(
            phi=weak["phi"],
            alpha=0.0,
            other_beam_q0=strong["q"],
            slices_other_beam_num_particles=slicer.bin_weights * strong["N"],
            slices_other_beam_zeta_center=slicer.bin_centers,
            **{
                f"slices_other_beam_Sigma_{k}": np.full(n_slices, v)
                for k, v in sig.items()
            },
            flag_luminosity=1,
        )
        line = xt.Line(elements=[el])
        line.build_tracker()
        record = line.start_internal_logging_for_elements_of_type(
            xf.BeamBeamBiGaussian3D,
            capacity={"beamstrahlungtable": 0, "bhabhatable": 0, "lumitable": 1},
        )
        line.track(p, num_turns=1)
        line.stop_internal_logging_for_elements_of_type(xf.BeamBeamBiGaussian3D)

        xs = np.column_stack([p.x, p.px, p.y, p.py, -p.zeta / beta0, -beta0 * p.pzeta])
        kick = np.max(np.abs(xs - r["initial"]), axis=0)
        diff = np.max(np.abs(r["final"] - xs), axis=0)
        rel = diff[[0, 1, 2, 3, 5]] / kick[[0, 1, 2, 3, 5]]  # t: not kicked
        lumi_xs = record.lumitable.luminosity[0]
        lumi_rel = float(r["luminosity"]) / lumi_xs - 1
        print(f"  {name:22s} kicks: {np.max(rel):.1e}  luminosity: {lumi_rel:+.1e}")

        # Xfields evaluates w(z) with the MIT algorithm on the CPU, ImpactX with CERNLIB, whose
        # error reaches 1.6e-5 in a small region of the complex plane: allow it for rare particles
        assert np.max(rel) < 1e-4, (name, rel)
        assert np.median(np.abs(r["final"][:, 3] - xs[:, 3])) < 1e-7 * kick[3], name
        assert abs(lumi_rel) < 1e-8, (name, lumi_rel)
