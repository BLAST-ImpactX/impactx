#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Axel Huebl, Chad Mitchell, Vassil Vassilev
# License: BSD-3-Clause-LBNL
#

import json

import numpy as np

with open("match_fodo_envelope_sc.json") as f:
    run = json.load(f)


def rel_err(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return np.abs(a - b) / np.maximum(np.abs(a), np.abs(b))


# the clad gradient at the start point: reverse mode against central
# differences (Richardson-extrapolated, accurate to ~1e-9 relative), and
# reverse against forward mode, which compute the same derivative in a
# different order of operations
g = run["gradient_check"]
print(f"gradient at {g['point']}:")
print(f"  reverse            {g['reverse']}")
print(f"  forward            {g['forward']}")
print(f"  finite differences {g['finite_differences']}")
rel_fd = rel_err(g["reverse"], g["finite_differences"])
rel_fwd = rel_err(g["reverse"], g["forward"])
print(f"  rel. err. reverse vs finite differences {rel_fd}, vs forward {rel_fwd}")
assert np.all(rel_fd < 1.0e-6), "clad gradient disagrees with finite differences"
assert np.all(rel_fwd < 1.0e-10), "clad reverse and forward mode disagree"

# where the optimizers converge, gradient-free and with gradients alike, for
# this beam, cell and matching error
k_opt = np.array([-103.0293668, 102.82694643])
error_opt = 2.1625e-5

for name, o in run["optimizers"].items():
    print(
        f"{name}: {o['n_eval']} evaluations, k = {o['x']}, error = {o['error']:.6e} "
        f"({o['eval_us_min']:.1f} us / evaluation)"
    )
    assert np.allclose(o["x"], k_opt, atol=1.0e-2), f"{name}: optimum off"
    assert o["error"] < 1.5 * error_opt, (
        f"{name}: matching error too large at the optimum"
    )

# the gradient-based optimizer needs far fewer evaluations than the
# gradient-free one
n_free = run["optimizers"]["Nelder-Mead"]["n_eval"]
for name in ("CG (clad reverse)", "CG (clad forward)"):
    n_grad = run["optimizers"][name]["n_eval"]
    assert n_grad < n_free, f"{name}: {n_grad} evaluations, Nelder-Mead {n_free}"
