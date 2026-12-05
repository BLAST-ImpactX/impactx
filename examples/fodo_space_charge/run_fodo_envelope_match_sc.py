#!/usr/bin/env python3
#
# Copyright 2022-2026 ImpactX contributors
# Authors: Axel Huebl, Chad Mitchell, Vassil Vassilev
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-
#
# Match the envelope of the space-charge FODO cell: find the quadrupole
# strengths at which the beam's Twiss parameters repeat after one cell.
# scipy's optimizers run on impactx.envelope_match_fodo, gradient-free
# (Nelder-Mead; CG with finite differences) and with the gradient clad
# generates (CG; reverse and forward mode).

import json
import time

import numpy as np
from scipy.optimize import minimize

from impactx import ImpactX, distribution, envelope_match_fodo, twiss

sim = ImpactX()

# set numerical parameters and IO control
sim.particle_shape = 0  # B-spline order
sim.space_charge = "2D"

# domain decomposition & space charge mesh
sim.init_grids()

# a 6.7 MeV proton beam, 0.5 A, matched to the cell at the published strengths
kin_energy_MeV = 6.7  # reference energy

#   reference particle
ref = sim.beam.ref
ref.set_species("proton").set_kin_energy_MeV(kin_energy_MeV)

#  beam current in A
beam_current_A = 0.5

#   particle bunch
distr = distribution.KVdist(
    **twiss(
        beta_x=0.737881,
        beta_y=0.737881,
        beta_t=0.5,
        emitt_x=1.0e-6,
        emitt_y=1.0e-6,
        emitt_t=1.0e-12,
        alpha_x=2.4685083,
        alpha_y=-2.4685083,
        alpha_t=0.0,
    )
)

sim.init_envelope(ref, distr, beam_current_A)

# The cell is drift(7.44 cm) - quad(6.10 cm, q1_k) - drift(14.88 cm) -
# quad(6.10 cm, q2_k) - drift(7.44 cm), 50 slices per element with a 2D
# space-charge kick before every slice (envelope::envelope_match_error).
# The published strengths are q1_k = -q2_k = -103.12574100336 1/m^2, which
# lies near the minimum of the matching error but not at it.

# initial guess for the quadrupole strengths, and the sign each must keep
initial_quad_strengths = np.array([-85.0, 80.0])
bounds = [(None, 0.0), (0.0, None)]

history = {}  # optimizer -> the points it evaluated
timings = {}  # optimizer -> ns per evaluation


def make_objective(name, mode):
    """The matching error (and, with a gradient mode, its gradient) as the
    optimizer calls it, recording the path and the time per evaluation."""
    history[name] = []
    timings[name] = []

    def objective(parameters):
        q1_k, q2_k = (float(v) for v in parameters)
        t0 = time.perf_counter_ns()
        result = envelope_match_fodo(sim, q1_k, q2_k, mode)
        timings[name].append(time.perf_counter_ns() - t0)
        history[name].append([q1_k, q2_k])
        error = result["error"]
        if np.isnan(error):
            error = 1.0e99
        if mode == "gradient-free":
            return error
        return error, np.array([result["derror_dq1_k"], result["derror_dq2_k"]])

    return objective


def run(name, method, mode, jac):
    objective = make_objective(name, mode)
    res = minimize(
        objective,
        initial_quad_strengths,
        method=method,
        jac=jac,
        tol=1.0e-8,
        options={"maxiter": 1000},
        # CG does not take bounds; the start and the optimum keep the signs anyway
        bounds=bounds if method == "Nelder-Mead" else None,
    )
    n = len(history[name])
    t_min = min(timings[name]) / 1.0e3
    t_med = float(np.median(timings[name])) / 1.0e3
    print(
        f"{name}: {n} evaluations, optimum k = ({res.x[0]:.8f}, {res.x[1]:.8f}), "
        f"error = {res.fun:.6e}, {t_min:.1f} us / evaluation (median {t_med:.1f} us)"
    )
    return {
        "method": method,
        "mode": mode,
        "n_eval": n,
        "x": [float(v) for v in res.x],
        "error": float(res.fun),
        "success": bool(res.success),
        "message": str(res.message),
        "eval_us_min": t_min,
        "eval_us_median": t_med,
    }


def central_difference(f, q, rel_step=1.0e-3):
    """Central difference with steps h and h/2, Richardson-extrapolated;
    h = rel_step * max(1, |q|) is near the optimum of the extrapolated form."""
    h = rel_step * max(1.0, abs(q))
    d1 = (f(q + h) - f(q - h)) / (2 * h)
    d2 = (f(q + h / 2) - f(q - h / 2)) / h
    return (4 * d2 - d1) / 3


# the gradient at the start, in both clad modes and by finite differences
q1_0, q2_0 = (float(v) for v in initial_quad_strengths)
rev = envelope_match_fodo(sim, q1_0, q2_0, "backward")
fwd = envelope_match_fodo(sim, q1_0, q2_0, "forward")
value = lambda q1, q2: envelope_match_fodo(sim, q1, q2, "gradient-free")["error"]  # noqa: E731
fd = [
    central_difference(lambda q: value(q, q2_0), q1_0),
    central_difference(lambda q: value(q1_0, q), q2_0),
]
gradient_check = {
    "point": [q1_0, q2_0],
    "error": rev["error"],
    "reverse": [rev["derror_dq1_k"], rev["derror_dq2_k"]],
    "forward": [fwd["derror_dq1_k"], fwd["derror_dq2_k"]],
    "finite_differences": fd,
}
print(f"start k = ({q1_0}, {q2_0}): error = {rev['error']:.10e}")
print(f"  clad reverse gradient      {gradient_check['reverse']}")
print(f"  clad forward gradient      {gradient_check['forward']}")
print(f"  finite-difference gradient {fd}")

# the optimizers
results = {
    "Nelder-Mead": run("Nelder-Mead", "Nelder-Mead", "gradient-free", None),
    "CG (finite differences)": run(
        "CG (finite differences)", "CG", "gradient-free", "2-point"
    ),
    "CG (clad reverse)": run("CG (clad reverse)", "CG", "backward", True),
    "CG (clad forward)": run("CG (clad forward)", "CG", "forward", True),
}

with open("match_fodo_envelope_sc.json", "w") as f:
    json.dump(
        {
            "start": [q1_0, q2_0],
            "gradient_check": gradient_check,
            "optimizers": results,
        },
        f,
        indent=1,
    )

# clean shutdown
sim.finalize()
