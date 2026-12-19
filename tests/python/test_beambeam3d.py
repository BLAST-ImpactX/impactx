#!/usr/bin/env python3
#
# Copyright 2022-2026 The ImpactX Community
#
# Authors: Peter Kicsiny
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-
"""Tests of the 6D weak-strong beam-beam element BeamBeam3D.

The element is a port of BeamBeamBiGaussian3D from Xfields. Covered here:

- analytic kick of a round Gaussian strong beam, head-on
- Bassetti-Erskine field of an elliptic strong beam, against scipy's Faddeeva function
- rotation invariance of the full 6D map (boost, coupled Sigma propagation, uncoupling)
- particle-by-particle agreement with Xfields (if installed)
- the internal slicing of a Gaussian strong bunch (port of the Xfields TempSlicer)
- the luminosity per bunch crossing, against an exact sum and against Xfields
- reading the element from an inputs file
- (de)serialization, copies and input validation
"""

import numpy as np
import pytest

from impactx import Config, ImpactX, elements

# constants as used in ImpactX (ABLASTR): CODATA 2022 and exact SI values
EPSILON_0 = 8.8541878188e-12  # F/m
Q_E = 1.602176634e-19  # C
C_LIGHT = 299792458.0  # m/s

# Xfields uses QELEM = 1.60217662e-19 and EPSILON_0 = 8.854187817620e-12 (older
# CODATA), so its kicks are smaller by a factor 1 - 8.6e-9: compare relative to the kick
XSUITE_KICK_RTOL = 1e-7

pytestmark = pytest.mark.skipif(
    Config.precision == "SINGLE",
    reason="beam-beam reference comparisons need double precision particle data",
)


def track(
    species, kin_energy_MeV, bb, x, px, y, py, t, pt, charge_qe=None, mass_MeV=None
):
    """Track particles through a lattice with a single BeamBeam3D element.

    Returns the final (x, px, y, py, t, pt) as an (n, 6) array in input order and the
    reference particle (beta, beta_gamma, mass in kg).
    """
    sim = ImpactX()
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.init_grids()

    try:
        ref = sim.beam.ref
        if species is not None:
            ref.set_species(species)
        else:
            ref.set_charge_qe(charge_qe).set_mass_MeV(mass_MeV)
        ref.set_kin_energy_MeV(kin_energy_MeV)

        qm_eev = ref.charge_qe / (ref.mass_MeV * 1.0e6)  # e / eV
        arr = [np.ascontiguousarray(v, dtype=np.float64) for v in (x, y, t, px, py, pt)]
        sim.beam.add_n_particles(*arr, qm_eev, 1.0e-12)

        sim.lattice.append(bb)
        sim.track_particles()

        df = sim.beam.to_df(local=True).reset_index(drop=True).sort_values("idcpu")
        out = df[
            [
                "position_x",
                "momentum_x",
                "position_y",
                "momentum_y",
                "position_t",
                "momentum_t",
            ]
        ].to_numpy()
        refinfo = dict(beta=ref.beta, beta_gamma=ref.beta_gamma, mass=ref.mass)
        return out, refinfo
    finally:
        sim.finalize()


def kick_factor(refinfo, n_strong, q_strong_qe, q_weak_qe):
    """Ksl of the synchro-beam kick: N q_s q_w / (P0 c), in 1/(V/m per C)"""
    p0c_J = refinfo["beta_gamma"] * refinfo["mass"] * C_LIGHT**2
    return n_strong * q_strong_qe * Q_E * q_weak_qe * Q_E / p0c_J


def single_slice(sigma_x, sigma_y, sigma_px=1e-4, sigma_py=1e-4, **kwargs):
    """Strong beam with one slice at z = 0 (uncoupled, no x-px correlation)"""
    return dict(
        slices_num_particles=[1.0e11],
        slices_z=[0.0],
        slices_Sigma_11=[sigma_x**2],
        slices_Sigma_22=[sigma_px**2],
        slices_Sigma_33=[sigma_y**2],
        slices_Sigma_44=[sigma_py**2],
        **kwargs,
    )


def transverse_grid(sigma_x, sigma_y):
    """Test particles in all four quadrants, inside and outside of the core"""
    ax = np.array([0.1, 0.7, 1.5, 3.0, 6.0])
    x = np.concatenate([ax, -ax, ax, -ax, [0.3, 0.0]]) * sigma_x
    y = np.concatenate([0.5 * ax, 0.5 * ax, -2.0 * ax, -2.0 * ax, [0.0, 0.4]]) * sigma_y
    return x, y


def test_round_beam_head_on_analytic():
    """Round strong beam, no crossing angle, particles at the IP with zero momenta.

    Then S = 0, the boost is the identity and the kick is the round Gaussian field:
    dpx = Ksl * Ex, dpy = Ksl * Ey, x and y unchanged, and the energy change is
    dpzeta = (Fx^2 + Fy^2) / 4.
    """
    sigma = 2.0e-6
    bb = elements.BeamBeam3D(
        phi=0.0, other_beam_charge_qe=-1.0, **single_slice(sigma, sigma)
    )

    x, y = transverse_grid(sigma, sigma)
    zero = np.zeros_like(x)
    out, refinfo = track("positron", 45.6e3, bb, x, zero, y, zero, zero, zero)

    r2 = x**2 + y**2
    field = (1.0 - np.exp(-r2 / (2 * sigma**2))) / (2 * np.pi * EPSILON_0 * r2)
    Ksl = kick_factor(refinfo, 1.0e11, -1.0, 1.0)
    Fx = Ksl * field * x
    Fy = Ksl * field * y
    beta0 = refinfo["beta"]
    pt_expected = -beta0 * 0.25 * (Fx**2 + Fy**2)

    np.testing.assert_allclose(out[:, 0], x, rtol=0, atol=1e-20)
    np.testing.assert_allclose(out[:, 2], y, rtol=0, atol=1e-20)
    np.testing.assert_allclose(
        out[:, 1], Fx, rtol=1e-12, atol=1e-12 * np.max(np.abs(Fx))
    )
    np.testing.assert_allclose(
        out[:, 3], Fy, rtol=1e-12, atol=1e-12 * np.max(np.abs(Fy))
    )
    np.testing.assert_allclose(out[:, 4], 0.0, rtol=0, atol=1e-20)
    np.testing.assert_allclose(out[:, 5], pt_expected, rtol=1e-10, atol=1e-24)

    # opposite charges attract: the kick points towards the strong beam
    assert np.all(out[:, 1] * x <= 0.0)
    assert np.all(out[:, 3] * y <= 0.0)


@pytest.mark.parametrize("flat", ["x", "y"])
def test_elliptic_beam_bassetti_erskine(flat):
    """Elliptic strong beam, head-on: compare with Bassetti-Erskine evaluated with scipy.

    Exercises both branches (sigma_x > sigma_y and sigma_x < sigma_y) and the Faddeeva
    function in all four quadrants.
    """
    special = pytest.importorskip("scipy.special")

    sx, sy = (1.0e-5, 3.0e-7) if flat == "x" else (3.0e-7, 1.0e-5)
    bb = elements.BeamBeam3D(phi=0.0, other_beam_charge_qe=1.0, **single_slice(sx, sy))

    x, y = transverse_grid(sx, sy)
    zero = np.zeros_like(x)
    out, refinfo = track("proton", 7.0e6, bb, x, zero, y, zero, zero, zero)

    def bassetti_erskine(x, y, sx, sy):
        ax, ay = np.abs(x), np.abs(y)
        if sx > sy:
            S = np.sqrt(2 * (sx**2 - sy**2))
            w1 = special.wofz((ax + 1j * ay) / S)
            w2 = special.wofz((sy / sx * ax + 1j * sx / sy * ay) / S)
            e = np.exp(-(ax**2) / (2 * sx**2) - ay**2 / (2 * sy**2))
            f = 1 / (2 * EPSILON_0 * np.sqrt(np.pi) * S)
            Ex, Ey = f * (w1.imag - w2.imag * e), f * (w1.real - w2.real * e)
        else:
            Ey, Ex = bassetti_erskine(y, x, sy, sx)
            return Ex, Ey
        return np.sign(x) * Ex, np.sign(y) * Ey

    Ex, Ey = bassetti_erskine(x, y, sx, sy)
    Ksl = kick_factor(refinfo, 1.0e11, 1.0, 1.0)

    # CERNLIB / Gautschi w(z): absolute accuracy < 0.5e-10
    np.testing.assert_allclose(
        out[:, 1], Ksl * Ex, rtol=0, atol=1e-8 * np.max(np.abs(Ksl * Ex))
    )
    np.testing.assert_allclose(
        out[:, 3], Ksl * Ey, rtol=0, atol=1e-8 * np.max(np.abs(Ksl * Ey))
    )

    # like charges repel
    assert np.all(out[:, 1] * x >= 0.0)
    assert np.all(out[:, 3] * y >= 0.0)


def rotation_4d(theta):
    """Rotation of (x, px, y, py) about the longitudinal axis"""
    c, s = np.cos(theta), np.sin(theta)
    R = np.zeros((4, 4))
    R[0, 0] = R[1, 1] = R[2, 2] = R[3, 3] = c
    R[0, 2] = R[1, 3] = -s
    R[2, 0] = R[3, 1] = s
    return R


def sigma_kwargs(Sig):
    """Element keyword arguments of the per-slice 4x4 matrices Sig[i_slice]"""
    names = {}
    for i in range(4):
        for j in range(i, 4):
            names[f"slices_Sigma_{i + 1}{j + 1}"] = list(Sig[:, i, j])
    return names


def test_rotation_invariance():
    """Rotating the whole configuration about z must rotate the result.

    The strong beam (moments and centroids), the crossing plane (alpha) and the weak
    particles are rotated by the same angle. The weak particles have a longitudinal
    offset, so the collision point S != 0, and the strong beam is coupled after the
    rotation: this exercises the boost, Sigma propagation, the uncoupling angle and the
    longitudinal kick together.
    """
    n_slices = 5
    z = np.linspace(4e-3, -4e-3, n_slices)
    N = np.full(n_slices, 2.0e10)
    sx, sy, spx, spy = 1.0e-5, 1.0e-6, 1.0e-4, 1.0e-4
    Sig0 = np.zeros((n_slices, 4, 4))
    Sig0[:, 0, 0], Sig0[:, 1, 1] = sx**2, spx**2
    Sig0[:, 2, 2], Sig0[:, 3, 3] = sy**2, spy**2
    Sig0[:, 0, 1] = Sig0[:, 1, 0] = -0.2 * sx * spx
    Sig0[:, 2, 3] = Sig0[:, 3, 2] = 0.3 * sy * spy
    cen0 = np.zeros((n_slices, 4))
    cen0[:, 0] = 2e-7 * np.linspace(-1, 1, n_slices)
    cen0[:, 3] = 1e-7

    rng = np.random.default_rng(1234)
    n = 50
    u0 = np.column_stack(
        [
            rng.normal(0, 2 * sx, n),
            rng.normal(0, spx, n),
            rng.normal(0, 2 * sy, n),
            rng.normal(0, spy, n),
        ]
    )
    t = rng.normal(0, 3e-3, n)
    pt = rng.normal(0, 1e-3, n)

    def run(theta):
        R = rotation_4d(theta)
        Sig = np.einsum("ij,sjk,lk->sil", R, Sig0, R)
        cen = cen0 @ R.T
        u = u0 @ R.T
        bb = elements.BeamBeam3D(
            phi=0.012,
            alpha=0.25 + theta,
            other_beam_charge_qe=-1.0,
            slices_num_particles=list(N),
            slices_z=list(z),
            slices_x=list(cen[:, 0]),
            slices_px=list(cen[:, 1]),
            slices_y=list(cen[:, 2]),
            slices_py=list(cen[:, 3]),
            **sigma_kwargs(Sig),
        )
        out, _ = track(
            "positron", 45.6e3, bb, u[:, 0], u[:, 1], u[:, 2], u[:, 3], t, pt
        )
        return out

    out0 = run(0.0)
    theta = 0.7
    out1 = run(theta)

    R = rotation_4d(theta)
    trans0 = out0[:, :4] @ R.T  # rotate the reference result
    trans1 = out1[:, :4]
    kick = np.max(np.abs(out0[:, :4] - u0), axis=0)
    assert np.all(kick > 0)
    np.testing.assert_allclose(trans1, trans0, rtol=0, atol=1e-8 * np.max(kick))

    # longitudinal plane is invariant
    np.testing.assert_allclose(out1[:, 4], out0[:, 4], rtol=0, atol=1e-18)
    dpt = np.max(np.abs(out0[:, 5] - pt))
    assert dpt > 0
    np.testing.assert_allclose(out1[:, 5], out0[:, 5], rtol=0, atol=1e-8 * dpt)


XSUITE_CASES = {
    # name: species, p0c [eV], mass [eV], q_weak, q_strong, phi, alpha, sigmas, coupled
    "ee_flat_coupled": (
        "positron",
        45.6e9,
        0.51099895000e6,
        1.0,
        -1.0,
        0.015,
        0.3,
        (1e-5, 3e-8, 1e-4, 1e-4),
        True,
    ),
    "ee_round": (
        "positron",
        45.6e9,
        0.51099895000e6,
        1.0,
        -1.0,
        0.01,
        0.0,
        (2e-6, 2e-6, 2e-5, 2e-5),
        False,
    ),
    "proton_1GeV": (
        "proton",
        1.0e9,
        938.27208816e6,
        1.0,
        1.0,
        0.005,
        np.pi / 2,
        (3e-5, 1e-5, 3e-5, 1e-5),
        True,
    ),
}


@pytest.mark.parametrize("case", list(XSUITE_CASES))
def test_compare_xsuite(case):
    """Particle-by-particle comparison with Xfields BeamBeamBiGaussian3D.

    The cases cover a flat x-y coupled beam with a tilted crossing plane, the round-beam
    (singular) branches, and beta0 < 1 for the (t, pt) <-> (zeta, pzeta) conversion.
    """
    xf = pytest.importorskip("xfields")
    xt = pytest.importorskip("xtrack")

    species, p0c, mass0, q_weak, q_strong, phi, alpha, sig, coupled = XSUITE_CASES[case]
    sx, sy, spx, spy = sig
    n_slices = 7
    z = np.linspace(6e-3, -6e-3, n_slices)  # head first
    N = 2e11 / n_slices * np.exp(-(z**2) / (2 * (4e-3) ** 2))

    S = {
        "11": np.full(n_slices, sx**2),
        "22": np.full(n_slices, spx**2),
        "33": np.full(n_slices, sy**2),
        "44": np.full(n_slices, spy**2),
        "12": np.full(n_slices, -0.1 * sx * spx if coupled else 0.0),
        "34": np.full(n_slices, 0.2 * sy * spy if coupled else 0.0),
        "13": np.full(n_slices, 0.3 * sx * sy if coupled else 0.0),
        "14": np.full(n_slices, 0.1 * sx * spy if coupled else 0.0),
        "23": np.full(n_slices, -0.1 * spx * sy if coupled else 0.0),
        "24": np.full(n_slices, 0.05 * spx * spy if coupled else 0.0),
    }
    cen = {
        "x": 1e-7 * np.linspace(-1, 1, n_slices),
        "px": 1e-7 * np.ones(n_slices),
        "y": -5e-9 * np.ones(n_slices),
        "py": 2e-8 * np.linspace(1, -1, n_slices),
    }

    xs_el = xf.BeamBeamBiGaussian3D(
        phi=phi,
        alpha=alpha,
        other_beam_q0=q_strong,
        slices_other_beam_num_particles=N,
        slices_other_beam_zeta_center=z,
        **{f"slices_other_beam_{k}_center": v for k, v in cen.items()},
        **{f"slices_other_beam_Sigma_{k}": v for k, v in S.items()},
    )

    rng = np.random.default_rng(42)
    n = 200
    p = xt.Particles(
        p0c=p0c,
        mass0=mass0,
        q0=q_weak,
        x=rng.normal(0, 2 * sx, n),
        px=rng.normal(0, spx, n),
        y=rng.normal(0, 2 * sy, n),
        py=rng.normal(0, spy, n),
        zeta=rng.normal(0, 4e-3, n),
        delta=rng.normal(0, 1e-3, n),
    )
    beta0 = p.beta0[0]
    inp = np.column_stack([p.x, p.px, p.y, p.py, p.zeta, p.pzeta]).copy()

    xs_el.track(p)
    ref = np.column_stack([p.x, p.px, p.y, p.py, p.zeta, p.pzeta])

    bb = elements.BeamBeam3D(
        phi=phi,
        alpha=alpha,
        other_beam_charge_qe=q_strong,
        slices_num_particles=list(N),
        slices_z=list(z),
        **{f"slices_{k}": list(v) for k, v in cen.items()},
        **{f"slices_Sigma_{k}": list(v) for k, v in S.items()},
    )
    kin_energy_MeV = (np.sqrt(p0c**2 + mass0**2) - mass0) * 1e-6
    out, refinfo = track(
        None,
        kin_energy_MeV,
        bb,
        inp[:, 0],
        inp[:, 1],
        inp[:, 2],
        inp[:, 3],
        -inp[:, 4] / beta0,  # zeta -> t
        -beta0 * inp[:, 5],  # pzeta -> pt
        charge_qe=q_weak,
        mass_MeV=mass0 * 1e-6,
    )
    assert refinfo["beta"] == pytest.approx(beta0, rel=1e-14)

    ix = out.copy()
    ix[:, 4] = -beta0 * out[:, 4]  # t -> zeta
    ix[:, 5] = -out[:, 5] / beta0  # pt -> pzeta

    for j, name in enumerate(["x", "px", "y", "py", "zeta", "pzeta"]):
        kick = np.max(np.abs(ref[:, j] - inp[:, j]))
        diff = np.max(np.abs(ix[:, j] - ref[:, j]))
        if name == "zeta":
            # the kick does not change zeta; only rounding in the boost
            assert diff < 1e-16 * max(np.max(np.abs(ref[:, j])), 1.0), name
        else:
            assert kick > 0, name
            assert diff <= XSUITE_KICK_RTOL * kick, (name, diff, kick)


def make_element(**overrides):
    kwargs = dict(
        phi=0.015,
        alpha=0.1,
        other_beam_charge_qe=-1.0,
        slices_num_particles=[1e10, 3e10, 1e10],
        slices_z=[2e-3, 0.0, -2e-3],
        slices_x=[1e-7, 0.0, -1e-7],
        slices_Sigma_11=[1e-10] * 3,
        slices_Sigma_13=[1e-13] * 3,
        slices_Sigma_22=[1e-8] * 3,
        slices_Sigma_33=[1e-14] * 3,
        slices_Sigma_44=[1e-8] * 3,
        shift=[1e-7, 0.0, 0.0, 0.0, 0.0, 0.0],
        post_subtract=[0.0, 1e-9, 0.0, 0.0, 0.0, 0.0],
        scale_strength=0.5,
        name="ip1",
    )
    kwargs.update(overrides)
    return elements.BeamBeam3D(**kwargs)


def test_to_dict_roundtrip_and_copy():
    bb = make_element()
    d = bb.to_dict()
    assert d["type"] == "BeamBeam3D"
    assert d["slices_Sigma_12"] == [0.0, 0.0, 0.0]  # optional arrays default to zeros
    assert d["post_subtract"][1] == pytest.approx(1e-9)  # stored unscaled

    cls = getattr(elements, d.pop("type"))
    assert issubclass(cls, elements.mixin.Thin)
    del d["ds"]
    bb2 = cls(**d)
    assert bb2.to_dict() == bb.to_dict()
    assert bb2 == bb

    bb3 = bb.copy(name="ip2")
    assert bb3.name == "ip2"
    assert bb3.n_slices == 3
    assert bb3.phi == pytest.approx(0.015)


def test_no_kick_without_strong_beam():
    """Zero strength: only the boost and inverse boost act, which cancel"""
    bb = make_element(scale_strength=0.0, shift=[0.0] * 6, post_subtract=[0.0] * 6)
    rng = np.random.default_rng(7)
    n = 20
    inp = [rng.normal(0, s, n) for s in (1e-5, 1e-4, 1e-7, 1e-4, 3e-3, 1e-3)]
    out, _ = track("positron", 45.6e3, bb, *inp)
    np.testing.assert_allclose(out, np.column_stack(inp), rtol=1e-12, atol=1e-18)


@pytest.mark.parametrize(
    "overrides, match",
    [
        (dict(slices_z=[-2e-3, 0.0, 2e-3]), "sorted head to tail"),
        (dict(slices_Sigma_22=[1e-8] * 2), "same length"),
        (dict(slices_num_particles=[], slices_z=[], slices_x=[]), "at least one"),
        (dict(shift=[0.0] * 4), "6 entries"),
    ],
    ids=["unsorted", "length_mismatch", "empty", "shift_length"],
)
def test_invalid_input(overrides, match):
    if "slices_num_particles" in overrides:
        overrides.update(
            slices_Sigma_11=[],
            slices_Sigma_13=[],
            slices_Sigma_22=[],
            slices_Sigma_33=[],
            slices_Sigma_44=[],
        )
    with pytest.raises(ValueError, match=match):
        make_element(**overrides)


# ----------------------------------------------------------------------
# Gaussian strong bunch, sliced internally (port of the Xfields TempSlicer)
# ----------------------------------------------------------------------

SLICING_MODES = ["unibin", "unicharge", "shatilov"]


@pytest.mark.parametrize("mode", SLICING_MODES)
@pytest.mark.parametrize("n_slices", [1, 2, 5, 10, 11, 100])
def test_gaussian_slicing_properties(mode, n_slices):
    g = elements.BeamBeam3D.gaussian_slicing(n_slices, mode, sigma_z=2.0)
    z, w, edges = (np.array(g[k]) for k in ("z", "weights", "edges"))
    assert len(z) == len(w) == n_slices
    assert len(edges) == n_slices + 1
    assert np.sum(w) == pytest.approx(1.0, rel=1e-14)
    assert np.all(w > 0)
    # head first, symmetric about the bunch center
    assert np.all(np.diff(z) < 0)
    assert np.all(np.diff(edges) < 0)
    np.testing.assert_allclose(z, -z[::-1], rtol=0, atol=1e-14)
    np.testing.assert_allclose(w, w[::-1], rtol=1e-13, atol=0)
    if mode == "unicharge":
        np.testing.assert_allclose(w, 1.0 / n_slices, rtol=1e-14)
    if mode in ("unicharge", "shatilov"):
        # slices span +-5 sigma_z; each center is the center of charge of its bin
        assert edges[0] == pytest.approx(10.0) and edges[-1] == pytest.approx(-10.0)
        assert np.all((z < edges[:-1]) & (z > edges[1:]))


@pytest.mark.parametrize("mode", SLICING_MODES)
@pytest.mark.parametrize("n_slices", [2, 3, 5, 10, 11, 50, 101, 300])
def test_gaussian_slicing_vs_xfields(mode, n_slices):
    """Slice centers, weights and edges equal those of the Xfields TempSlicer"""
    xf = pytest.importorskip("xfields")

    sigma_z = 0.015
    g = elements.BeamBeam3D.gaussian_slicing(n_slices, mode, sigma_z=sigma_z)
    ts = xf.TempSlicer(n_slices=n_slices, sigma_z=sigma_z, mode=mode)

    # many slices: bin edges reach far into the tails, where erfinv amplifies rounding
    tol = 1e-14 if n_slices <= 11 else 1e-11
    np.testing.assert_allclose(g["z"], ts.bin_centers, rtol=0, atol=tol * sigma_z)
    np.testing.assert_allclose(g["edges"], ts.bin_edges, rtol=0, atol=tol * sigma_z)
    np.testing.assert_allclose(g["weights"], ts.bin_weights, rtol=0, atol=tol)


def sliced_element(**overrides):
    kwargs = dict(
        phi=0.015,
        alpha=0.2,
        other_beam_charge_qe=-1.0,
        num_particles=2.0e11,
        sigma_z=1.5e-2,
        n_slices=11,
        slicing_mode="shatilov",
        slices_Sigma_11=1e-10,
        slices_Sigma_13=2e-14,
        slices_Sigma_22=1e-8,
        slices_Sigma_33=2.5e-15,
        slices_Sigma_44=1e-8,
        name="ip_sliced",
    )
    kwargs.update(overrides)
    return elements.BeamBeam3D(**kwargs)


@pytest.mark.parametrize("mode", SLICING_MODES)
def test_sliced_bunch_equals_explicit_slices(mode):
    """The internal slicing gives the same element as the slices passed explicitly"""
    bb = sliced_element(slicing_mode=mode)
    assert bb.slicing_mode == mode
    assert bb.sigma_z == pytest.approx(1.5e-2)
    assert bb.num_particles == pytest.approx(2.0e11)
    assert bb.n_slices == 11

    g = elements.BeamBeam3D.gaussian_slicing(11, mode, sigma_z=1.5e-2)
    np.testing.assert_allclose(bb.slice_z, g["z"], rtol=1e-15, atol=0)
    np.testing.assert_allclose(
        bb.slice_num_particles, 2.0e11 * np.array(g["weights"]), rtol=1e-15
    )

    explicit = sliced_element(
        num_particles=None,
        sigma_z=None,
        n_slices=None,
        slicing_mode=None,
        slices_num_particles=bb.slice_num_particles,
        slices_z=bb.slice_z,
    )
    assert explicit.slicing_mode is None and explicit.sigma_z is None

    rng = np.random.default_rng(3)
    n = 50
    inp = [rng.normal(0, s, n) for s in (2e-5, 1e-4, 1e-7, 1e-4, 1e-2, 1e-3)]
    out_sliced, _ = track("positron", 45.6e3, bb, *inp)
    out_explicit, _ = track("positron", 45.6e3, explicit, *inp)
    np.testing.assert_array_equal(out_sliced, out_explicit)


def test_sliced_bunch_to_dict_roundtrip():
    bb = sliced_element()
    d = bb.to_dict()
    assert d["slices_num_particles"] is None and d["slices_z"] is None
    assert d["num_particles"] == pytest.approx(2.0e11)
    assert d["sigma_z"] == pytest.approx(1.5e-2)
    assert d["n_slices"] == 11
    assert d["slicing_mode"] == "shatilov"
    assert d["slices_Sigma_11"] == pytest.approx(
        [1e-10] * 11
    )  # one number -> all slices

    cls = getattr(elements, d.pop("type"))
    del d["ds"]
    bb2 = cls(**d)
    assert bb2 == bb
    assert bb2.slicing_mode == "shatilov"
    assert bb.copy(name="ip2").slice_z == bb.slice_z

    # explicitly given slices serialize without slicing parameters
    d = make_element().to_dict()
    assert all(
        d[k] is None for k in ("num_particles", "sigma_z", "n_slices", "slicing_mode")
    )


@pytest.mark.parametrize(
    "overrides, match",
    [
        (dict(slicing_mode="unibni"), "unknown slicing_mode"),
        (dict(n_slices=None), "needed to slice"),
        (dict(slices_z=[0.0], slices_num_particles=[1e10]), "either"),
        (dict(sigma_z=0.0), "sigma_z .* positive"),
        (dict(n_slices=0), "positive integer"),
        (dict(slices_Sigma_22=[1e-8] * 3), "same length"),
    ],
    ids=[
        "unknown_mode",
        "missing_n_slices",
        "both_given",
        "sigma_z",
        "n_slices",
        "length",
    ],
)
def test_sliced_bunch_invalid_input(overrides, match):
    with pytest.raises(ValueError, match=match):
        sliced_element(**overrides)


def test_no_strong_bunch_given():
    with pytest.raises(ValueError, match="either"):
        elements.BeamBeam3D(
            phi=0.0,
            other_beam_charge_qe=1.0,
            slices_Sigma_11=1e-10,
            slices_Sigma_22=1e-8,
            slices_Sigma_33=1e-10,
            slices_Sigma_44=1e-8,
        )


@pytest.mark.parametrize("mode", SLICING_MODES)
def test_compare_xsuite_sliced(mode):
    """Xfields with its TempSlicer vs. ImpactX with the internal slicing: both codes slice
    the strong bunch themselves"""
    xf = pytest.importorskip("xfields")
    xt = pytest.importorskip("xtrack")

    p0c, mass0 = 45.6e9, 0.51099895000e6
    N, sigma_z, n_slices, phi = 2.0e11, 1.5e-2, 31, 0.015
    sx, spx, sy, spy = 9e-6, 9e-5, 4e-8, 6e-5
    sig = {"11": sx**2, "22": spx**2, "33": sy**2, "44": spy**2, "13": 0.2 * sx * sy}
    for k in ("12", "14", "23", "24", "34"):
        sig.setdefault(k, 0.0)

    ts = xf.TempSlicer(n_slices=n_slices, sigma_z=sigma_z, mode=mode)
    xs_el = xf.BeamBeamBiGaussian3D(
        phi=phi,
        alpha=0.0,
        other_beam_q0=-1.0,
        slices_other_beam_num_particles=ts.bin_weights * N,
        slices_other_beam_zeta_center=ts.bin_centers,
        **{
            f"slices_other_beam_Sigma_{k}": np.full(n_slices, v) for k, v in sig.items()
        },
    )

    rng = np.random.default_rng(11)
    n = 200
    p = xt.Particles(
        p0c=p0c,
        mass0=mass0,
        q0=1.0,
        x=rng.normal(0, 2 * sx, n),
        px=rng.normal(0, spx, n),
        y=rng.normal(0, 2 * sy, n),
        py=rng.normal(0, spy, n),
        zeta=rng.normal(0, sigma_z, n),
        delta=rng.normal(0, 1e-3, n),
    )
    beta0 = p.beta0[0]
    inp = np.column_stack([p.x, p.px, p.y, p.py, p.zeta, p.pzeta]).copy()
    xs_el.track(p)
    ref = np.column_stack([p.x, p.px, p.y, p.py, p.zeta, p.pzeta])

    bb = elements.BeamBeam3D(
        phi=phi,
        other_beam_charge_qe=-1.0,
        num_particles=N,
        sigma_z=sigma_z,
        n_slices=n_slices,
        slicing_mode=mode,
        **{f"slices_Sigma_{k}": v for k, v in sig.items()},
    )
    kin_energy_MeV = (np.sqrt(p0c**2 + mass0**2) - mass0) * 1e-6
    out, _ = track(
        None,
        kin_energy_MeV,
        bb,
        inp[:, 0],
        inp[:, 1],
        inp[:, 2],
        inp[:, 3],
        -inp[:, 4] / beta0,
        -beta0 * inp[:, 5],
        charge_qe=1.0,
        mass_MeV=mass0 * 1e-6,
    )
    ix = out.copy()
    ix[:, 4] = -beta0 * out[:, 4]
    ix[:, 5] = -out[:, 5] / beta0
    for j, name in enumerate(["x", "px", "y", "py", "zeta", "pzeta"]):
        kick = np.max(np.abs(ref[:, j] - inp[:, j]))
        diff = np.max(np.abs(ix[:, j] - ref[:, j]))
        if name == "zeta":
            assert diff < 1e-16 * max(np.max(np.abs(ref[:, j])), 1.0), name
        else:
            assert kick > 0, name
            assert diff <= XSUITE_KICK_RTOL * kick, (name, diff, kick)


# ----------------------------------------------------------------------
# Luminosity (flag_luminosity), as computed by the Xfields element
# ----------------------------------------------------------------------


def make_sim():
    sim = ImpactX()
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.spin = False
    sim.init_grids()
    return sim


def add_particles(sim, species, kin_energy_MeV, x, px, y, py, t, pt, n_real):
    """Add particles that represent n_real particles in total (equal weights)"""
    beam = sim.beam
    beam.ref.set_species(species).set_kin_energy_MeV(kin_energy_MeV)
    qm_eev = beam.ref.charge_qe / (beam.ref.mass_MeV * 1.0e6)
    arr = [np.ascontiguousarray(v, dtype=np.float64) for v in (x, y, t, px, py, pt)]
    beam.add_n_particles(*arr, qm_eev, n_real * Q_E * abs(beam.ref.charge_qe))


def phase_space(sim):
    df = sim.beam.to_df(local=True).reset_index(drop=True).sort_values("idcpu")
    cols = [
        "position_x",
        "momentum_x",
        "position_y",
        "momentum_y",
        "position_t",
        "momentum_t",
    ]
    return df[cols].to_numpy(), df["weighting"].to_numpy()


def head_on_single_slice(flag_luminosity=True):
    sx, sy = 3.0e-6, 2.0e-7
    return (
        elements.BeamBeam3D(
            phi=0.0,
            other_beam_charge_qe=1.0,
            **single_slice(sx, sy),
            flag_luminosity=flag_luminosity,
        ),
        sx,
        sy,
    )


def test_luminosity_exact_single_slice():
    """Head-on, one strong slice, particles at the collision point (t = 0): the luminosity
    is exactly sum_i w_i N rho(x_i, y_i), with rho the normalized density of the slice."""
    bb, sx, sy = head_on_single_slice()
    x, y = transverse_grid(sx, sy)
    zero = np.zeros_like(x)
    n_real = 4.0e10

    sim = make_sim()
    try:
        add_particles(sim, "electron", 45.6e3, x, zero, y, zero, zero, zero, n_real)
        _, w = phase_space(sim)
        np.testing.assert_allclose(w, n_real / len(x), rtol=1e-12)

        rho = np.exp(-(x**2) / (2 * sx**2) - y**2 / (2 * sy**2)) / (2 * np.pi * sx * sy)
        expected = np.sum(w * 1.0e11 * rho)

        assert bb.compute_luminosity(sim.beam) == pytest.approx(expected, rel=1e-12)
        bb.push(sim.beam)
        assert bb.luminosity == pytest.approx([expected], rel=1e-12)
    finally:
        sim.finalize()


def test_luminosity_recording():
    bb, sx, sy = head_on_single_slice(flag_luminosity=False)
    assert bb.flag_luminosity is False
    rng = np.random.default_rng(5)
    n = 100
    inp = [rng.normal(0, s, n) for s in (sx, 1e-4, sy, 1e-4, 1e-3, 1e-3)]

    sim = make_sim()
    try:
        add_particles(sim, "electron", 45.6e3, *inp, 1.0e11)

        # off by default: nothing recorded
        bb.push(sim.beam)
        assert bb.luminosity == []

        # compute_luminosity neither pushes nor records
        before, _ = phase_space(sim)
        lumi = bb.compute_luminosity(sim.beam)
        after, _ = phase_space(sim)
        np.testing.assert_array_equal(before, after)
        assert lumi > 0 and bb.luminosity == []

        # one entry per push, from the particles entering the element
        bb.flag_luminosity = True
        bb.push(sim.beam, step=7, period=3)
        assert bb.luminosity == pytest.approx([lumi], rel=1e-14)
        assert bb.luminosity_step == [7] and bb.luminosity_period == [3]
        bb.push(sim.beam, step=8, period=4)
        assert len(bb.luminosity) == 2 and bb.luminosity_period == [3, 4]

        bb.clear_luminosity()
        assert (
            bb.luminosity == []
            and bb.luminosity_step == []
            and bb.luminosity_period == []
        )

        # recorded during lattice tracking, on the element object in the lattice
        sim.lattice.append(bb)
        sim.track_particles()
        assert len(bb.luminosity) == 1 and bb.luminosity[0] > 0
    finally:
        sim.finalize()


def test_luminosity_skips_lost_particles():
    """Particles lost in an aperture before the collision do not contribute"""
    bb, sx, sy = head_on_single_slice()
    x, y = transverse_grid(sx, sy)
    zero = np.zeros_like(x)
    n_real = 4.0e10
    w = n_real / len(x)
    half_aperture = 2.0 * sx

    sim = make_sim()
    try:
        add_particles(sim, "electron", 45.6e3, x, zero, y, zero, zero, zero, n_real)
        sim.lattice.extend(
            [
                elements.Aperture(
                    aperture_x=half_aperture, aperture_y=1.0, shape="rectangular"
                ),
                bb,
            ]
        )
        sim.track_particles()

        kept = np.abs(x) <= half_aperture
        assert 0 < np.count_nonzero(kept) < len(x)
        rho = np.exp(-(x**2) / (2 * sx**2) - y**2 / (2 * sy**2)) / (2 * np.pi * sx * sy)
        expected = np.sum(w * 1.0e11 * rho[kept])
        assert bb.luminosity == pytest.approx([expected], rel=1e-12)
    finally:
        sim.finalize()


def lumi_ip(beam_1, beam_2):
    """Analytic luminosity per bunch crossing [1/m^2] of two Gaussian bunches

    Crossing at half angle phi in the horizontal plane, without hourglass effect and pinch.
    Every beam has its own Piwinski angle and effective horizontal size; for symmetric
    beams, pass the same parameters twice.

    Each beam: dict with bunch_intensity, sigma_x, sigma_y, sigma_z [m] and phi [rad].
    """

    def sigma_x_eff(b):
        piwi = b["sigma_z"] / b["sigma_x"] * np.tan(b["phi"])
        return b["sigma_x"] * np.sqrt(1 + piwi**2)

    return (
        beam_1["bunch_intensity"]
        * beam_2["bunch_intensity"]
        / (
            2
            * np.pi
            * np.hypot(sigma_x_eff(beam_1), sigma_x_eff(beam_2))
            * np.hypot(beam_1["sigma_y"], beam_2["sigma_y"])
        )
    )


def test_lumi_ip_formula():
    """The analytic formula: symmetric limit, asymmetric beams, head-on limit"""
    N, sx, sy, sz, phi = 2.0e11, 1.0e-5, 5.0e-8, 1.0e-2, 15e-3
    beam = dict(bunch_intensity=N, sigma_x=sx, sigma_y=sy, sigma_z=sz, phi=phi)

    # identical beams: N^2 / (4 pi sigma_x sigma_y sqrt(1 + piwi^2))
    piwi = sz / sx * np.tan(phi)
    expected = N**2 / (4 * np.pi * sx * sy * np.sqrt(1 + piwi**2))
    assert lumi_ip(beam, beam) == pytest.approx(expected, rel=1e-14)

    # head-on: N1 N2 / (2 pi Sigma_x Sigma_y)
    b1 = dict(beam, phi=0.0)
    b2 = dict(b1, bunch_intensity=1.5e11, sigma_x=2.0e-5, sigma_y=1.0e-7)
    expected = N * 1.5e11 / (2 * np.pi * np.hypot(sx, 2.0e-5) * np.hypot(sy, 1.0e-7))
    assert lumi_ip(b1, b2) == pytest.approx(expected, rel=1e-14)

    # asymmetric beams: symmetric in the two beams, and both enter
    b2 = dict(beam, bunch_intensity=1.5e11, sigma_x=2.0e-5, sigma_z=5e-3)
    assert lumi_ip(beam, b2) == pytest.approx(lumi_ip(b2, beam), rel=1e-15)
    assert lumi_ip(beam, b2) != pytest.approx(lumi_ip(beam, beam), rel=1e-3)


@pytest.mark.parametrize("case", ["ttbar_xfields_test", "coupled_tilted"])
def test_luminosity_vs_xsuite(case):
    """Luminosity per bunch crossing, Xfields lumitable vs. ImpactX, same particles.

    The ttbar case is the one of the Xfields test (tests/test_lumi.py). As is, the codes
    agree to ~1e-9 (the kicks of the slices before move the particles, and the kicks differ
    by the ratio of the physical constants); with the constants matched, to rounding.
    """
    xf = pytest.importorskip("xfields")
    xt = pytest.importorskip("xtrack")

    N, p0c, mass0, phi = 2.3e11, 182.5e9, 0.51099895000e6, 15e-3
    ex, ey, bx, by = 1.46e-9, 2.9e-12, 1.0, 1.6e-3
    sz, sd, n_slices, n = 2.54e-3, 1.92e-3, 100, 10_000
    sig = {"11": ex * bx, "22": ex / bx, "33": ey * by, "44": ey / by}
    for k in ("12", "13", "14", "23", "24", "34"):
        sig[k] = 0.0
    alpha = 0.0
    if case == "coupled_tilted":
        alpha = 0.4
        sig["13"] = 0.3 * np.sqrt(sig["11"] * sig["33"])
        sig["24"] = 0.1 * np.sqrt(sig["22"] * sig["44"])
        sig["12"] = -0.2 * np.sqrt(sig["11"] * sig["22"])

    rng = np.random.default_rng(2024)
    coords = dict(
        x=np.sqrt(ex * bx) * rng.standard_normal(n),
        px=np.sqrt(ex / bx) * rng.standard_normal(n),
        y=np.sqrt(ey * by) * rng.standard_normal(n),
        py=np.sqrt(ey / by) * rng.standard_normal(n),
        zeta=sz * rng.standard_normal(n),
        delta=sd * rng.standard_normal(n),
    )

    # Xsuite: lumitable of BeamBeamBiGaussian3D
    p = xt.Particles(q0=-1, p0c=p0c, mass0=mass0, weight=N / n, **coords)
    initial = np.column_stack([p.x, p.px, p.y, p.py, p.zeta, p.pzeta]).copy()
    beta0 = p.beta0[0]
    slicer = xf.TempSlicer(n_slices=n_slices, sigma_z=sz, mode="unicharge")
    xs_el = xf.BeamBeamBiGaussian3D(
        other_beam_q0=1,
        phi=phi,
        alpha=alpha,
        slices_other_beam_num_particles=slicer.bin_weights * N,
        slices_other_beam_zeta_center=slicer.bin_centers,
        **{
            f"slices_other_beam_Sigma_{k}": np.full(n_slices, v) for k, v in sig.items()
        },
        flag_luminosity=1,
    )
    line = xt.Line(elements=[xs_el])
    line.build_tracker()
    record = line.start_internal_logging_for_elements_of_type(
        xf.BeamBeamBiGaussian3D,
        capacity={"beamstrahlungtable": 0, "bhabhatable": 0, "lumitable": 1},
    )
    line.track(p, num_turns=1)
    line.stop_internal_logging_for_elements_of_type(xf.BeamBeamBiGaussian3D)
    lumi_xsuite = record.lumitable.luminosity[0]

    # ImpactX, same particles; strong bunch sliced by the element
    ratio_constants = (1.602176634e-19 / 1.60217662e-19) * (
        8.854187817620e-12 / 8.8541878188e-12
    )
    kin_energy_MeV = (np.sqrt(p0c**2 + mass0**2) - mass0) * 1e-6
    sim = make_sim()
    try:
        beam = sim.beam
        beam.ref.set_charge_qe(-1.0).set_mass_MeV(mass0 * 1e-6).set_kin_energy_MeV(
            kin_energy_MeV
        )
        x, px, y, py, zeta, pzeta = initial.T
        qm_eev = beam.ref.charge_qe / (beam.ref.mass_MeV * 1.0e6)
        arr = (x, y, -zeta / beta0, px, py, -beta0 * pzeta)
        beam.add_n_particles(*[np.ascontiguousarray(v) for v in arr], qm_eev, N * Q_E)

        lumi = {}
        for label, scale in [
            ("as is", 1.0),
            ("constants matched", 1.0 / ratio_constants),
        ]:
            bb = elements.BeamBeam3D(
                phi=phi,
                alpha=alpha,
                other_beam_charge_qe=1.0,
                num_particles=N,
                sigma_z=sz,
                n_slices=n_slices,
                slicing_mode="unicharge",
                **{f"slices_Sigma_{k}": v for k, v in sig.items()},
                scale_strength=scale,
            )
            lumi[label] = bb.compute_luminosity(beam)
    finally:
        sim.finalize()

    assert lumi["as is"] == pytest.approx(lumi_xsuite, rel=1e-8)
    assert lumi["constants matched"] == pytest.approx(lumi_xsuite, rel=1e-11)

    if case == "ttbar_xfields_test":
        # as in the Xfields test: within 15% of the analytic estimate with Piwinski angle;
        # symmetric beams: the same parameters for both
        beam = dict(
            bunch_intensity=N,
            sigma_x=np.sqrt(sig["11"]),
            sigma_y=np.sqrt(sig["33"]),
            sigma_z=sz,
            phi=phi,
        )
        assert lumi["as is"] == pytest.approx(lumi_ip(beam, beam), rel=0.15)


# ----------------------------------------------------------------------
# Inputs file (type = beam_beam_3d)
# ----------------------------------------------------------------------


def element_from_inputs(sim, tmp_path, name, lines):
    """Build the lattice from an inputs file with one BeamBeam3D element"""
    inputs = tmp_path / f"{name}.in"
    inputs.write_text(
        f"lattice.elements = {name}\n"
        f"{name}.type = beam_beam_3d\n" + "".join(f"{name}.{line}\n" for line in lines)
    )
    sim.load_inputs_file(str(inputs))
    sim.init_lattice_elements_from_inputs()
    assert len(sim.lattice) == 1
    return sim.lattice[0]


def same_tracking(sim, bb_a, bb_b):
    """Push the same particles through two elements, return both results"""
    rng = np.random.default_rng(21)
    n = 50
    inp = [rng.normal(0, s, n) for s in (2e-5, 1e-4, 1e-7, 1e-4, 1e-2, 1e-3)]
    out = []
    for bb in (bb_a, bb_b):
        sim.beam.clear_particles()
        add_particles(sim, "positron", 45.6e3, *inp, 1.0e11)
        bb.push(sim.beam)
        out.append(phase_space(sim)[0])
    return out


def test_inputs_file_gaussian_slicing(tmp_path):
    """Gaussian strong bunch with internal slicing, math expressions in the values"""
    sim = make_sim()
    try:
        bb_in = element_from_inputs(
            sim,
            tmp_path,
            "ip_gauss",
            [
                "phi = 15e-3",
                "alpha = 0.2",
                "other_beam_charge_qe = -1",
                "num_particles = 2.0e11",
                "sigma_z = 15.0e-3",
                "n_slices = 11",
                "slicing_mode = shatilov",
                "slices_Sigma_11 = 0.72e-9 * 0.09",
                "slices_Sigma_22 = 0.72e-9 / 0.09",
                "slices_Sigma_33 = 2.0e-12 * 0.7e-3",
                "slices_Sigma_44 = 2.0e-12 / 0.7e-3",
                "slices_Sigma_13 = 1e-14",
                "slices_y = 1e-9",
                "shift = 1e-7 0 0 0 0 0",
                "scale_strength = 0.5",
                "flag_luminosity = 1",
            ],
        )
        bb_py = elements.BeamBeam3D(
            phi=15e-3,
            alpha=0.2,
            other_beam_charge_qe=-1.0,
            num_particles=2.0e11,
            sigma_z=15.0e-3,
            n_slices=11,
            slicing_mode="shatilov",
            slices_Sigma_11=0.72e-9 * 0.09,
            slices_Sigma_22=0.72e-9 / 0.09,
            slices_Sigma_33=2.0e-12 * 0.7e-3,
            slices_Sigma_44=2.0e-12 / 0.7e-3,
            slices_Sigma_13=1e-14,
            slices_y=1e-9,
            shift=[1e-7, 0, 0, 0, 0, 0],
            scale_strength=0.5,
            flag_luminosity=True,
            name="ip_gauss",
        )
        assert isinstance(bb_in, elements.BeamBeam3D)
        assert bb_in.slicing_mode == "shatilov" and bb_in.n_slices == 11
        d_in, d_py = bb_in.to_dict(), bb_py.to_dict()
        assert d_in.keys() == d_py.keys()
        for k in d_py:
            if isinstance(d_py[k], float) or (isinstance(d_py[k], list) and d_py[k]):
                assert d_in[k] == pytest.approx(d_py[k], rel=1e-15, abs=0), k
            else:
                assert d_in[k] == d_py[k], k

        out_in, out_py = same_tracking(sim, bb_in, bb_py)
        np.testing.assert_array_equal(out_in, out_py)
    finally:
        sim.finalize()


def test_inputs_file_explicit_slices(tmp_path):
    """Explicit slices: per-slice arrays and one value for all slices"""
    sim = make_sim()
    try:
        bb_in = element_from_inputs(
            sim,
            tmp_path,
            "ip_explicit",
            [
                "phi = 0.0",
                "other_beam_charge_qe = 1",
                "slices_num_particles = 1e10 3e10 1e10",
                "slices_z = 2e-3 0 -2e-3",
                "slices_x = 1e-7 0 -1e-7",
                "slices_Sigma_11 = 1e-10",
                "slices_Sigma_22 = 1e-8 1.1e-8 1.2e-8",
                "slices_Sigma_33 = 1e-14",
                # an expression with as many tokens as slices is still one expression
                "slices_Sigma_44 = 1e-4 * 1e-4",
            ],
        )
        assert bb_in.slicing_mode is None and bb_in.n_slices == 3
        assert bb_in.to_dict()["slices_Sigma_44"] == pytest.approx([1e-8] * 3)
        assert bb_in.slice_z == pytest.approx([2e-3, 0.0, -2e-3])
        assert bb_in.slice_num_particles == pytest.approx([1e10, 3e10, 1e10])
        assert bb_in.flag_luminosity is False

        bb_py = elements.BeamBeam3D(
            phi=0.0,
            other_beam_charge_qe=1.0,
            slices_num_particles=[1e10, 3e10, 1e10],
            slices_z=[2e-3, 0.0, -2e-3],
            slices_x=[1e-7, 0.0, -1e-7],
            slices_Sigma_11=1e-10,
            slices_Sigma_22=[1e-8, 1.1e-8, 1.2e-8],
            slices_Sigma_33=1e-14,
            slices_Sigma_44=1e-8,
        )
        out_in, out_py = same_tracking(sim, bb_in, bb_py)
        np.testing.assert_array_equal(out_in, out_py)
    finally:
        sim.finalize()


def test_inputs_file_luminosity_is_printed(tmp_path, capfd):
    """An element from an inputs file prints its luminosity: no other access to it"""
    sim = make_sim()
    try:
        bb = element_from_inputs(
            sim,
            tmp_path,
            "ip_lumi",
            [
                "phi = 0.0",
                "other_beam_charge_qe = 1",
                "num_particles = 1e11",
                "sigma_z = 1e-3",
                "n_slices = 4",
                "slices_Sigma_11 = 1e-10",
                "slices_Sigma_22 = 1e-8",
                "slices_Sigma_33 = 1e-12",
                "slices_Sigma_44 = 1e-8",
                "flag_luminosity = true",
            ],
        )
        rng = np.random.default_rng(4)
        inp = [rng.normal(0, s, 100) for s in (1e-5, 1e-4, 1e-6, 1e-4, 1e-3, 1e-3)]
        add_particles(sim, "electron", 45.6e3, *inp, 1.0e11)
        capfd.readouterr()
        sim.track_particles()
        printed = capfd.readouterr().out

        assert len(bb.luminosity) == 1 and bb.luminosity[0] > 0
        lines = [
            ln for ln in printed.splitlines() if ln.startswith("BeamBeam3D ip_lumi:")
        ]
        assert len(lines) == 1, printed
        assert float(lines[0].split("=")[1].split()[0]) == pytest.approx(
            bb.luminosity[0], rel=1e-9
        )

        # Python-built elements do not print
        bb_py = elements.BeamBeam3D(**_kwargs(bb))
        bb_py.push(sim.beam)
        assert "BeamBeam3D" not in capfd.readouterr().out
        assert len(bb_py.luminosity) == 1
    finally:
        sim.finalize()


def _kwargs(bb):
    """Constructor keywords of an element from its dict"""
    d = bb.to_dict()
    del d["type"], d["ds"]
    return d


@pytest.mark.parametrize(
    "lines, match",
    [
        (
            ["num_particles = 1e11", "sigma_z = 1e-3", "n_slices = 3", "slices_z = 0"],
            "either",
        ),
        (["slices_Sigma_33 = 1e-12"], "either"),
        (
            [
                "num_particles = 1e11",
                "sigma_z = 1e-3",
                "n_slices = 3",
                "slicing_mode = foo",
            ],
            "unknown slicing mode",
        ),
        (
            ["num_particles = 1e11", "sigma_z = 1e-3", "n_slices = 3"],
            "slices_Sigma_33 is required",
        ),
        (
            [
                "num_particles = 1e11",
                "sigma_z = 1e-3",
                "n_slices = 3",
                "slices_x = 1e-8 2e-8",
            ],
            "one value or one value per slice",
        ),
    ],
    ids=["both_given", "none_given", "unknown_mode", "missing_sigma", "wrong_length"],
)
def test_inputs_file_invalid(tmp_path, lines, match):
    sim = make_sim()
    try:
        common = [
            "phi = 0.0",
            "other_beam_charge_qe = 1",
            "slices_Sigma_11 = 1e-10",
            "slices_Sigma_22 = 1e-8",
            "slices_Sigma_44 = 1e-8",
        ]
        if "slices_Sigma_33 = 1e-12" not in lines and "is required" not in match:
            common.append("slices_Sigma_33 = 1e-12")
        with pytest.raises(RuntimeError, match=match):
            element_from_inputs(
                sim, tmp_path, f"ip_bad_{abs(hash(tuple(lines)))}", common + lines
            )
    finally:
        sim.finalize()
