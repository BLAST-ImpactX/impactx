#!/usr/bin/env python3
#
# Copyright 2022-2026 The ImpactX Community
#
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-
"""
CSR, ISR and the short-range wakefield in an ExactCFbend, and the number of bins of each.

The beam sits on the reference orbit, with no transverse extent and no energy spread, and
crosses one element slice. The Strang split applies the collective kicks at the slice
midpoint, where every particle still has its initial t, and the bends keep pt: the final pt
is the collective kick alone, the same in every element that applies the same effects.
"""

import numpy as np
import pytest

from impactx import Config, ImpactX, elements

pytestmark = pytest.mark.skipif(
    not Config.have_fft, reason="CSR and short-range wakefields need FFT support"
)

ds = 1.0  # element length in m
rc = 10.0  # radius of curvature of the bends in m

# beam energy of the tests with ISR: the energy loss of 2e-5 is resolved in single precision
isr_energy_MeV = 5.0e3

# a short-range wake K0 exp(-sqrt(z / s0)) in V/(C m), tabulated from 0 to 1 cm
wake_separation = np.linspace(0.0, 0.01, 501)
wake_z = 4.30355e13 * np.exp(-np.sqrt(wake_separation / 1.75e-3))

# the CSR models: their wake values are at the bin edges and at the bin centers, respectively
csr_models = pytest.mark.parametrize("csr", ["Ultrarelativistic", "SteadyState"])

# kicks of the same physics agree to the rounding of the binned beam
rtol = 1.0e-4 if Config.precision == "SINGLE" else 1.0e-10


def _kicks(
    make_element,
    *,
    csr=False,
    isr=False,
    short_range_wakefields=False,
    csr_bins=150,
    wake_bins=150,
    kin_energy_MeV=230.0,
):
    """Final pt of each particle, after one slice of an element

    Every option is set in each call: algo options persist between simulations in a process.

    :param make_element: callable that takes the reference particle and returns the element
    :return: pt of each particle, in the order the particles were added
    """
    sim = ImpactX()
    try:
        sim.particle_shape = 2
        sim.space_charge = False
        sim.strang_split = True
        sim.csr = csr
        sim.isr = isr
        sim.short_range_wakefields = short_range_wakefields
        sim.csr_bins = csr_bins
        sim.wake_bins = wake_bins
        sim.diagnostics = False
        sim.slice_step_diagnostics = False
        sim.init_grids()

        ref = sim.beam.ref
        ref.set_species("electron").set_kin_energy_MeV(kin_energy_MeV)
        qm_eev = -1.0 / (ref.mass_MeV * 1.0e6)

        # a parabolic line density, 1e-10 C in total, on the reference orbit
        npart = 4000
        a = 1.7e-3
        t = np.linspace(-a, a, npart + 2)[1:-1]
        profile = 1.0 - (t / a) ** 2
        w = profile / profile.sum() * 1.0e-10 / 1.602176634e-19
        zeros = np.zeros_like(t)
        sim.beam.add_n_particles(zeros, zeros, t, zeros, zeros, zeros, qm_eev, w=w)

        sim.lattice.append(make_element(ref))
        sim.track_particles()

        df = sim.beam.to_df(local=True).reset_index(drop=True).sort_values("idcpu")
        return df["momentum_t"].to_numpy().astype(np.float64)
    finally:
        sim.finalize()


def _exact_cfbend(curvature, unit=0, **kwargs):
    """An ExactCFbend dipole with the curvature in 1/m, in the given unit of k_normal"""

    def make_element(ref):
        k0 = curvature * ref.rigidity_Tm if unit == 1 else curvature
        return elements.ExactCFbend(
            ds=ds, k_normal=[k0], k_skew=[0.0], unit=unit, nslice=1, **kwargs
        )

    return make_element


def _sbend(radius):
    return lambda ref: elements.Sbend(ds=ds, rc=radius, nslice=1)


def _assert_kicks_close(actual, desired):
    scale = np.max(np.abs(desired))
    assert scale > 0.0
    np.testing.assert_allclose(actual, desired, rtol=0.0, atol=rtol * scale)


@csr_models
@pytest.mark.parametrize("unit", [0, 1])
@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_exactcfbend_csr(sign, unit, csr):
    """CSR in an ExactCFbend kicks like CSR in an Sbend of the same radius of curvature"""
    pt_sbend = _kicks(_sbend(sign * rc), csr=csr)
    pt_cfbend = _kicks(_exact_cfbend(sign / rc, unit), csr=csr)

    _assert_kicks_close(pt_cfbend, pt_sbend)


def test_exactcfbend_isr():
    """ISR in an ExactCFbend acts like ISR in an Sbend of the same radius of curvature"""
    pt_sbend = _kicks(_sbend(rc), isr=True, kin_energy_MeV=isr_energy_MeV)
    pt_cfbend = _kicks(_exact_cfbend(1.0 / rc), isr=True, kin_energy_MeV=isr_energy_MeV)

    # 4000 particles with a relative spread of 0.6: statistical error of 1% each
    assert np.mean(pt_sbend) > 0.0
    assert np.mean(pt_cfbend) == pytest.approx(np.mean(pt_sbend), rel=0.05)


def test_exactcfbend_straight():
    """An ExactCFbend without a dipole field has a straight reference orbit: no CSR, no ISR"""

    def make_element(ref):
        return elements.ExactCFbend(
            ds=ds, k_normal=[0.0, 0.5], k_skew=[0.0, 0.0], nslice=1
        )

    pt = _kicks(
        make_element, csr="Ultrarelativistic", isr=True, kin_energy_MeV=isr_energy_MeV
    )

    assert np.all(pt == 0.0)


@csr_models
def test_csr_bins_independent_of_wake_bins(csr):
    """CSR bins the beam with csr_bins, whatever wake_bins is"""
    pt_coarse = _kicks(_sbend(rc), csr=csr, csr_bins=64, wake_bins=2)
    pt_fine = _kicks(_sbend(rc), csr=csr, csr_bins=64, wake_bins=300)
    pt_other = _kicks(_sbend(rc), csr=csr, csr_bins=40, wake_bins=300)

    _assert_kicks_close(pt_coarse, pt_fine)
    assert np.max(np.abs(pt_other - pt_fine)) > rtol * np.max(np.abs(pt_fine))


def test_wake_bins_independent_of_csr_bins():
    """The short-range wakefield bins the beam with wake_bins, whatever csr_bins is"""
    straight = _exact_cfbend(0.0, wake_separation=wake_separation, wake_z=wake_z)

    pt_coarse = _kicks(straight, short_range_wakefields=True, csr_bins=2, wake_bins=64)
    pt_fine = _kicks(straight, short_range_wakefields=True, csr_bins=300, wake_bins=64)
    pt_other = _kicks(straight, short_range_wakefields=True, csr_bins=300, wake_bins=40)

    _assert_kicks_close(pt_coarse, pt_fine)
    assert np.max(np.abs(pt_other - pt_fine)) > rtol * np.max(np.abs(pt_fine))


@csr_models
@pytest.mark.parametrize(
    "csr_bins, wake_bins",
    [
        pytest.param(48, 80, id="different-bins"),
        pytest.param(80, 80, id="equal-bins"),
    ],
)
def test_exactcfbend_csr_and_wake(csr, csr_bins, wake_bins):
    """In an element with CSR and a short-range wakefield, the kicks add up

    Each effect bins the beam with its own number of bins.
    """
    bend = _exact_cfbend(1.0 / rc, wake_separation=wake_separation, wake_z=wake_z)
    bins = {"csr_bins": csr_bins, "wake_bins": wake_bins}

    pt_csr = _kicks(bend, csr=csr, **bins)
    pt_wake = _kicks(bend, short_range_wakefields=True, **bins)
    pt_both = _kicks(bend, csr=csr, short_range_wakefields=True, **bins)

    # both effects act on this beam
    assert np.max(np.abs(pt_csr)) > 0.0
    assert np.max(np.abs(pt_wake)) > 0.0

    _assert_kicks_close(pt_both, pt_csr + pt_wake)
