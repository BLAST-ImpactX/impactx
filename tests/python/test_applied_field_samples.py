#!/usr/bin/env python3
#
# Copyright 2026 The ImpactX Community
#
# Authors: Axel Huebl
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

"""Samples of an AppliedField: arguments, grid, and openPMD files.

The physics of fields that are given by samples is tested in test_applied_field.py.
"""

import numpy as np
import pytest

from impactx import Config, ImpactX, elements

SINGLE = Config.precision == "SINGLE"
RTOL = 1.0e-6 if SINGLE else 1.0e-12

needs_openpmd = pytest.mark.skipif(
    not Config.have_openpmd, reason="needs openPMD support"
)


@pytest.fixture(scope="function")
def sim():
    sim = ImpactX()
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.init_grids()
    yield sim
    sim.finalize()


def random_samples(shape=(5, 6, 7)):
    """Arguments of an AppliedField, with two of three field components."""
    rng = np.random.default_rng(seed=1)
    return dict(
        ds=0.6,
        unit=1,
        xmin=-0.1,
        xmax=0.3,
        ymin=-0.2,
        ymax=0.3,
        bx=rng.normal(size=shape),
        bz=rng.normal(size=shape),
    )


def quad(**kwargs):
    """A quadrupole on a grid of 2 cm x 3 cm"""
    x, y = np.linspace(-0.01, 0.01, 4), np.linspace(-0.01, 0.02, 5)
    X, Y, _ = np.meshgrid(x, y, np.arange(4), indexing="ij")
    return elements.AppliedField(
        ds=0.2,
        xmin=x[0],
        xmax=x[-1],
        ymin=y[0],
        ymax=y[-1],
        bx=Y,
        by=X,
        **kwargs,
    )


@pytest.mark.parametrize("nslice", [1, 2])
def test_lost_particles(sim, nslice):
    """Particles that leave the grid are lost, all others are not."""
    particles = np.zeros((6, 6))
    particles[1, 0] = 0.011  # outside at the entrance
    particles[2, 1] = 0.021
    particles[3, 4] = -0.1  # leaves the grid in y
    particles[4, :2] = [-0.0099, 0.0199]  # in a corner
    particles[5, 0] = 1.0  # far away

    beam = sim.beam
    beam.ref.set_species("proton").set_kin_energy_MeV(250.0)
    beam.add_n_particles(*particles.T, beam.ref.qm_ratio_SI, 1.0e-12)
    beam.ref.sedge = beam.ref.s
    el = quad(nslice=nslice, bscale=0.01)
    for _ in range(nslice):
        el.push(beam)

    # lost particles stay in the container, flagged invalid
    idcpu = beam.to_df(local=True)["idcpu"].to_numpy(dtype=np.uint64)
    valid = (idcpu >> np.uint64(63)) == 1
    order = np.argsort(idcpu & np.uint64(2**63 - 1))
    np.testing.assert_array_equal(
        valid[order], [True, False, False, False, True, False]
    )


def test_lost_in_tracking(sim):
    """Tracking removes the particles that leave the grid from the beam."""
    beam = sim.beam
    beam.ref.set_species("proton").set_kin_energy_MeV(250.0)
    x = np.array([0.0, 0.005, 0.02, -0.03])
    zero = np.zeros_like(x)
    beam.add_n_particles(x, zero, zero, zero, zero, zero, beam.ref.qm_ratio_SI, 1.0e-12)
    sim.lattice.append(quad())
    sim.track_particles()
    assert beam.total_number_of_particles() == 2


def test_zero_length(sim):
    """Samples span the element, which thus needs a length."""
    sim.beam.ref.set_species("proton").set_kin_energy_MeV(250.0)
    el = quad()
    el.ds = 0.0
    with pytest.raises(ValueError, match="must not be zero"):
        el.push(sim.beam)


def test_properties():
    """Settings can be changed, samples cannot, and copies have the same samples."""
    kwargs = random_samples()
    el = elements.AppliedField(name="magnet", bscale=2.0, **kwargs)
    np.testing.assert_allclose(el.bx, kwargs["bx"], rtol=RTOL)
    np.testing.assert_allclose(el.bz, kwargs["bz"], rtol=RTOL)
    assert el.by is None
    assert [el.xmin, el.xmax] == pytest.approx([-0.1, 0.3])
    assert [el.ymin, el.ymax] == pytest.approx([-0.2, 0.3])
    with pytest.raises(AttributeError):
        el.bx = kwargs["bx"]

    copy = el.copy()
    assert copy == el
    assert hash(copy) == hash(el)

    weak = el.copy()
    weak.bscale = 0.5
    assert weak != el
    assert weak.isclose(el, ignore_attributes="bscale")

    other = elements.AppliedField(
        name="magnet", bscale=2.0, **{**kwargs, "bz": 1.1 * kwargs["bz"]}
    )
    assert other != el
    assert not other.isclose(el)

    formulas = elements.AppliedField(ds=0.6, unit=1)
    assert formulas.bx is None
    assert formulas.xmin is None
    assert formulas != el


def test_invalid_arguments():
    b = np.ones((4, 5, 6))
    grid = dict(xmin=-0.1, xmax=0.1, ymin=-0.1, ymax=0.1)

    def create(**kwargs):
        return elements.AppliedField(ds=1.0, **kwargs)

    with pytest.raises(ValueError, match="at least one of bx, by and bz"):
        create(**grid)
    with pytest.raises(ValueError, match="need xmin, xmax, ymin, ymax"):
        create(bx=b, **{k: v for k, v in grid.items() if k != "ymax"})
    with pytest.raises(ValueError, match="same shape"):
        create(bx=b, by=b[:, :4], **grid)
    with pytest.raises(ValueError, match="three dimensions"):
        create(bx=b[0], **grid)
    with pytest.raises(ValueError, match="at least 4 samples"):
        create(bx=b[:3], **grid)
    for invalid in [np.nan, np.inf]:
        with pytest.raises(ValueError, match="not finite"):
            create(bx=invalid * b, **grid)
    with pytest.raises(ValueError, match="contain the axis"):
        create(bx=b, **{**grid, "xmin": 0.05})
    with pytest.raises(ValueError, match="ascending"):
        create(bx=b, **{**grid, "ymin": 0.1, "ymax": -0.1})


def test_formulas_or_samples():
    """The field is given by one of both: a mix of them is an error."""
    with pytest.raises(ValueError, match="either formulas or samples"):
        elements.AppliedField(dazdx="-x", **random_samples())

    el = elements.AppliedField(**random_samples())
    with pytest.raises(ValueError, match="either formulas or samples"):
        el.daydz = "x"
    assert el.daydz == "0"


def write_openpmd(path, fields, order="xyz", data_order="C", dtype=np.float64, **other):
    """Write samples to the mesh B of an openPMD file, in Gauss on a grid in cm

    @param order the axes in the order of the data in the file
    @param data_order attribute of the mesh: files of Fortran codes ("F") list the
           attributes of the axes in inverse order
    @param other components of other meshes, e.g., E=dict(x=...)
    """
    io = pytest.importorskip("openpmd_api")
    shape = fields["bx"].shape
    first = [fields["xmin"], fields["ymin"], -7.0]
    last = [fields["xmax"], fields["ymax"], -7.0 + fields["ds"]]
    spacing = [(b - a) / (n - 1) for a, b, n in zip(first, last, shape)]
    axes = ["xyz".index(d) for d in (order if data_order == "C" else order[::-1])]

    series = io.Series(str(path), io.Access.create)
    meshes = dict(B={d: fields[f"b{d}"] for d in "xyz" if f"b{d}" in fields}, **other)
    for name, components in meshes.items():
        mesh = series.iterations[3].meshes[name]
        mesh.geometry = io.Geometry.cartesian
        mesh.data_order = data_order
        mesh.axis_labels = ["xyz"[d] for d in axes]
        mesh.grid_spacing = [100.0 * spacing[d] for d in axes]
        mesh.grid_global_offset = [100.0 * first[d] for d in axes]
        mesh.grid_unit_SI = 0.01
        for d, samples in components.items():
            data = np.transpose(1.0e4 * samples, ["xyz".index(d) for d in order])
            data = np.ascontiguousarray(data, dtype=dtype)
            mesh[d].position = [0.0, 0.0, 0.0]
            mesh[d].unit_SI = 1.0e-4
            mesh[d].reset_dataset(io.Dataset(data.dtype, data.shape))
            mesh[d].store_chunk(data)
            series.flush()
    series.close()


@needs_openpmd
@pytest.mark.parametrize(
    ("order", "data_order", "dtype"),
    [
        ("xyz", "C", np.float64),
        ("zyx", "C", np.float32),  # as written by WarpX
        ("zyx", "F", np.float64),
        ("yzx", "C", np.float64),
    ],
)
def test_read_openpmd(tmp_path, order, data_order, dtype):
    """Files can have any order of the axes, units and precision."""
    expected = random_samples()
    zero = np.zeros_like(expected["bx"])
    path = tmp_path / "field.h5"
    write_openpmd(
        path, {**expected, "by": zero}, order, data_order, dtype, E=dict(x=zero)
    )

    fields = elements.read_applied_field(str(path))
    # a component that is zero everywhere is left out
    assert fields["by"] is None
    del fields["by"]
    assert fields.keys() == expected.keys()
    rtol = 1.0e-6 if dtype == np.float32 else RTOL
    for name, value in fields.items():
        np.testing.assert_allclose(value, expected[name], rtol=rtol, err_msg=name)

    el = elements.AppliedField(**fields, int_order=4)
    assert el.isclose(elements.AppliedField(**expected, int_order=4), rtol=rtol)


@needs_openpmd
def test_read_invalid_openpmd(tmp_path):
    fields = random_samples()
    path = tmp_path / "field_with_e.h5"
    write_openpmd(path, fields, E=dict(x=fields["bx"]))
    with pytest.raises(RuntimeError, match="electric fields are not supported"):
        elements.read_applied_field(str(path))

    path = tmp_path / "zero.h5"
    write_openpmd(path, {**fields, "bx": 0 * fields["bx"], "bz": 0 * fields["bz"]})
    with pytest.raises(RuntimeError, match="the mesh B is zero"):
        elements.read_applied_field(str(path))


@needs_openpmd
def test_inputs_file(tmp_path, sim):
    """The inputs file reads the samples from an openPMD file."""
    fields = random_samples()
    path = tmp_path / "field.h5"
    write_openpmd(path, fields)

    inputs = tmp_path / "input.in"
    inputs.write_text(
        f"""
lattice.elements = magnet1 magnet2
lattice.nslice = 3
magnet1.type = applied_field
magnet1.openpmd_path = {path}
magnet2.type = applied_field
magnet2.openpmd_path = {path}
magnet2.ds = 0.6
magnet2.unit = 1
magnet2.nslice = 2
magnet2.bscale = 0.1
magnet2.dx = 0.001
magnet2.dy = 0.002
magnet2.rotation = 0.1
magnet2.aperture_x = 0.03
magnet2.aperture_y = 0.02
magnet2.int_order = 4
magnet2.mapsteps = 7
"""
    )
    sim.load_inputs_file(str(inputs))
    sim.init_lattice_elements_from_inputs()
    assert sim.lattice[0].isclose(
        elements.AppliedField(name="magnet1", nslice=3, **fields), rtol=RTOL
    )
    assert sim.lattice[1].isclose(
        elements.AppliedField(
            name="magnet2",
            nslice=2,
            bscale=0.1,
            dx=0.001,
            dy=0.002,
            rotation=0.1,
            aperture_x=0.03,
            aperture_y=0.02,
            int_order=4,
            mapsteps=7,
            **fields,
        ),
        rtol=RTOL,
    )


@needs_openpmd
@pytest.mark.parametrize(
    ("line", "message"),
    [
        ("magnet1.ds = 0.7", "not the length of the samples"),
        ("magnet1.unit = 0", "read in SI units"),
        ("magnet1.dA_z/dx(x,y,z) = x", "either formulas or samples"),
    ],
)
def test_invalid_inputs_file(tmp_path, sim, line, message):
    path = tmp_path / "field.h5"
    write_openpmd(path, random_samples())
    inputs = tmp_path / "input.in"
    inputs.write_text(
        f"""
lattice.elements = magnet1
magnet1.type = applied_field
magnet1.openpmd_path = {path}
{line}
"""
    )
    sim.load_inputs_file(str(inputs))
    with pytest.raises((RuntimeError, ValueError), match=message):
        sim.init_lattice_elements_from_inputs()
