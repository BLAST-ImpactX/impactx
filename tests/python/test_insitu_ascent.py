#!/usr/bin/env python3
#
# Copyright 2022-2026 The ImpactX Community
#
# Authors: Axel Huebl, Chad Mitchell
# License: BSD-3-Clause-LBNL
#
# -*- coding: utf-8 -*-

"""In situ visualization of the beam with Ascent."""

import importlib.util
import os

import numpy as np
import pytest

from impactx import (
    Config,
    CoordSystem,
    ImpactX,
    amr,
    coordinate_transformation,
    distribution,
    elements,
    insitu,
)

needs_ascent = pytest.mark.skipif(
    not Config.have_ascent, reason="ImpactX is built without Ascent"
)


def on_root():
    """Figures, images and frames are only created on MPI rank 0"""
    return amr.ParallelDescriptor.MyProc() == 0


def skip_unless_beam_on_host(sim):
    """Ascent bins on the host (CPU): on GPUs, the beam must be in managed memory"""
    arena = sim.beam.arena or amr.The_Arena()
    if not arena.is_host_accessible:
        pytest.skip("Ascent bins on the host, the beam is in GPU device memory")


def make_sim(charge_C=1.0e-9):
    sim = ImpactX()
    sim.space_charge = False
    sim.diagnostics = False
    sim.slice_step_diagnostics = False
    sim.verbose = 0
    sim.init_grids()

    ref = sim.beam.ref
    ref.set_species("electron").set_kin_energy_MeV(100.0)
    distr = distribution.Waterbag(
        lambdaX=1.0e-4,
        lambdaY=2.0e-4,
        lambdaT=1.0e-3,
        lambdaPx=1.0e-5,
        lambdaPy=2.0e-5,
        lambdaPt=1.0e-3,
    )
    sim.add_particles(charge_C, distr, 2000)
    return sim


@pytest.fixture
def sim():
    sim = make_sim()
    yield sim
    sim.finalize()


def panels(fig):
    """The axes of a figure that show an image"""
    return [ax for ax in fig.axes if ax.images]


def image(panel):
    return np.asarray(panel.images[0].get_array())


@pytest.mark.skipif(Config.have_ascent, reason="ImpactX is built with Ascent")
def test_without_ascent():
    with pytest.raises(RuntimeError, match="without Ascent"):
        insitu.Ascent()


def test_colorbar_label_power_of_ten():
    """The power of ten of the color bar values goes into the unit of its label"""
    from impactx.extensions.InSitu import _label_with_power, _power_of_ten

    assert _power_of_ten(-4.5e-3, 4.5e-3) == -3
    assert _power_of_ten(-0.05, 0.02) == -2
    assert _power_of_ten(-0.3, 0.3) == 0
    assert _power_of_ten(0.0, 99.0) == 0
    assert _power_of_ten(-250.0, 0.0) == 2
    assert _power_of_ten(0.0, 0.0) == 0

    assert _label_with_power(r"$\Delta p_x$ [rad]", -3) == (
        r"$\Delta p_x$ [$10^{-3}$ rad]"
    )
    assert _label_with_power(r"$\Delta x$ [m]", 0) == r"$\Delta x$ [m]"
    assert _label_with_power("charge", 2) == r"charge [$10^{2}$]"


def test_magnification_note():
    """Factors of the magnification: three digits, a power of ten as in print"""
    from impactx.extensions.InSituSurvey3D import _magnification_note

    assert _magnification_note(1.5, 6.0) == (
        "beam magnified\n" + r"$\perp\,{\times}1.5$,  $\parallel\,{\times}6$"
    )
    assert _magnification_note(40.0, 2.0e4).endswith(
        r"$\parallel\,{\times}2\cdot10^{4}$"
    )
    assert _magnification_note(1.0e5).endswith(r"$\perp\,{\times}10^{5}$")
    assert "parallel" not in _magnification_note(40.0)


def test_survey3d_text_switches(tmp_path):
    """The note and the color bar are drawn on request, in the top corners"""
    import matplotlib.image as mpimg

    from impactx.extensions.InSitu import _frame_rgb

    path = str(tmp_path / "image.png")
    mpimg.imsave(path, np.zeros((360, 640, 3)))
    meta = {
        "legend": [("Quad", (0.17, 0.63, 0.17))],
        "colorbar": (r"$\Delta p_x$ [rad]", -4.5e-3, 4.5e-3),
        "note": "beam magnified\n" + r"$\perp\,{\times}6$,  $\parallel\,{\times}6$",
        "dark": True,
        "font": "cm",
        "font_size": "auto",
    }
    frame = {"images": [path], "survey3d": meta}

    def drawn(note, colorbar):
        rgb = _frame_rgb(frame, 100, legend=False, note=note, colorbar=colorbar)
        assert rgb.shape == (360, 640, 3)
        # something drawn on the black image, in its left and right half
        return rgb[:, :320].max() > 0, rgb[:, 320:].max() > 0

    assert drawn(note=False, colorbar=False) == (False, False)
    assert drawn(note=True, colorbar=False) == (True, False)
    assert drawn(note=False, colorbar=True)[1]
    assert drawn(note=True, colorbar=True) == (True, True)


@pytest.mark.parametrize("font", ["cm", "dejavusans", "dejavuserif", "stix"])
@pytest.mark.parametrize("legend", [True, False])
def test_survey3d_text_fonts(tmp_path, font, legend):
    """The fonts have all characters of the legend, the note and the color bar"""
    import warnings

    import matplotlib.image as mpimg

    from impactx.extensions.InSitu import _frame_rgb

    path = str(tmp_path / "image.png")
    mpimg.imsave(path, np.zeros((360, 640, 3)))
    meta = {
        "legend": [
            ("Quad", (0.17, 0.63, 0.17)),
            ("NonlinearLens", (0.84, 0.15, 0.16)),
            ("beam pipe", (0.6, 0.6, 0.6)),
            (r"envelope (1$\sigma$)", (1.0, 0.5, 0.05)),
        ],
        "colorbar": (r"$\Delta p_t$ [$p_0\cdot c$]", -4.5e-3, 4.5e-3),
        "note": "beam magnified\n" + r"$\perp\,{\times}1.5$,  $\parallel\,{\times}6$",
        "dark": True,
        "font": font,
        "font_size": "auto",
    }
    with warnings.catch_warnings():
        # e.g., "Glyph ... missing from font(s) ..."
        warnings.simplefilter("error")
        rgb = _frame_rgb({"images": [path], "survey3d": meta}, dpi=100, legend=legend)
    # the image at its pixel size, under the legend
    assert rgb.shape[1] == 640
    assert rgb.shape[0] > 360 if legend else rgb.shape[0] == 360


@needs_ascent
def test_phasespace_matches_plot_phasespace(sim):
    """Ascent bins the charge per bin like plot_phasespace does"""
    skip_unless_beam_on_host(sim)
    fig_ref = sim.beam.plot_phasespace(num_bins=20)
    fig = sim.beam.plot_ascent("phasespace", num_bins=20)
    if not on_root():
        assert fig is None
        return

    for p_ref, p in zip(panels(fig_ref), panels(fig), strict=True):
        h_ref = p_ref.images[0].get_array().filled(0.0)
        h = p.images[0].get_array().filled(0.0)
        np.testing.assert_allclose(h, h_ref, rtol=1.0e-12, atol=1.0e-12 * h_ref.max())
        np.testing.assert_allclose(
            p.images[0].get_extent(), p_ref.images[0].get_extent(), rtol=1.0e-12
        )
        assert p.images[0].colorbar.ax.get_ylabel() == "$|Q|$ [C/bin]"
        # all of the beam charge is binned
        assert h.sum() == pytest.approx(1.0e-9, rel=1.0e-12)


@needs_ascent
def test_phasespace_without_charge():
    """The in situ phase space shows charge, a beam without charge raises"""
    sim = make_sim(charge_C=0.0)
    try:
        skip_unless_beam_on_host(sim)
        with pytest.raises(RuntimeError, match="no charge"):
            sim.beam.plot_ascent("phasespace")
    finally:
        sim.finalize()


@needs_ascent
def test_phasespace_needs_host_memory():
    """Ascent bins on the host: a beam in GPU device memory raises"""

    class DeviceMemory:
        is_host_accessible = False

    class BeamInDeviceMemory:
        arena = DeviceMemory()

    with pytest.raises(RuntimeError, match="device memory"):
        insitu.ascent_actions("phasespace", BeamInDeviceMemory())


@needs_ascent
@pytest.mark.parametrize("scale", ["auto", None, (1.0e3, 1.0e3, 1.0e2)])
def test_beam3d(sim, scale):
    fig = sim.beam.plot_ascent("beam3d", image_size=(160, 120), scale=scale)
    if not on_root():
        assert fig is None
        return

    (panel,) = panels(fig)
    pixels = image(panel)
    assert pixels.shape[:2] == (120, 160)
    # the particles are drawn on the background
    assert np.ptp(pixels[..., :3]) > 0.0


@needs_ascent
def test_own_actions(sim):
    """Own actions: the figure shows every image they render"""
    renders = {
        f"r{i}": {
            "image_name": f"view{i}",
            "image_width": 64,
            "image_height": 48,
            "camera": {"azimuth": 45.0 * i},
        }
        for i in range(2)
    }
    actions = [
        {
            "action": "add_scenes",
            "scenes": {
                "s1": {
                    "plots": {"p1": {"type": "pseudocolor", "field": "weighting"}},
                    "renders": renders,
                }
            },
        }
    ]
    fig = sim.beam.plot_ascent(actions=actions)
    if on_root():
        assert len(panels(fig)) == 2
        # the images are moved out of the current directory
        assert not os.path.exists("view0.png")
        assert not os.path.exists("view1.png")

    with pytest.raises(TypeError, match="presets"):
        sim.beam.plot_ascent(actions=actions, image_size=(64, 48))


@needs_ascent
def test_unknown_preset(sim):
    with pytest.raises(ValueError, match="Unknown preset"):
        sim.beam.plot_ascent("nope")


@needs_ascent
def test_actions_file_in_current_directory_is_ignored(sim):
    """Ascent would replace the actions with an ascent_actions.yaml in the cwd"""
    with open("ascent_actions.yaml", "w") as f:
        f.write('-\n  action: "this_action_does_not_exist"\n')
    fig = sim.beam.plot_ascent("beam3d", image_size=(64, 48))
    if on_root():
        assert len(panels(fig)) == 1


@needs_ascent
def test_errors_raise(sim):
    """Errors in Ascent reach Python, instead of being printed"""
    # clamp is a bool
    expression = "binning('weighting', 'sum', [axis('position_x', clamp=1)])"
    actions = [
        {
            "action": "add_queries",
            "queries": {"q1": {"params": {"expression": expression, "name": "broken"}}},
        }
    ]
    with pytest.raises(RuntimeError, match="axis"):
        sim.beam.plot_ascent(actions=actions)


def cube(as_lists=False):
    """A Blueprint domain of one hexahedron, with a vertex field"""
    corners = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
        ],
        dtype=np.float64,
    )

    def array(values):
        return values.tolist() if as_lists else values

    return {
        "coordsets": {
            "cube_coords": {
                "type": "explicit",
                "values": {axis: array(corners[:, k]) for k, axis in enumerate("xyz")},
            }
        },
        "topologies": {
            "cube": {
                "type": "unstructured",
                "coordset": "cube_coords",
                "elements": {"shape": "hex", "connectivity": array(np.arange(8))},
            }
        },
        "fields": {
            "cube_value": {
                "association": "vertex",
                "topology": "cube",
                "values": array(np.arange(8, dtype=np.float32)),
            }
        },
    }


@needs_ascent
def test_execute_geometry(tmp_path):
    """A geometry as a dict of numpy arrays, of lists, or as JSON text"""
    import json

    with insitu.Ascent() as ascent:
        geometries = {
            "arrays": cube(),
            "lists": cube(as_lists=True),
            "json": json.dumps(cube(as_lists=True)),
        }
        for name, geometry in geometries.items():
            path = os.path.join(tmp_path, f"cube_{name}")
            actions = [
                {
                    "action": "add_scenes",
                    "scenes": {
                        "s1": {
                            "plots": {
                                "p1": {"type": "pseudocolor", "field": "cube_value"}
                            },
                            "renders": {
                                "r1": {
                                    "image_name": path,
                                    "image_width": 32,
                                    "image_height": 32,
                                }
                            },
                        }
                    },
                }
            ]
            ascent.execute(None, actions, geometry=geometry)
            if on_root():
                assert os.path.isfile(path + ".png")

        # Conduit has no booleans, unsigned or object arrays
        bad = cube()
        bad["fields"]["cube_value"]["values"] = np.arange(8, dtype=np.uint8)
        with pytest.raises(TypeError, match="uint8"):
            ascent.execute(None, [], geometry=bad)
        bad["fields"]["cube_value"]["values"] = [True] * 8
        with pytest.raises(TypeError, match="bool"):
            ascent.execute(None, [], geometry=bad)
        bad = cube()
        bad["fields"]["cube_value"]["flag"] = True
        with pytest.raises(TypeError, match="booleans"):
            ascent.execute(None, [], geometry=bad)
        bad = cube()
        bad["fields"]["cube_value"]["values"] = [object()] * 8
        with pytest.raises(TypeError, match="object"):
            ascent.execute(None, [], geometry=bad)
        bad = cube()
        bad["fields"][1] = bad["fields"].pop("cube_value")
        with pytest.raises(TypeError, match="keys"):
            ascent.execute(None, [], geometry=bad)
        # without a beam, the geometry is needed
        with pytest.raises(ValueError, match="needs a beam or a geometry"):
            ascent.execute(None, [], geometry={})


@needs_ascent
def test_fixed_t_raises(sim):
    coordinate_transformation(sim.beam, CoordSystem.t)
    try:
        with pytest.raises(RuntimeError, match="fixed s"):
            sim.beam.plot_ascent("beam3d")
    finally:
        coordinate_transformation(sim.beam, CoordSystem.s)


@needs_ascent
@pytest.mark.parametrize("preset", ["beam3d", "phasespace"])
def test_animation(sim, tmp_path, preset):
    if preset == "phasespace":
        skip_unless_beam_on_host(sim)
    options = {"image_size": (80, 60)} if preset == "beam3d" else {"num_bins": 8}
    anim = insitu.Animation(preset, every=2, **options)
    sim.hook["after_element"] = anim

    sim.lattice.extend([elements.Drift(name=f"d{i}", ds=0.5) for i in range(5)])
    sim.track_particles()

    # every 2nd of 5 elements
    assert len(anim.frames) == 3
    s = [frame["s"] for frame in anim.frames]
    assert s == pytest.approx([0.5, 1.5, 2.5])
    steps = [frame["step"] for frame in anim.frames]
    assert steps == sorted(steps)

    anim.save(str(tmp_path / "frames"))
    anim.save(str(tmp_path / "anim.html"))
    has_pil = importlib.util.find_spec("PIL") is not None
    has_webp = False
    if has_pil:
        from PIL import features

        has_webp = features.check("webp")
        anim.save(str(tmp_path / "anim.gif"), fps=4)
        if has_webp:
            anim.save(str(tmp_path / "anim.webp"), fps=4)

    if on_root():
        assert sorted(os.listdir(tmp_path / "frames")) == [
            f"frame_{i:06d}.png" for i in range(3)
        ]
        assert "<img" in (tmp_path / "anim.html").read_text()
        assert anim._repr_html_() is not None
        if has_pil:
            from PIL import Image

            with Image.open(tmp_path / "anim.gif") as gif:
                assert gif.n_frames == 3
        if has_webp:
            with Image.open(tmp_path / "anim.webp") as webp:
                assert webp.n_frames == 3
    else:
        assert anim.animation() is None


@needs_ascent
def test_animation_closed_by_finalize():
    """Ascent is closed with the simulation, the frames stay"""
    sim = make_sim()
    anim = insitu.Animation("beam3d", image_size=(64, 48))
    anim(sim)
    sim.finalize()

    assert len(anim.frames) == 1
    assert not anim._renderer._ascent.is_open
    if on_root():
        assert "<img" in anim._repr_html_()


def survey_lattice():
    """A quadrupole and a sector bend, with drifts"""
    return [
        elements.Quad(name="qf", ds=0.3, k=2.0, nslice=2),
        elements.Drift(name="d1", ds=0.5),
        elements.Sbend(name="b1", ds=1.0, rc=4.0, nslice=2),
        elements.Drift(name="d2", ds=0.5),
    ]


@needs_ascent
@pytest.mark.parametrize(
    "lighting, bore, cutaway, opacity, camera",
    [
        (None, "round", False, 0.3, "overview"),
        ("camera", "square", False, 0.3, "overview"),
        ("cinematic", "round", False, 0.3, "overview"),
        (None, None, True, 0.3, "overview"),
        ("cinematic", "round", True, 0.3, "overview"),
        ("camera", None, False, 1.0, "overview"),
        ("cinematic", "round", False, 0.3, "racecar"),
        ("cinematic", "round", True, 0.3, "racecar"),
        ("cinematic", "round", False, 1.0, "racecar"),
    ],
)
def test_plot_survey_3d(sim, lighting, bore, cutaway, opacity, camera):
    """Ascent renders the lattice, the orbit, the envelope and the beam"""
    import matplotlib.pyplot as plt

    sim.lattice.extend(survey_lattice())
    ax = sim.lattice.plot_survey(
        projection="3D",
        beam=sim.beam,
        image_size=(160, 90),
        lighting=lighting,
        bore=bore,
        cutaway=cutaway,
        opacity=opacity,
        camera=camera,
    )
    if on_root():
        rendered = image(ax)
        assert rendered.shape[:2] == (90, 160)
        # not only the background
        assert np.ptp(rendered[..., :3]) > 0.0
        plt.close(ax.figure)
    else:
        assert ax is None


@needs_ascent
def test_plot_survey_3d_lattice_only(sim):
    """Without a beam: the lattice and the orbit of a reference particle"""
    import matplotlib.pyplot as plt

    sim.lattice.extend(survey_lattice())
    ax = sim.lattice.plot_survey(
        sim.beam.ref.copy(), projection="3D", image_size=(160, 90)
    )
    if on_root():
        assert np.ptp(image(ax)[..., :3]) > 0.0
        plt.close(ax.figure)


@needs_ascent
def test_plot_survey_3d_errors(sim):
    sim.lattice.extend(survey_lattice())
    lattice = sim.lattice
    with pytest.raises(ValueError, match="lighting"):
        lattice.plot_survey(projection="3D", beam=sim.beam, lighting="sunny")
    with pytest.raises(ValueError, match="bore"):
        lattice.plot_survey(projection="3D", beam=sim.beam, bore="hexagonal")
    with pytest.raises(ValueError, match="camera must be"):
        lattice.plot_survey(projection="3D", beam=sim.beam, camera="helicopter")
    for smoothing in ("wide", -1.0, float("nan"), float("inf")):
        with pytest.raises(ValueError, match="camera_smoothing"):
            lattice.plot_survey(
                projection="3D",
                beam=sim.beam,
                camera="beam",
                camera_smoothing=smoothing,
            )
    for opacity in ("dense", -0.1, 1.5, float("nan"), float("inf")):
        with pytest.raises(ValueError, match="opacity"):
            lattice.plot_survey(projection="3D", beam=sim.beam, opacity=opacity)
    with pytest.raises(ValueError, match="font must be"):
        lattice.plot_survey(projection="3D", beam=sim.beam, font="comic")
    for size in ("large", 0.0, -8.0, float("nan"), True):
        with pytest.raises(ValueError, match="font_size"):
            lattice.plot_survey(projection="3D", beam=sim.beam, font_size=size)
    with pytest.raises(ValueError, match="projection"):
        lattice.plot_survey(projection="XY")
    with pytest.raises(ValueError, match="not both"):
        lattice.plot_survey(sim.beam.ref.copy(), projection="3D", beam=sim.beam)


@needs_ascent
@pytest.mark.parametrize("camera", ["beam", "racecar"])
def test_animation_survey3d(sim, camera):
    """The survey follows the beam through the lattice, element by element"""
    sim.lattice.extend(survey_lattice())
    anim = insitu.Animation(
        "survey3d",
        lattice=sim.lattice,
        camera=camera,
        lighting="cinematic",
        image_size=(80, 45),
    )
    sim.hook["after_element"] = anim
    sim.track_particles()

    assert len(anim.frames) == len(survey_lattice())
    if on_root():
        assert all(len(frame["images"]) == 1 for frame in anim.frames)
        assert anim._repr_html_() is not None


@needs_ascent
def test_animation_survey3d_legend(sim, tmp_path):
    """Frames without the legend of the elements, e.g., under one shared legend"""
    from PIL import Image

    sim.lattice.extend(survey_lattice())
    anim = insitu.Animation("survey3d", lattice=sim.lattice, image_size=(80, 45))
    assert anim.legend == []
    sim.hook["after_element"] = anim
    sim.track_particles()

    anim.save(str(tmp_path / "with"))
    anim.save(str(tmp_path / "without"), legend=False)
    if on_root():
        labels = [label for label, _ in anim.legend]
        assert "Quad" in labels and "Sbend" in labels
        assert all(
            len(rgb) == 3 and 0.0 <= min(rgb) <= max(rgb) <= 1.0
            for _, rgb in anim.legend
        )
        # the rendered image only, or with the room of the legend above it
        with Image.open(tmp_path / "without" / "frame_000000.png") as image:
            assert image.size == (80, 45)
        with Image.open(tmp_path / "with" / "frame_000000.png") as image:
            assert image.size[0] == 80 and image.size[1] > 45
        # the image only, e.g., next to a frame with the note and the color bar
        anim.save(str(tmp_path / "bare"), legend=False, note=False, colorbar=False)
        with Image.open(tmp_path / "bare" / "frame_000000.png") as image:
            assert image.size == (80, 45)
        # one legend for three frames side by side
        anim.save_legend(str(tmp_path / "legend.png"), 3 * 80)
        with Image.open(tmp_path / "legend.png") as image:
            assert image.size[0] == 3 * 80 and image.size[1] > 0
    else:
        assert anim.legend == []


def test_animation_pace():
    """With pace="s" or "t", frames are shown for times proportional to their spacing"""
    anim = insitu.Animation("beam3d")
    frames = [{"s": 0.0, "t": 0.0}, {"s": 1.0, "t": 2.0}, {"s": 3.0, "t": 3.0}]
    # spacing 1, 2, and the mean 1.5 for the last frame; 10 frames per second on average
    assert anim._durations(frames, 10.0, "s") == [67, 133, 100]
    assert anim._durations(frames, 10.0, "t") == [133, 67, 100]
    assert anim._durations(frames, 10.0, "frame") == [100, 100, 100]
    with pytest.raises(ValueError, match="pace"):
        anim.save("anim.gif", pace="z")
    with pytest.raises(ValueError, match="gif or .webp"):
        anim.save("anim.mp4", pace="s")
