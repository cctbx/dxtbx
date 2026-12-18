from __future__ import annotations

import pickle

import pytest

import libtbx.phil
from scitbx.array_family import flex

from dxtbx.format.image import ImageDouble
from dxtbx.imageset import ImageSetFactory
from dxtbx.model import Detector, Optics, OpticsPxMmStrategy
from dxtbx.model.detector import DetectorFactory, detector_phil_scope


@pytest.fixture
def detector():
    detector = DetectorFactory.simple(
        "PAD", 300, (12.8, 12.8), "+x", "-y", (0.05, 0.05), (512, 512), (0, 1e6)
    )
    optics = Optics(
        axis=(12.8, 12.8),
        clip_radius=15,
        elliptical=(0.005, 20),
        radial=4e-5,
        spiral=-3e-5,
        parabolic=(2e-4, -60),
    )
    detector[0].set_px_mm_strategy(OpticsPxMmStrategy(optics))
    return detector


def test_optics_round_trip(detector):
    panel = detector[0]
    for mm in ((1, 2), (12.8, 12.8), (20, 3), (25, 25)):
        assert panel.pixel_to_millimeter(panel.millimeter_to_pixel(mm)) == (
            pytest.approx(mm, abs=1e-9)
        )
    assert panel.pixel_to_millimeter((0, 0)) != pytest.approx((0, 0), abs=1e-3)
    for copy in (
        Detector.from_dict(detector.to_dict()),
        pickle.loads(pickle.dumps(detector)),
    ):
        assert copy[0].get_px_mm_strategy() == panel.get_px_mm_strategy()


def test_dx_dy_maps_refused_with_optics(detector, tmp_path):
    imageset = ImageSetFactory.make_imageset(
        [str(tmp_path / "image.cbf")], check_format=False
    )
    imageset.set_detector(detector, 0)
    g = ImageDouble(flex.double(flex.grid(512, 512)))
    imageset.external_lookup.dx.data = g
    imageset.external_lookup.dy.data = g
    with pytest.raises(RuntimeError, match="optics model"):
        imageset.update_detector_px_mm_data()


def test_panel_phil_keeps_optics(detector):
    strategy = detector[0].get_px_mm_strategy()
    params = detector_phil_scope.fetch(
        libtbx.phil.parse("detector.panel { id = 0; gain = 4 }")
    ).extract()
    DetectorFactory.overwrite_from_phil(params, detector)
    assert detector[0].get_px_mm_strategy() == strategy
