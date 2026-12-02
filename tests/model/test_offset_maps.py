from __future__ import annotations

import multiprocessing
import pickle

import pytest

from scitbx.array_family import flex

from dxtbx import offset_maps
from dxtbx.format.FormatCBFMini import FormatCBFMini
from dxtbx.imageset import ImageSetFactory
from dxtbx.model import Experiment, ExperimentList
from dxtbx.model.beam import BeamFactory
from dxtbx.model.detector import DetectorFactory
from dxtbx.model.experiment_list import ExperimentListFactory
from dxtbx.model.goniometer import GoniometerFactory
from dxtbx.model.scan import ScanFactory


def write_maps(path, value, n_panels=2):
    maps = tuple(flex.double(flex.grid(200, 100), value + i) for i in range(n_panels))
    with path.open("wb") as f:
        # A single map may be written on its own, as dials.import accepts
        pickle.dump(maps if n_panels > 1 else maps[0], f)


def experiments_with_maps(path, n_panels=2):
    """Write experiments that use dx.pickle, dy.pickle in path, and read them.

    Reading them back reads the maps through dxtbx.
    """
    write_maps(path / "dx.pickle", 1.0, n_panels)
    write_maps(path / "dy.pickle", -1.0, n_panels)
    detector = DetectorFactory.simple(
        "PAD", 100, (5, 5), "+x", "-y", (0.1, 0.1), (100, 200), (0, 1000)
    )
    if n_panels > 1:
        detector.add_panel(detector[0])
    beam = BeamFactory.simple(0.025)
    goniometer = GoniometerFactory.known_axis((1, 0, 0))
    scan = ScanFactory.make_scan((1, 1), 0.0, (0.0, 0.1), [0])
    # The image is never read, but reading the experiments back needs the file
    (path / "image_00001.cbf").touch()
    imageset = ImageSetFactory.make_sequence(
        str(path / "image_#####.cbf"),
        [1],
        format_class=FormatCBFMini,
        beam=beam,
        detector=detector,
        goniometer=goniometer,
        scan=scan,
        check_format=False,
    )
    imageset.external_lookup.dx.filename = str(path / "dx.pickle")
    imageset.external_lookup.dy.filename = str(path / "dy.pickle")
    ExperimentList(
        [
            Experiment(
                imageset=imageset,
                beam=beam,
                detector=detector,
                goniometer=goniometer,
                scan=scan,
            )
            for _ in range(5)
        ]
    ).as_file(path / "maps.expt")
    return ExperimentListFactory.from_json_file(path / "maps.expt", check_format=False)


def sum_of_maps(detector):
    return [
        (flex.sum(p.get_px_mm_strategy().dx()), flex.sum(p.get_px_mm_strategy().dy()))
        for p in detector
    ]


def test_offset_maps_pickled_by_reference(tmp_path, monkeypatch):
    experiments = experiments_with_maps(tmp_path)
    detector = experiments[0].detector
    dx = offset_maps.load(tmp_path / "dx.pickle")
    assert detector[1].get_px_mm_strategy().dx().id() == dx[1].id()

    # Copies of the experiments, imageset and detector carry the maps once
    size_one = len(pickle.dumps(experiments[:1]))
    assert len(pickle.dumps(experiments)) < 1.1 * size_one
    assert len(pickle.dumps([experiments, detector])) < 1.1 * size_one

    # In this process, unpickled experiments use the registered maps
    copied = pickle.loads(pickle.dumps(experiments))
    assert copied[0].detector[1].get_px_mm_strategy().dx().id() == dx[1].id()
    assert (
        copied.imagesets()[0].external_lookup.dx.data.tile(1).data().id() == dx[1].id()
    )

    # A new process receives the maps with the detector
    expected = sum_of_maps(detector)
    with multiprocessing.get_context("spawn").Pool(1) as pool:
        assert pool.apply(sum_of_maps, (detector,)) == expected

    # A process that inherited the maps sends only references. If the receiver
    # does not have the maps and a file has changed, unpickling fails rather
    # than using different maps.
    monkeypatch.setattr(offset_maps, "_inherited", set(offset_maps._maps))
    references_only = pickle.dumps(experiments)
    assert len(references_only) < size_one / 20
    monkeypatch.setattr(offset_maps, "_maps", {})
    monkeypatch.setattr(offset_maps, "_arrays", {})
    write_maps(tmp_path / "dx.pickle", 2.0)
    with pytest.raises(RuntimeError, match="has changed"):
        pickle.loads(references_only)

    # A single-panel detector may have a single map in each file
    single = tmp_path / "single"
    single.mkdir()
    assert sum_of_maps(experiments_with_maps(single, n_panels=1)[0].detector) == [
        (20000.0, -20000.0)
    ]
