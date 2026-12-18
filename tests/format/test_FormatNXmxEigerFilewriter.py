"""Tests for dxtbx.format.FormatNXmxEigerFilewriter."""

from __future__ import annotations

from types import SimpleNamespace

import h5py
import numpy as np
import nxmx
import pytest

from dxtbx.format.FormatNXmxEigerFilewriter import get_raw_data

# A single module covering the whole (3, 4) image
NXDETECTOR = SimpleNamespace(
    modules=[SimpleNamespace(data_origin=(0, 0), data_size=(3, 4))]
)


@pytest.fixture
def master_with_missing_data_file(tmp_path):
    """
    A master file linking three data files of two images each, as written by the
    DECTRIS filewriter, of which only the first two exist.
    """
    images = np.arange(4 * 3 * 4, dtype=np.uint16).reshape(4, 3, 4)
    for i in (1, 2):
        with h5py.File(tmp_path / f"test_data_{i:06d}.h5", "w") as f:
            f["entry/data/data"] = images[2 * (i - 1) : 2 * i]
    with h5py.File(tmp_path / "test_master.h5", "w") as f:
        data = f.create_group("entry/data")
        data.attrs["NX_class"] = "NXdata"
        for i in (1, 2, 3):
            data[f"data_{i:06d}"] = h5py.ExternalLink(
                f"test_data_{i:06d}.h5", "/entry/data/data"
            )
    return tmp_path, images


def test_get_raw_data_with_missing_data_file(master_with_missing_data_file):
    tmp_path, images = master_with_missing_data_file
    with h5py.File(tmp_path / "test_master.h5") as f:
        nxdata = nxmx.NXdata(f["entry/data"])
        # The images in the data files that exist can be read, whichever file they are in
        for index in range(4):
            (raw_data,) = get_raw_data(nxdata, NXDETECTOR, index)
            np.testing.assert_array_equal(raw_data.as_numpy_array(), images[index])
        # Reading beyond them reaches the missing file
        with pytest.raises(KeyError):
            get_raw_data(nxdata, NXDETECTOR, 4)


def test_get_raw_data_with_data_file_sizes(master_with_missing_data_file):
    tmp_path, images = master_with_missing_data_file
    data_file_sizes = {}
    with h5py.File(tmp_path / "test_master.h5") as f:
        get_raw_data(nxmx.NXdata(f["entry/data"]), NXDETECTOR, 3, None, data_file_sizes)
    # Only the data files up to the one holding the image were opened
    assert data_file_sizes == {"data_000001": 2, "data_000002": 2}
    # With the sizes known, reading an image opens only the data file that holds it
    (tmp_path / "test_data_000001.h5").unlink()
    with h5py.File(tmp_path / "test_master.h5") as f:
        nxdata = nxmx.NXdata(f["entry/data"])
        for index in (2, 3):
            (raw_data,) = get_raw_data(nxdata, NXDETECTOR, index, None, data_file_sizes)
            np.testing.assert_array_equal(raw_data.as_numpy_array(), images[index])
    assert data_file_sizes == {"data_000001": 2, "data_000002": 2}
