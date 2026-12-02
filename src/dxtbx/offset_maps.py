"""
A per-process registry of the dx, dy offset maps read from files.

A detector with offset maps (OffsetPxMmStrategy) carries two arrays the size of
each panel. When detectors or imagesets are pickled to send them to another
process, maps read from a file are sent by reference to this registry:

- the arrays travel at most once in each pickle, however many detectors and
  imagesets in it share them;
- a process created by fork already has the maps, so it sends only the
  reference, for example when a worker returns results to its parent;
- the receiving process uses the copy it already has, else the arrays sent,
  else reads the file again if it is unchanged.

Maps are identified by the absolute path of their file and a hash of its
contents, so a file that is rewritten with different maps is a different
entry. Maps that were not read from a file are pickled as arrays.
"""

from __future__ import annotations

import hashlib
import logging
import os
import pickle
import threading

logger = logging.getLogger(__name__)

_lock = threading.Lock()
# The maps of each file, by (absolute path, hash of contents)
_maps = {}
# The keys of maps this process inherited by fork
_inherited = set()
# The key and panel index of each registered array, by flex array id
_arrays = {}


def _unpickle(content: bytes) -> tuple:
    maps = pickle.loads(content, encoding="bytes")
    # dials.import accepts a single map for a single-panel detector
    return tuple(maps) if isinstance(maps, (tuple, list)) else (maps,)


def _register(key: tuple, maps: tuple) -> tuple:
    _maps[key] = maps
    for index, array in enumerate(maps):
        _arrays[array.id()] = (key, index)
    return maps


def load(filename) -> tuple:
    """Return the maps in a pickle file, reading the file once per process.

    Returns:
        A tuple with one flex.double array per panel.
    """
    with open(filename, "rb") as f:
        content = f.read()
    key = (os.path.realpath(filename), hashlib.sha256(content).hexdigest())
    with _lock:
        if key in _maps:
            return _maps[key]
        return _register(key, _unpickle(content))


def get_reference(array):
    """Return a picklable reference to a registered map array.

    Returns:
        (key, panel index, maps), where maps is the registry's own tuple of
        arrays, or None if this process inherited them by fork. None if the
        array was not read with load().
    """
    with _lock:
        if array.id() not in _arrays:
            return None
        key, index = _arrays[array.id()]
        return key, index, None if key in _inherited else _maps[key]


def resolve_reference(key: tuple, maps: tuple | None) -> tuple:
    """Return the registered maps for a reference.

    The maps are the copy this process already has, else the maps sent with
    the reference, else the maps read again from the file if it has not
    changed.
    """
    with _lock:
        if key in _maps:
            return _maps[key]
        return _register(key, maps if maps is not None else _reread(key))


def _reread(key: tuple) -> tuple:
    filename, digest = key
    try:
        with open(filename, "rb") as f:
            content = f.read()
    except OSError as e:
        raise RuntimeError(
            f"The offset map {filename} is not loaded in this process and cannot be read"
        ) from e
    if hashlib.sha256(content).hexdigest() != digest:
        raise RuntimeError(f"The offset map {filename} has changed since it was read")
    logger.warning(f"Reading the offset map {filename} again in process {os.getpid()}")
    return _unpickle(content)


def _after_fork_in_child():
    global _lock
    _lock = threading.Lock()
    _inherited.update(_maps)


if hasattr(os, "register_at_fork"):
    os.register_at_fork(after_in_child=_after_fork_in_child)
