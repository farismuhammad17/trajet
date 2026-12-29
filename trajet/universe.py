# Copyright (c) 2026 Faris Muhammad
# SPDX-License-Identifier: MIT

from __future__ import annotations

import collections
import contextlib
import copy
import ctypes
import itertools
import operator
import os
import re
import threading
import warnings
from collections.abc import Iterable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import NamedTuple

import numpy as np

from trajet._lib import TrajetError, check, lib
from trajet.data import read_data
from trajet.compressed import CHUNK_SIZE, compression
from trajet.files import DumpFiles, default_threads, index_path, is_pattern, line_in

TJ_SCALED = 1  # tj_read_positions flags
TJ_SHIFT = 2
GROW_FROM = 16  # Frames timeseries makes room for at first, when they are not counted
RUN_ATOMS = 100_000     # Atoms, about, that one call reads when frames are small

# "auto" takes the first one a frame has
COORDINATE_CONVENTIONS = {
    "unscaled": ["x", "y", "z"],
    "scaled": ["xs", "ys", "zs"],
    "unwrapped": ["xu", "yu", "zu"],
    "scaled_unwrapped": ["xsu", "ysu", "zsu"],
}
IMAGE_COLUMNS = ["ix", "iy", "iz"]
VELOCITY_COLUMNS = ["vx", "vy", "vz"]
FORCE_COLUMNS = ["fx", "fy", "fz"]
COLUMN_GROUPS = {"velocities": VELOCITY_COLUMNS, "forces": FORCE_COLUMNS}

# Left out of additional_columns=True, as in MDAnalysis
MDANALYSIS_COLUMNS = {"id", *VELOCITY_COLUMNS, *FORCE_COLUMNS,
                      *(name for group in COORDINATE_CONVENTIONS.values() for name in group)}

SELECTION_RANGE = re.compile(r"^(-?\d+)(?:[:-](-?\d+))?$")

def column_names(columns: str | list[str]) -> list[str]:
    "timeseries's columns=, with velocities and forces spelled out"
    asked = [columns] if isinstance(columns, str) else list(columns)
    names = [name for item in asked for name in COLUMN_GROUPS.get(item, [item])]
    if "positions" in names:
        raise ValueError("positions are what timeseries reads without columns; as columns, "
                         "name them as the dump does, such as x y z, to get them unconverted")
    if not names or len(set(names)) != len(names):
        raise ValueError(f"columns must name at least one column, and each once, not {columns!r}")
    return names

def selection_mask(values: np.ndarray, selection: list[str], keyword: str) -> np.ndarray:
    mask = np.zeros(len(values), dtype=bool)
    for item in selection:
        match = SELECTION_RANGE.match(item)
        if not match:
            raise ValueError(f"cannot read {item!r} in a {keyword!r} selection")

        low = int(match.group(1))
        high = int(match.group(2)) if match.group(2) is not None else low
        mask |= (values >= low) & (values <= high)

    return mask

def box_vectors(box: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    "LAMMPS box to (origin, edge vectors); a triclinic box's bounds have the tilt in them"
    (xlo, xhi, xy), (ylo, yhi, xz), (zlo, zhi, yz) = box

    xlo -= min(0.0, xy, xz, xy + xz)
    xhi -= max(0.0, xy, xz, xy + xz)
    ylo -= min(0.0, yz)
    yhi -= max(0.0, yz)

    origin = np.array([xlo, ylo, zlo])
    vectors = np.array([
        [xhi - xlo, 0.0, 0.0],
        [xy, yhi - ylo, 0.0],
        [xz, yz, zhi - zlo],
    ])
    return origin, vectors

def vector_dimensions(vectors: np.ndarray) -> np.ndarray:
    "[lx, ly, lz, alpha, beta, gamma] from edge vectors"
    lx, ly, lz = vectors[0, 0], vectors[1, 1], vectors[2, 2]
    xy, xz, yz = vectors[1, 0], vectors[2, 0], vectors[2, 1]

    a = lx
    b = np.sqrt(ly ** 2 + xy ** 2)
    c = np.sqrt(lz ** 2 + xz ** 2 + yz ** 2)

    alpha = np.degrees(np.arccos((xy * xz + ly * yz) / (b * c)))
    beta = np.degrees(np.arccos(xz / c))
    gamma = np.degrees(np.arccos(xy / b))

    return np.array([a, b, c, alpha, beta, gamma])

def real_positions(coords: np.ndarray, images: np.ndarray | None, convention: str,
                   box: np.ndarray, shift: bool = False) -> np.ndarray:
    """
    Scaled and image-flag conversion in LAMMPS's order, the same arithmetic as the C core.
    Elementwise rather than @, which would start OpenBLAS threads on every core.
    """

    if images is None and not convention.startswith("scaled") and not shift:
        return coords

    origin, vectors = box_vectors(box)
    return real_positions_in(coords, images, convention.startswith("scaled"), origin, vectors,
                             shift)

def real_positions_in(coords: np.ndarray, images: np.ndarray | None, scaled: bool,
                      origin: np.ndarray, vectors: np.ndarray,
                      shift: bool = False) -> np.ndarray:
    xlo, ylo, zlo = origin
    lx, ly, lz = vectors[0, 0], vectors[1, 1], vectors[2, 2]
    xy, xz, yz = vectors[1, 0], vectors[2, 0], vectors[2, 1]

    x, y, z = coords[:, 0], coords[:, 1], coords[:, 2]
    if scaled:
        x = lx * coords[:, 0] + xy * coords[:, 1] + xz * coords[:, 2] + xlo
        y = ly * coords[:, 1] + yz * coords[:, 2] + ylo
        z = lz * coords[:, 2] + zlo
    if images is not None:
        x = x + lx * images[:, 0] + xy * images[:, 1] + xz * images[:, 2]
        y = y + ly * images[:, 1] + yz * images[:, 2]
        z = z + lz * images[:, 2]
    if shift:
        x, y, z = x - xlo, y - ylo, z - zlo

    return np.column_stack([x, y, z])

GROUPS = ("positions", "velocities", "forces")

class FramePlan(NamedTuple):
    "Where a frame's groups are, so that each can be read later"
    index: int
    n_atoms: int
    columns: dict       # Of each of GROUPS, image flags included; empty when it has none
    scaled: bool
    shift: bool
    box: np.ndarray

def group_property(name: str) -> property:
    def get(ts: "Timestep") -> np.ndarray | None:
        if name in ts._unread:
            ts._read(name)
        ts._used.add(name)
        return ts._arrays[name]

    def put(ts: "Timestep", values: np.ndarray | None) -> None:
        ts._arrays[name] = values
        ts._unread.discard(name)
        ts._used.add(name)

    return property(get, put)

class Timestep:
    """
    The current frame, refilled in place on every move: copy an array to keep it.

    positions, velocities and forces are parsed when first asked for. Every move after that
    reads the ones asked for so far, all at once, so arrays already handed out follow it.
    """

    def __init__(self, dt: float, source: "DumpReader | None" = None):
        self.frame = -1
        self.time = 0.0
        self.dt = dt
        self.n_atoms = 0
        self.dimensions = np.zeros(6)
        self.data = {}

        self._source = source
        self._plan = None
        self._arrays = dict.fromkeys(GROUPS)
        self._unread = set()    # Groups this frame has that were not parsed yet
        self._used = set()
        self._lock = threading.Lock()

    positions = group_property("positions")
    velocities = group_property("velocities")
    forces = group_property("forces")

    def __repr__(self):
        return f"<Timestep {self.frame} with {self.n_atoms} atoms>"

    def __getstate__(self) -> dict:
        "Copies and pickles hold the whole frame, and nothing of the file"
        for name in tuple(self._unread):
            self._read(name)
        return {**self.__dict__, '_source': None, '_plan': None, '_lock': None,
                '_arrays': dict(self._arrays), '_unread': set(), '_used': set(self._used)}

    def __setstate__(self, state: dict) -> None:
        self.__dict__.update(state, _lock=threading.Lock())

    def _read(self, name: str) -> None:
        with self._lock:
            if name not in self._unread:    # Another thread did
                return
            if self._source.closed:
                with self._source._reopen() as source:
                    source._read_groups(self._plan, [name], self._arrays)
            else:
                self._source._read_groups(self._plan, [name], self._arrays)
            self._unread.discard(name)

    @property
    def has_positions(self) -> bool:
        return self._has("positions")

    @property
    def has_velocities(self) -> bool:
        return self._has("velocities")

    @property
    def has_forces(self) -> bool:
        return self._has("forces")

    def _has(self, name: str) -> bool:
        return name in self._unread or self._arrays[name] is not None

class DumpReader:
    """
    LAMMPS dumps frame by frame, MDAnalysis style; see Universe for the arguments.
    Opening indexes every frame without parsing atoms, so any frame is a jump away.
    """

    def __init__(self, filename, additional_columns: list[str] | bool | None = None,
                 dt: float = 1.0, lammps_coordinate_convention: str = "auto",
                 unwrap_images: bool = False, cache_index: bool = True,
                 absolute_coordinates: bool = False, chunk_size: int = CHUNK_SIZE):
        if lammps_coordinate_convention not in ("auto", *COORDINATE_CONVENTIONS):
            raise ValueError(f"unknown lammps_coordinate_convention "
                             f"{lammps_coordinate_convention!r}")

        self.additional_columns = additional_columns
        self.lammps_coordinate_convention = lammps_coordinate_convention
        self.unwrap_images = unwrap_images
        self.absolute_coordinates = absolute_coordinates
        self._text = {}

        self._files = DumpFiles(filename, cache_index, chunk_size)
        self.filenames = self._files.filenames
        many = isinstance(filename, (list, tuple))
        self.filename = self.filenames[0] if many else os.fspath(filename)
        if not self._files.has(0):
            raise TrajetError(f"no complete frames in {self.filename}")

        missing = [name for name in self._asked_columns() if name not in self.columns(0)]
        if missing:
            warnings.warn("Some of the additional columns are not present in the file, they "
                          f"will be ignored: {missing}")

        columns = self.columns(0)
        self._image_columns(columns, self._coordinate_columns(columns)[1])      # Its error, now
        self.n_atoms = self._frame_info(0)[1]

        self._reopen = lambda: DumpReader(filename, additional_columns, dt,
                                          lammps_coordinate_convention, unwrap_images,
                                          cache_index, absolute_coordinates, chunk_size)
        # The Timestep reads through a copy that shares the files: with self it would make a
        # cycle, which holds the file mapped
        self._ts = Timestep(dt, copy.copy(self))
        self._unread = True     # Frame 0 is read when first asked for: timeseries never does
        self._first_read = threading.Lock()
        if self.compressed:
            # At hand now; later the stream would have to start over. A bad row is an error
            # when the frame is asked for, as in a plain dump
            with contextlib.suppress(TrajetError):
                self._read_frame(0, GROUPS)

    @property
    def ts(self) -> Timestep:
        "The current frame, 0 until another is read"
        if self._unread:
            with self._first_read:
                if self._unread and self.closed:
                    with self._reopen() as source:
                        self._ts = source.ts
                    self._unread = False
                elif self._unread:
                    self._read_frame(0)
        return self._ts

    @property
    def n_frames(self) -> int:
        "Of a compressed dump, known once its end is reached: asking earlier reads on to it"
        return len(self._files.frames)

    @property
    def truncated_frames(self) -> int:
        return self._files.truncated

    def __repr__(self):
        frames = self.n_frames if self._files.counted else "uncounted"
        return f"<DumpReader {self.filename!r} with {frames} frames of " \
               f"{self.n_atoms} atoms>"

    @property
    def dt(self) -> float:
        return self._ts.dt

    def __len__(self):
        return self.n_frames

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def close(self) -> None:
        self._files.close()

    @property
    def closed(self) -> bool:
        return self._files.closed

    @property
    def compressed(self) -> bool:
        return self._files.compressed

    @property
    def frame(self) -> int:
        return max(self._ts.frame, 0)

    def columns(self, index: int) -> list[str]:
        return self._files.columns(index)

    def is_text(self, name: str, index: int = 0) -> bool:
        "Whether a column holds text, judged once from its first value"
        if name not in self._text:
            columns = self.columns(index)
            first = self._files.read_text(index, columns.index(name))[:1]
            value = ctypes.c_double()
            raw = first[0].encode() if len(first) else b"0"
            self._text[name] = not lib.tj_parse_f64(raw, len(raw), ctypes.byref(value))
        return self._text[name]

    def read_text(self, index: int, name: str) -> np.ndarray:
        "A column as str, sorted by id"
        columns = self.columns(index)
        if name not in columns:
            raise KeyError(f"column {name!r} not in frame {index}; available: {columns}")
        return self._files.read_text(index, columns.index(name))

    def read_columns(self, index: int, names: list[str], out: np.ndarray | None = None,
                     dtype: type = np.float64, ids: np.ndarray | None = None) -> np.ndarray:
        """
        Numeric columns of a frame, sorted by id. dtype=np.int64 reads integers exactly;
        ids reads only those atoms (ascending, float64 only).
        """

        columns = self.columns(index)
        missing = [name for name in names if name not in columns]
        if missing:
            raise KeyError(f"column {missing[0]!r} not in frame {index}; available: {columns}")

        n_atoms = self._frame_info(index)[1]
        dtype = np.dtype(dtype)
        if dtype not in (np.float64, np.int64):
            raise ValueError(f"dtype must be float64 or int64, not {dtype}")
        if ids is not None:
            return self._read_ids(index, names, columns, np.asarray(ids), out, dtype)

        if out is None:
            out = np.empty((n_atoms, len(names)), dtype=dtype)
        elif out.dtype != dtype:
            raise ValueError(f"out has dtype {out.dtype}, expected {dtype}")

        col_indices = np.array([columns.index(name) for name in names], dtype=np.int32)
        try:
            return self._files.read(index, col_indices, dtype, out)
        except TrajetError as e:
            raise self._name_column(index, names, dtype, e) from None

    def _name_column(self, index: int, names: list[str], dtype: np.dtype,
                     error: TrajetError) -> TrajetError:
        "Names the column at fault when one fails on its own"
        text_hint = " (it holds text: read it with read_text)"
        if len(names) < 2:
            with contextlib.suppress(TrajetError):
                if self.is_text(names[0], index):
                    return TrajetError(f"{error} in column {names[0]!r}{text_hint}")
                if names[0] != "id" and "id" in self.columns(index):
                    self.read_columns(index, ["id"], dtype=np.int64)    # The rows are whole
                    return TrajetError(f"{error} in column {names[0]!r}")
            return error

        failing = []
        for name in names:
            try:
                self.read_columns(index, [name], dtype=dtype)
            except TrajetError:
                failing.append(name)
        if not failing or len(failing) == len(names):
            return error

        hint = text_hint if self.is_text(failing[0], index) else ""
        return TrajetError(f"{error} in column {failing[0]!r}{hint}")

    def _read_ids(self, index: int, names: list[str], columns: list[str], ids: np.ndarray,
                  out: np.ndarray | None, dtype: np.dtype) -> np.ndarray:
        if dtype != np.float64:
            raise ValueError("reading by ids gives float64 only")
        if ids.ndim != 1 or (len(ids) > 1 and np.any(np.diff(ids) <= 0)):
            raise ValueError("ids must be a 1D array, ascending with no repeats")

        ids = np.ascontiguousarray(ids, dtype=np.int64)
        if out is None:
            out = np.empty((len(ids), len(names)), dtype=np.float64)

        # No id column: 1, 2, ... in file order
        if "id" not in columns:
            n_atoms = self._frame_info(index)[1]
            if len(ids) and (ids[0] < 1 or ids[-1] > n_atoms):
                raise TrajetError(f"a selected atom id is not in this frame (frame {index})")
            out[:] = self.read_columns(index, names)[ids - 1]
            return out

        col_indices = np.array([columns.index(name) for name in names], dtype=np.int32)
        return self._files.read_ids(index, col_indices, ids, out)

    def _read_real(self, index: int, names: list[str], scaled: bool,
                   ids: np.ndarray | None = None, out: np.ndarray | None = None,
                   shift: bool | None = None) -> np.ndarray:
        """
        Real positions, converted in C while parsing; frames over several files go through
        real_positions instead.
        """

        shift = self._shift if shift is None else shift
        columns = self.columns(index)
        missing = [name for name in names if name not in columns]
        if missing:
            raise KeyError(f"column {missing[0]!r} not in frame {index}; available: {columns}")
        n_atoms, box = self._frame_info(index)[1:3]

        one = self._files.single(index)
        if not one or (ids is not None and "id" not in columns):
            table = self.read_columns(index, names, ids=ids)
            positions = real_positions(table[:, 0:3], table[:, 3:6] if len(names) == 6 else None,
                                       "scaled" if scaled else "unscaled", box, shift)
            if out is None:
                return positions
            out[:] = positions
            return out

        if ids is not None:
            ids = np.ascontiguousarray(ids, dtype=np.int64)
        rows = n_atoms if ids is None else len(ids)
        if out is None:
            out = np.empty((rows, 3), dtype=np.float64)

        handle, local, first_line, _holder = self._files.locate(*one)
        col_indices = np.array([columns.index(name) for name in names], dtype=np.int32)
        error_line = ctypes.c_int64()
        flags = (TJ_SCALED if scaled else 0) | (TJ_SHIFT if shift else 0)
        code = lib.tj_read_positions(handle, local, col_indices, len(col_indices),
                                     flags, None if ids is None else ids.ctypes.data,
                                     0 if ids is None else len(ids), out.ctypes.data,
                                     out.shape[0], error_line)
        if code:
            try:
                check(code, self._files.where(index, one[0],
                                              line_in(first_line, error_line.value)))
            except TrajetError as e:
                raise self._name_column(index, names, np.dtype(np.float64), e) from None

        return out

    @property
    def _shift(self) -> bool:
        return not self.absolute_coordinates

    def _shifts(self, origin: np.ndarray) -> bool:
        "Subtracting +0.0 changes no bit, so a box at +0.0 is skipped; -0.0 is not"
        return self._shift and origin.tobytes() != bytes(24)

    def _frame_info(self, index: int) -> tuple:
        return self._files.info(index)

    def _asked_columns(self) -> list[str]:
        if self.additional_columns in (None, True, False):
            return []
        return list(self.additional_columns)

    def _extra_columns(self, columns: list[str]) -> list[str]:
        if self.additional_columns is True:
            return [name for name in columns if name not in MDANALYSIS_COLUMNS]
        return [name for name in self._asked_columns() if name in columns]

    def _coordinate_columns(self, columns: list[str]) -> tuple[list[str], str | None]:
        convention = self.lammps_coordinate_convention
        for name, group in COORDINATE_CONVENTIONS.items():
            if convention in ("auto", name) and set(group) <= set(columns):
                return group, name

        return [], None

    def _image_columns(self, columns: list[str], convention: str | None) -> list[str]:
        "ix iy iz if asked for and the coordinates are wrapped"
        if not self.unwrap_images:
            return []
        if not set(IMAGE_COLUMNS) <= set(columns):
            raise ValueError("Trajectory must have image flag in order to unwrap.")
        return IMAGE_COLUMNS if convention in ("unscaled", "scaled") else []

    def _read_frame(self, index: int, groups: Iterable[str] = ()) -> Timestep:
        "Moves to a frame, parsing only these groups, those used so far and the extra columns"
        ts = self._ts
        step, n_atoms, box, triclinic = self._frame_info(index)
        columns = self.columns(index)
        origin, vectors = box_vectors(box)

        coords, convention = self._coordinate_columns(columns)
        plan = FramePlan(index, n_atoms, {
            'positions': coords + self._image_columns(columns, convention),
            'velocities': VELOCITY_COLUMNS if set(VELOCITY_COLUMNS) <= set(columns) else [],
            'forces': FORCE_COLUMNS if set(FORCE_COLUMNS) <= set(columns) else [],
        }, convention is not None and convention.startswith("scaled"), self._shifts(origin), box)

        extras = self._extra_columns(columns)
        texts = [name for name in extras if self.is_text(name, index)]
        extras = [name for name in extras if name not in texts]
        now = [name for name in GROUPS
               if plan.columns[name] and (name in ts._used or name in groups)]

        try:
            data = self._read_groups(plan, now, ts._arrays, extras)
            for name in texts:
                data[name] = self.read_text(index, name)
        except TrajetError:
            # Still at the frame before, whose arrays may be part overwritten
            if ts._plan:
                ts._unread.update(name for name in now if ts._plan.columns[name])
            raise

        ts.frame = index
        ts.n_atoms = n_atoms
        ts.time = step * ts.dt
        ts.dimensions = vector_dimensions(vectors)
        ts.data = {'step': step, 'time': step * ts.dt, **data}
        ts._plan = plan
        ts._unread = {name for name in GROUPS if plan.columns[name] and name not in now}
        for name in GROUPS:
            if not plan.columns[name]:
                ts._arrays[name] = None

        self._unread = False
        return ts

    def _read_groups(self, plan: FramePlan, groups: list[str], arrays: dict,
                     extras: list[str] = ()) -> dict:
        "Fills the arrays of these groups in one read, and returns the extra columns by name"
        for name in groups:
            if arrays[name] is None or arrays[name].shape != (plan.n_atoms, 3):
                arrays[name] = np.empty((plan.n_atoms, 3), dtype=np.float64)

        convert = plan.scaled or plan.shift or len(plan.columns['positions']) == 6
        if len(groups) == 1 and not extras:
            name, = groups
            array, columns = arrays[name], plan.columns[name]
            out = array if array.dtype == np.float64 and array.flags.carray else None
            if name == "positions" and convert:
                values = self._read_real(plan.index, columns, plan.scaled, out=out,
                                         shift=plan.shift)
            else:
                values = self.read_columns(plan.index, columns, out=out)
            if out is None:
                array[:] = values
            return {}

        # Each column once, even if wanted twice
        names = [column for name in groups for column in plan.columns[name]]
        unique = list(dict.fromkeys([*names, *extras]))
        if not unique:
            return {}
        table = self.read_columns(plan.index, unique)
        at = 0
        for name in groups:
            wanted = plan.columns[name]
            values = table[:, at:at + len(wanted)]
            at += len(wanted)
            if name == "positions" and convert:
                images = values[:, 3:6] if len(wanted) == 6 else None
                values = real_positions(values[:, 0:3], images,
                                        "scaled" if plan.scaled else "unscaled", plan.box,
                                        plan.shift)
            arrays[name][:] = values
        return {name: table[:, unique.index(name)].copy() for name in extras}

    def __getitem__(self, key: int | slice | list[int]):
        if isinstance(key, slice):
            return self._iter_frames(self._indices(key))
        if not isinstance(key, (int, np.integer)):
            return self._iter_frames(list(key))

        i = int(key)
        if i < 0:
            i += self.n_frames
        if not self._files.has(i):
            raise IndexError(f"frame {key} out of range for {self.n_frames} frames")

        return self._read_frame(i)

    def __iter__(self):
        return self._iter_frames(self._indices(slice(None)))

    def _indices(self, key: slice):
        "A slice's frames: a range, or if they are not counted yet an iterator that finds them"
        key.indices(0)      # Its errors
        start, stop, step = (None if value is None else operator.index(value)
                             for value in (key.start, key.stop, key.step))
        backward = min(start or 0, stop or 0, step or 1) < 0
        if self._files.counted or backward:
            return range(*key.indices(self.n_frames))

        start, step = start or 0, step or 1
        indices = itertools.count(start, step) if stop is None else range(start, stop, step)
        return itertools.takewhile(self._files.has, indices)

    def _iter_frames(self, indices):
        "Rewinds at the end, like MDAnalysis"
        try:
            for i in indices:
                yield self[i]
        finally:
            self.rewind()

    def next(self) -> Timestep:
        if not self._files.has(self.frame + 1):
            raise StopIteration
        return self._read_frame(self.frame + 1)

    def rewind(self) -> Timestep:
        return self._read_frame(0)

    def timeseries(self, atomgroup: "AtomGroup | None" = None, start: int | None = None,
                   stop: int | None = None, step: int | None = None, order: str = "fac",
                   out: np.ndarray | None = None, threads: int | None = None,
                   columns: str | list[str] | None = None) -> np.ndarray:
        """
        Positions over frames in one array, frames parsed in parallel. With an atomgroup only
        its rows are parsed. out can be any array, a memmap included; a C-contiguous float64
        one is filled in place. columns reads those instead, as the dump has them: names from
        it, "velocities" or "forces"; the last axis is then as long as there are names.
        """

        names = None if columns is None else column_names(columns)
        width = 3 if names is None else len(names)
        threads = threads or default_threads()
        if threads < 1:
            raise ValueError(f"threads must be >= 1, not {threads}")

        n_atoms, ids, order_back, every_id = self.n_atoms, None, None, None
        if atomgroup is not None:
            n_atoms = atomgroup.n_atoms
            if np.array_equal(atomgroup.indices, np.arange(self.n_atoms)):
                # All atoms: whole frames, by id only where the count changes
                every_id = atomgroup.ids
            else:
                ids, order_back = np.unique(atomgroup.ids, return_inverse=True)
                if len(ids) == n_atoms and np.array_equal(ids, atomgroup.ids):
                    order_back = None

        axes = ["fac".index(axis) for axis in order]
        indices = self._indices(slice(start, stop, step))
        growing = not isinstance(indices, range)
        if growing and (out is not None or axes[0] != 0):
            indices = range(*slice(start, stop, step).indices(self.n_frames))
            growing = False

        room = GROW_FROM if growing else len(indices)
        shape = tuple((room, n_atoms, width)[axis] for axis in axes)
        if out is None:
            out = np.empty(shape, dtype=np.float64)
        elif out.shape != shape:
            raise ValueError(f"out must have shape {shape} for order {order!r}")

        def fill(k: int, index: int) -> None:
            dest = np.transpose(out, np.argsort(axes))[k]
            self._read_into(index, dest, names, ids, order_back, every_id)

        if not growing:
            if (axes == [0, 1, 2] and out.dtype == np.float64 and out.flags.c_contiguous
                    and order_back is None and not self._files.compressed):
                self._fill_runs(out, indices, names, ids, fill, threads)
            else:
                self._fill(fill, enumerate(indices), min(threads, max(room, 1)))
            return out

        # Not counted yet: room is doubled as frames turn up, and what is left given back
        jobs, done = enumerate(indices), 0
        while True:
            done += self._fill(fill, itertools.islice(jobs, room - done), threads)
            if done < room:
                break
            room *= 2
            out.resize((room, *shape[1:]), refcheck=False)
        out.resize((done, *shape[1:]), refcheck=False)
        return out

    def _fill_runs(self, out: np.ndarray, indices: range, names: list[str] | None,
                   ids: np.ndarray | None, fill, threads: int) -> None:
        """
        As _fill, but many frames to a call: threads that come back for every small one would
        mostly wait for each other. What a call leaves, fill reads, or finds the error in.
        """

        frames = self._files.frames
        size = max(1, min(RUN_ATOMS // max(self.n_atoms, 1), len(indices) // (4 * threads)))
        ids = None if ids is None else np.ascontiguousarray(ids, dtype=np.int64)

        def run(k: int, _index: int) -> None:
            stop = min(k + size, len(indices))
            while k < stop:
                parts = [frames[index] for index in indices[k:stop]]
                k += self._read_run(parts, indices[k], names, ids, out[k:stop])
                if k < stop:
                    fill(k, indices[k])
                    k += 1

        starts = range(0, len(indices), size)
        self._fill(run, ((k, k) for k in starts), min(threads, max(len(starts), 1)))

    def _read_run(self, parts: list, index: int, names: list[str] | None,
                  ids: np.ndarray | None, out: np.ndarray) -> int:
        "How many of these frames, from index on, one call read into out"
        file, first = parts[0][0]
        step = parts[1][0][1] - first if len(parts) > 1 else 1
        if any(len(part) != 1 or part[0] != (file, first + k * step)
               for k, part in enumerate(parts)):
            return 0

        columns = self.columns(index)
        flags = -1
        if names is None:
            names, convention = self._coordinate_columns(columns)
            names = names + self._image_columns(columns, convention)
            scaled = (convention or "").startswith("scaled")
            if scaled or self._shift or len(names) == 6:
                flags = (TJ_SCALED if scaled else 0) | (TJ_SHIFT if self._shift else 0)
        if not names or not set(names) <= set(columns) or "id" not in columns and ids is not None:
            return 0

        handle, local, _first_line, _holder = self._files.locate(file, first)
        cols = np.array([columns.index(name) for name in names], dtype=np.int32)
        return lib.tj_read_run(handle, local, step, len(parts), cols, len(cols), flags,
                               None if ids is None else ids.ctypes.data, out.shape[1],
                               out.ctypes.data)

    def _fill(self, fill, jobs, threads: int) -> int:
        "Runs fill(k, index) for every job on that many threads; how many there were"
        if threads == 1:
            done = 0
            for k, index in jobs:
                fill(k, index)
                done += 1
            return done

        with ThreadPoolExecutor(threads) as pool:
            if not self._files.compressed:
                return len(list(pool.map(lambda job: fill(*job), jobs)))

            # Buffers are taken in order here and held until parsed: a thread that falls
            # behind would find its own gone, and start the stream over
            def held(_buffers: list, k: int, index: int) -> None:
                fill(k, index)

            running, done, error = collections.deque(), 0, None
            while True:
                try:
                    k, index = next(jobs)
                    running.append(pool.submit(held, self._files.hold(index), k, index))
                except StopIteration:
                    break
                except TrajetError as e:    # After those of the frames before it
                    error = e
                    break
                done += 1
                if len(running) > threads:
                    running.popleft().result()
            for future in running:
                future.result()
            if error:
                raise error
            return done

    def _read_into(self, index: int, dest: np.ndarray, names: list[str] | None = None,
                   ids: np.ndarray | None = None, order_back: np.ndarray | None = None,
                   every_id: np.ndarray | None = None) -> None:
        "A frame's named columns, or its positions, into dest"
        n_atoms = self._frame_info(index)[1]
        if ids is None and n_atoms != self.n_atoms and every_id is not None:
            ids = every_id
        elif ids is None and n_atoms != self.n_atoms:
            raise TrajetError(f"atom count changes at frame {index} "
                               f"({self.n_atoms} -> {n_atoms})")

        direct = dest.dtype == np.float64 and dest.flags.c_contiguous and order_back is None
        out = dest if direct else None
        if names is None:
            values = self._read_positions(index, ids, out)
        else:
            values = self.read_columns(index, names, out=out, ids=ids)

        if not direct:
            dest[:] = values if order_back is None else values[order_back]

    def _read_positions(self, index: int, ids: np.ndarray | None,
                        out: np.ndarray | None) -> np.ndarray:
        columns = self.columns(index)
        coords, convention = self._coordinate_columns(columns)
        if not coords:
            raise TrajetError(f"no position columns in frame {index}; available: {columns}")
        images = self._image_columns(columns, convention)

        scaled = convention.startswith("scaled")
        shift = self._shifts(box_vectors(self._frame_info(index)[2])[0])
        if images or scaled or shift:
            return self._read_real(index, coords + images, scaled, ids, out=out, shift=shift)
        return self.read_columns(index, coords, out=out, ids=ids)

class AtomGroup:
    "Atoms of a Universe; positions and the like come from the current frame."
    def __init__(self, universe: "Universe", indices: np.ndarray):
        self.universe = universe
        self.indices = indices

    def __repr__(self):
        return f"<AtomGroup with {self.n_atoms} atoms>"

    def __len__(self):
        return len(self.indices)

    def __getitem__(self, key) -> "AtomGroup":
        return AtomGroup(self.universe, self.indices[key])

    @property
    def n_atoms(self) -> int:
        return len(self.indices)

    @property
    def ids(self) -> np.ndarray:
        return self.universe._ids[self.indices]

    @property
    def types(self) -> np.ndarray | None:
        types = self.universe._types
        return None if types is None else types[self.indices]

    @property
    def resids(self) -> np.ndarray | None:
        return self._topology("_resids")

    @property
    def charges(self) -> np.ndarray | None:
        return self._topology("_charges")

    @property
    def masses(self) -> np.ndarray | None:
        return self._topology("_masses")

    @property
    def bonds(self) -> TopologyGroup | None:
        "Bonds touching this group, as in MDAnalysis"
        return self._touching("bonds")

    @property
    def angles(self) -> TopologyGroup | None:
        return self._touching("angles")

    @property
    def dihedrals(self) -> TopologyGroup | None:
        return self._touching("dihedrals")

    @property
    def impropers(self) -> TopologyGroup | None:
        return self._touching("impropers")

    def _topology(self, name: str) -> np.ndarray | None:
        values = getattr(self.universe, name)
        return None if values is None else values[self.indices]

    def _touching(self, name: str) -> TopologyGroup | None:
        group = self.universe._connections.get(name)
        if group is None:
            return None
        mask = np.isin(group.indices, self.indices).any(axis=1) if len(group) else \
            np.zeros(0, dtype=bool)
        return TopologyGroup(group.indices[mask], group.types[mask])

    @property
    def elements(self) -> np.ndarray | None:
        elements = self.universe._elements
        return None if elements is None else elements[self.indices]

    @property
    def positions(self) -> np.ndarray | None:
        return self._current("positions")

    @property
    def velocities(self) -> np.ndarray | None:
        return self._current("velocities")

    @property
    def forces(self) -> np.ndarray | None:
        return self._current("forces")

    def select_atoms(self, selection: str) -> "AtomGroup":
        """
        One keyword and its values, ranges inclusive:
        "all", "type 1 2", "id 1 5 10:20" (or 10-20), "index 0:99", "bynum 1:100"
        """

        keyword, *values = selection.split() or [""]
        if keyword == "all":
            return AtomGroup(self.universe, self.indices.copy())

        if keyword not in ("type", "id", "index", "bynum"):
            raise ValueError(f"unknown selection keyword {keyword!r}; "
                             f"use all, type, id, index or bynum")
        if not values:
            raise ValueError(f"{keyword!r} selection needs at least one value")
        # else "type 2 and id 5" reads "and", "id" and "5" as types
        joined = [value for value in values if value in ("and", "or", "not")]
        if joined:
            raise ValueError(f"{joined[0]!r} is not supported: select each part on its own "
                             f"and combine the groups' ids")

        if keyword == "type":
            if self.types is None:
                raise ValueError("this dump has no type column")
            mask = np.isin(self.types, values)
        else:
            numbers = {'id': self.ids, 'index': self.indices, 'bynum': self.indices + 1}
            mask = selection_mask(numbers[keyword], values, keyword)

        return AtomGroup(self.universe, self.indices[mask])

    def _current(self, name: str) -> np.ndarray | None:
        values = getattr(self.universe.trajectory.ts, name)
        return None if values is None else values[self.indices]

class TopologyGroup:
    "Bonds, angles, dihedrals or impropers: .indices into the atoms, and .types."
    def __init__(self, indices: np.ndarray, types: np.ndarray):
        self.indices = indices
        self.types = types

    def __repr__(self):
        return f"<TopologyGroup containing {len(self)} entries>"

    def __len__(self):
        return len(self.indices)

class DataReader:
    "A data file's one frame, as a trajectory."
    def __init__(self, filename: str, data: dict, dt: float, unwrap_images: bool):
        self.filename = filename
        self.filenames = [filename]
        self.n_frames = 1
        self.n_atoms = len(data['ids'])
        self.truncated_frames = 0

        (xlo, xhi, xy), (ylo, yhi, xz), (zlo, zhi, yz) = data['box']
        origin = np.array([xlo, ylo, zlo])
        vectors = np.array([[xhi - xlo, 0.0, 0.0], [xy, yhi - ylo, 0.0], [xz, yz, zhi - zlo]])

        positions = data['positions']
        if unwrap_images:
            if data['images'] is None:
                raise ValueError("Trajectory must have image flag in order to unwrap.")
            positions = real_positions_in(positions, data['images'].astype(np.float64), False,
                                          origin, vectors)

        self.ts = Timestep(dt)
        self.ts.frame = 0
        self.ts.n_atoms = self.n_atoms
        self.ts.positions = positions
        self.ts.velocities = data['velocities']
        self.ts.dimensions = vector_dimensions(vectors)
        self.ts.data = {'step': 0, 'time': 0.0}

    def __repr__(self):
        return f"<DataReader {self.filename!r} with 1 frame of {self.n_atoms} atoms>"

    @property
    def dt(self) -> float:
        return self.ts.dt

    def __len__(self):
        return 1

    def __iter__(self):
        yield self.ts

    def __getitem__(self, key):
        if isinstance(key, (int, np.integer)):
            if key not in (0, -1):
                raise IndexError(f"frame {key} out of range for 1 frame")
            return self.ts
        frames = range(1)[key] if isinstance(key, slice) else list(key)
        return iter([self[k] for k in frames])

    @property
    def frame(self) -> int:
        return 0

    def next(self) -> Timestep:
        raise StopIteration

    def rewind(self) -> Timestep:
        return self.ts

    def close(self) -> None:
        pass

    def timeseries(self, atomgroup: "AtomGroup | None" = None, start: int | None = None,
                   stop: int | None = None, step: int | None = None, order: str = "fac",
                   out: np.ndarray | None = None, threads: int | None = None,
                   columns: str | list[str] | None = None) -> np.ndarray:
        values = self.ts.positions
        if columns is not None:
            names = column_names(columns)
            has = VELOCITY_COLUMNS if self.ts.velocities is not None else []
            missing = [name for name in names if name not in has]
            if missing:
                raise KeyError(f"column {missing[0]!r} not in the data file; available: {has}")
            values = self.ts.velocities[:, [has.index(name) for name in names]]

        atoms = slice(None) if atomgroup is None else atomgroup.indices
        frames = values[atoms][np.newaxis][slice(start, stop, step)]
        result = np.transpose(frames, ["fac".index(axis) for axis in order])
        if out is None:
            return np.ascontiguousarray(result)
        out[:] = result
        return out

DATA_ATOMS_LINE = re.compile(rb"^\s*\d+\s+atoms\s*(#.*)?$")

def is_data_file(path) -> bool:
    "No ITEM: at the start, and an N atoms header line"
    if isinstance(path, (list, tuple)):
        return False
    path = os.fspath(path)
    if is_pattern(path) or not os.path.isfile(path) or compression(path):
        return False
    with open(path, "rb") as f:
        if f.readline().startswith(b"ITEM:"):
            return False
        for _ in range(100):
            line = f.readline()
            if not line:
                break
            if DATA_ATOMS_LINE.match(line):
                return True
    return False

class Universe:
    """
    LAMMPS output opened MDAnalysis style: a topology, then coordinates.

        Universe("run.lammpstrj")
        Universe("system.data", "run.lammpstrj")
        Universe("system.data", "a.lammpstrj", "b.lammpstrj")
        Universe("system.data")
        Universe("dump.*.lammpstrj")        * timestep, % processor; or a list

    Positions are shifted so the box starts at 0, as in MDAnalysis; absolute_coordinates=True
    keeps LAMMPS's own. atom_style takes a style name ("full") or MDAnalysis's fields.

    Dumps compressed with gzip (.gz) or zstd (.zst) are read as they are, found by their first
    bytes: Python decompresses chunk_size bytes at a time (64 KiB) into a buffer the C core
    parses in place. They read front to back: going back to an earlier frame starts over, and
    len(u.trajectory) before the end was reached reads on to it.
    """

    def __init__(self, *files, additional_columns: list[str] | bool | None = None,
                 dt: float = 1.0, lammps_coordinate_convention: str = "auto",
                 unwrap_images: bool = False, cache_index: bool = True,
                 absolute_coordinates: bool = False, chunk_size: int = CHUNK_SIZE,
                 atom_style: str | None = None, topology_format: str | None = None,
                 format: str | None = None):
        if not files:
            raise TypeError("Universe needs a topology or dump file")
        if topology_format not in (None, "DATA", "LAMMPSDUMP"):
            raise ValueError(f"topology_format must be 'DATA' or 'LAMMPSDUMP', not "
                             f"{topology_format!r}")
        if format not in (None, "LAMMPSDUMP"):
            raise ValueError(f"trajet reads LAMMPS dumps only, not format {format!r}")

        topology, coordinates = files[0], list(files[1:])
        if len(coordinates) == 1:
            coordinates = coordinates[0]
        options = {'additional_columns': additional_columns, 'dt': dt,
                   'lammps_coordinate_convention': lammps_coordinate_convention,
                   'unwrap_images': unwrap_images, 'cache_index': cache_index,
                   'absolute_coordinates': absolute_coordinates, 'chunk_size': chunk_size}
        is_data = topology_format == "DATA" or (topology_format is None and is_data_file(topology))

        self.filename = os.fspath(topology) if not isinstance(topology, (list, tuple)) \
            else os.fspath(topology[0])
        self._resids = self._charges = self._masses = None
        self._connections = {}

        if is_data:
            data = read_data(self.filename, atom_style)
            self._first = {'id': data['ids'], 'type': data['types'], 'element': None}
            self._resids, self._charges, self._masses = data['resids'], data['charges'], \
                data['masses']
            self._connections = {name: TopologyGroup(*data[name])
                                 for name in ("bonds", "angles", "dihedrals", "impropers")}
            if coordinates:
                self.trajectory = DumpReader(coordinates, **options)
            else:
                self.trajectory = DataReader(self.filename, data, dt, unwrap_images)
        else:
            self.trajectory = DumpReader(coordinates or topology, **options)
            self._first = {}
            self._reopen = lambda: DumpReader(topology, cache_index=cache_index,
                                              chunk_size=chunk_size)
            if coordinates:
                with self._reopen() as source:
                    self._first = {name: first_column(source, name) for name in FIRST_COLUMNS}
            elif self.trajectory.compressed:
                # Frame 0 is at hand now; later it could mean decompressing up to here again
                for name in FIRST_COLUMNS:
                    with contextlib.suppress(TrajetError):      # Raised when asked for
                        self._first[name] = first_column(self.trajectory, name)

        if coordinates and isinstance(self.trajectory, DumpReader):
            ids = first_column(self.trajectory, "id")
            if not np.array_equal(ids, self._ids):
                raise ValueError(f"the topology has {len(self._ids)} atoms and the first frame of "
                                 f"the trajectory {len(ids)}, or other ids: they must be the "
                                 f"same atoms")
            if self._elements is None:
                self._first['element'] = first_column(self.trajectory, "element")

        self._every_index = np.arange(self.trajectory.n_atoms)

    def __repr__(self):
        return f"<Universe with {self.atoms.n_atoms} atoms>"

    def _first_column(self, name: str) -> np.ndarray | None:
        "A dump's ids, types or elements, read when first asked for: many scripts never do"
        if name not in self._first:
            if self.trajectory.closed:
                with self._reopen() as source:
                    self._first[name] = first_column(source, name)
            else:
                self._first[name] = first_column(self.trajectory, name)
        return self._first[name]

    @property
    def _ids(self) -> np.ndarray:
        return self._first_column("id")

    @property
    def _types(self) -> np.ndarray | None:
        return self._first_column("type")

    @property
    def _elements(self) -> np.ndarray | None:
        return self._first_column("element")

    @property
    def atoms(self) -> AtomGroup:
        "A new group each time: keeping one would make a cycle that holds the file mapped"
        return AtomGroup(self, self._every_index)

    def select_atoms(self, selection: str) -> AtomGroup:
        return self.atoms.select_atoms(selection)

    @property
    def bonds(self) -> TopologyGroup | None:
        return self._connections.get("bonds")

    @property
    def angles(self) -> TopologyGroup | None:
        return self._connections.get("angles")

    @property
    def dihedrals(self) -> TopologyGroup | None:
        return self._connections.get("dihedrals")

    @property
    def impropers(self) -> TopologyGroup | None:
        return self._connections.get("impropers")

FIRST_COLUMNS = ("id", "type", "element")

def first_column(reader: DumpReader, name: str) -> np.ndarray | None:
    "One of FIRST_COLUMNS in frame 0, sorted by id; no id column numbers 1, 2, ..."
    present = name in reader.columns(0)
    if name == "id":
        if not present:
            return np.arange(1, reader._frame_info(0)[1] + 1, dtype=np.int64)
        return reader.read_columns(0, ["id"], dtype=np.int64)[:, 0]
    return reader.read_text(0, name) if present else None
