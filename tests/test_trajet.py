# Copyright (c) 2026 Faris Muhammad
# SPDX-License-Identifier: MIT

from __future__ import annotations

import atexit
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

# The source tree's trajet if built there (make), else the installed one
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
if any(os.path.exists(os.path.join(ROOT, "trajet", name))
       for name in ("_trajet.so", "_trajet.dylib", "_trajet.dll")):
    sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import trajet
from make_dump import write_dump

TMP_DIR = tempfile.mkdtemp()
# Windows can't delete a dump that is still mapped, so those stay
atexit.register(shutil.rmtree, TMP_DIR, ignore_errors=True)
passed = 0

def check(name: str, **kw) -> None:
    "Writes a dump and checks every frame read back"
    global passed
    path = os.path.join(TMP_DIR, name + ".lammpstrj")
    truth = write_dump(path, **kw)

    with trajet.Universe(path, absolute_coordinates=True, additional_columns=True).trajectory as reader:
        assert len(reader) == len(truth), (name, len(reader), len(truth))
        if kw.get("truncate_last"):
            assert reader.truncated_frames == 1, name

        for ts, expected in zip(reader, truth):
            columns = expected['columns']
            table = expected['table']
            if "id" in columns:
                table = table[np.argsort(table[:, columns.index("id")])]

            assert ts.data['step'] == expected['timestep'], name
            assert ts.n_atoms == expected['n_atoms'], name
            assert reader.columns(ts.frame) == columns, (name, reader.columns(ts.frame))

            for attr, group in (("positions", ["x", "y", "z"]), ("velocities", ["vx", "vy", "vz"]),
                                ("forces", ["fx", "fy", "fz"])):
                if set(group) <= set(columns):
                    expected_values = table[:, [columns.index(c) for c in group]]
                    assert np.array_equal(getattr(ts, attr), expected_values), (name, attr)
                else:
                    assert getattr(ts, attr) is None, (name, attr)

            for column in columns:
                if column not in ("id", "type", "x", "y", "z", "vx", "vy", "vz", "fx", "fy", "fz"):
                    assert np.array_equal(ts.data[column], table[:, columns.index(column)]), name

            if kw.get("triclinic"):
                assert ts.dimensions[0] == 52.25, (name, ts.dimensions)
                assert np.isclose(ts.dimensions[1], np.sqrt(53.875 ** 2 + 0.25 ** 2)), name
            else:
                assert np.array_equal(ts.dimensions, [50, 50, 50, 90, 90, 90]), name

    passed += 1

# Single quirks
check("basic")
check("sorted_input", shuffle=False)
check("triclinic", triclinic=True)
check("id_gaps", id_gaps=True)
check("varying", varying_atoms=True, n_frames=6)
check("extra_items", extra_items=True)
check("crlf", crlf=True)
check("truncated", truncate_last=True, n_frames=4)
check("no_final_newline", no_final_newline=True)
check("many_columns", columns=("id", "type", "x", "y", "z", "vx", "vy", "vz", "fx", "fy", "fz", "c_pe"))
check("no_id", columns=("type", "x", "y", "z"), shuffle=False)
check("one_atom", n_atoms=1)

# Random mixes of quirks
for seed in range(40):
    rng = np.random.default_rng(1000 + seed)
    check(
        f"fuzz{seed}",
        seed=seed,
        n_frames=int(rng.integers(1, 6)),
        n_atoms=int(rng.integers(6, 300)),
        triclinic=bool(rng.integers(2)),
        id_gaps=bool(rng.integers(2)),
        varying_atoms=bool(rng.integers(2)),
        extra_items=bool(rng.integers(2)),
        crlf=bool(rng.integers(2)),
        no_final_newline=bool(rng.integers(2)),
    )

def new_path(name: str) -> str:
    "A dump not written before: Windows can't overwrite one that is still mapped"
    new_path.count += 1
    return os.path.join(TMP_DIR, f"{name}_{new_path.count}.lammpstrj")

new_path.count = 0

# Rows are read 64 at a time and numbers two at a time: every size around that, in the number
# styles that pair, that never do, and mixed, with ids in order, shuffled, with gaps and absent.
# Then one bad row, wherever it is, is the row named
def write_rows(path: str, header: str, rows: list[str]) -> None:
    with open(path, "w") as f:
        f.write(f"ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n{len(rows)}\n"
                "ITEM: BOX BOUNDS pp pp pp\n0 50\n0 50\n0 50\n"
                f"ITEM: ATOMS {header}\n" + "".join(row + "\n" for row in rows))

def mixed(value: float) -> str:
    return ("%g", "%.17g", "%.3f", "%e", "%.0f", "%.8f")[int(abs(value) * 1e6) % 6] % value

rng = np.random.default_rng(64)
for n in (1, 2, 3, 63, 64, 65, 127, 128, 129, 200):
    for style in ("%g", "%.8f", "%.17g", mixed):
        write = style if callable(style) else style.__mod__
        values = rng.normal(0, 1, (n, 4)) * [1, 10, 1000, 0.01]
        text = [[write(v) for v in row] for row in values]
        for ids in (np.arange(1, n + 1), rng.permutation(n) + 1, rng.permutation(n) * 3 + 5, None):
            lead = [""] * n if ids is None else [f"{i} " for i in ids]
            path = new_path("batches")
            write_rows(path, ("" if ids is None else "id ") + "x y z q",
                       [lead[r] + " ".join(text[r]) for r in range(n)])
            order = np.arange(n) if ids is None else np.argsort(ids)
            truth = np.array([[float(v) for v in row] for row in text])[order]
            u = trajet.Universe(path, cache_index=False)
            assert u.trajectory.timeseries(columns=["x", "y", "z", "q"])[0].tobytes() \
                   == truth.tobytes(), (n, style)
            assert u.trajectory.timeseries()[0].tobytes() == truth[:, :3].tobytes(), (n, style)

for n, bad in ((1, 0), (64, 63), (65, 64), (130, 0), (130, 63), (130, 64), (130, 129)):
    for fault in ("{} 1.5 2.5x 3.5", "{} 1.5 2.5", "{} 1.5 2.5 3.5 4.5", "{}.5 1.5 2.5 3.5"):
        rows = [f"{r + 1} 1.5 2.5 3.5" for r in range(n)]
        rows[bad] = fault.format(bad + 1)
        path = new_path("batches")
        write_rows(path, "id x y z", rows)
        try:
            trajet.Universe(path, cache_index=False).trajectory.timeseries()
        except trajet.TrajetError as e:
            assert f"line {bad + 10})" in str(e), (n, bad, fault, e)
        else:
            raise AssertionError((n, bad, fault))
passed += 1

# More columns named than the rows have, in the second frame
path = os.path.join(TMP_DIR, "bad.lammpstrj")
write_dump(path)
with open(path) as f:
    text = f.read()

header = "ITEM: ATOMS id type x y z"
second = text.index(header, text.index(header) + 1)
with open(path, "w") as f:
    f.write(text[:second] + header + " extra" + text[second + len(header):])

u = trajet.Universe(path)
try:
    u.trajectory[1].positions
    raise AssertionError("row with missing column should fail")
except trajet.TrajetError:
    pass
u.trajectory[2]
u.trajectory.close()  # Windows can't overwrite a mapped file

# Not a dump at all
with open(path, "w") as f:
    f.write("not a dump file\n")
try:
    trajet.Universe(path)
    raise AssertionError("garbage should fail")
except trajet.TrajetError:
    pass

# General triclinic boxes (dump_modify triclinic/general yes): edge vectors and origin, refused
GENERAL = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS abc origin pp pp pp
10.0 0.0 0.0 0.0
2.0 9.0 0.0 0.0
1.0 1.0 8.0 0.0
ITEM: ATOMS id type x y z
1 1 1.0 2.0 3.0
2 1 8.0 7.5 7.0
"""
with open(path, "w") as f:
    f.write(GENERAL)
try:
    trajet.Universe(path, cache_index=False)
    raise AssertionError("general triclinic box should fail")
except trajet.TrajetError as e:
    assert "general triclinic" in str(e), e

# A box line with more numbers than its header says
for box in ("pp pp pp", "xy xz yz pp pp pp"):
    lines = ["0.0 10.0 0.0", "0.0 9.0 0.0", "0.0 8.0 0.0"]
    if box == "pp pp pp":
        lines = [line.rsplit(" ", 1)[0] for line in lines]
    lines[1] += " 4.0"
    with open(path, "w") as f:
        f.write(GENERAL.replace("abc origin pp pp pp", box)
                .replace("10.0 0.0 0.0 0.0\n2.0 9.0 0.0 0.0\n1.0 1.0 8.0 0.0", "\n".join(lines)))
    try:
        trajet.Universe(path, cache_index=False)
        raise AssertionError(f"extra number on a {box!r} box line should fail")
    except trajet.TrajetError as e:
        assert "malformed dump header" in str(e), e

# A dropped Universe unmaps its file without waiting for the garbage collector
import gc
import weakref

path = os.path.join(TMP_DIR, "dropped.lammpstrj")
write_dump(path, n_frames=2, n_atoms=20)
gc.disable()
try:
    u = trajet.Universe(path)
    u.atoms.positions
    reader = weakref.ref(u.trajectory)
    del u
    assert reader() is None, "a dropped Universe should close its file without gc"
finally:
    gc.enable()

# Moving around the trajectory, atoms and timeseries
path = os.path.join(TMP_DIR, "all.lammpstrj")
truth = write_dump(path, n_frames=5, n_atoms=50)
u = trajet.Universe(path)

assert u.atoms.n_atoms == 50 and len(u.atoms[:10]) == 10
assert np.array_equal(u.atoms.ids, np.arange(1, 51))
assert u.atoms.types.dtype.kind == "U"

positions = u.trajectory.timeseries()
assert positions.shape == (5, 50, 3)
assert u.trajectory.timeseries(order="afc").shape == (50, 5, 3)

ts = u.trajectory[3]
assert ts.frame == 3 and u.trajectory.frame == 3
assert np.array_equal(u.atoms.positions, positions[3])
assert np.array_equal(u.atoms[5:8].positions, positions[3, 5:8])

assert u.trajectory.next().frame == 4
try:
    u.trajectory.next()
    raise AssertionError("next past the end should stop")
except StopIteration:
    pass

assert u.trajectory[-1].frame == 4
assert [ts.frame for ts in u.trajectory[::2]] == [0, 2, 4]
assert [ts.frame for ts in u.trajectory[[1, 3]]] == [1, 3]
assert u.trajectory.frame == 0  # iteration rewinds

try:
    u.trajectory.read_columns(0, ["nope"])
    raise AssertionError
except KeyError:
    pass

# Bad rows say where they are
path = os.path.join(TMP_DIR, "bad_line.lammpstrj")
write_dump(path, crlf=False)
with open(path) as f:
    text = f.read()

second = text.index(header, text.index(header) + 1)
with open(path, "w") as f:
    f.write(text[:second] + header + " extra" + text[second + len(header):])

first_row_line = text[:second].count("\n") + 2
try:
    trajet.Universe(path).trajectory[1].positions
    raise AssertionError("bad row should fail")
except trajet.TrajetError as e:
    assert f"line {first_row_line})" in str(e), str(e)

# timeseries: threads change nothing, out is filled in place, memmaps spill to .npy
path = os.path.join(TMP_DIR, "series.lammpstrj")
write_dump(path, n_frames=12, n_atoms=400, triclinic=True)
u = trajet.Universe(path)

single = u.trajectory.timeseries(threads=1)
many = u.trajectory.timeseries(threads=8)
assert np.array_equal(single, many)
for ts in u.trajectory:
    assert np.array_equal(ts.positions, single[ts.frame])

out = np.empty((12, 400, 3))
assert u.trajectory.timeseries(out=out) is out and np.array_equal(out, single)

out = np.empty((400, 12, 3))
u.trajectory.timeseries(order="afc", out=out)
assert np.array_equal(out, single.transpose(1, 0, 2))

npy = os.path.join(TMP_DIR, "series.npy")
spill = np.lib.format.open_memmap(npy, mode="w+", dtype=np.float64, shape=(6, 400, 3))
u.trajectory.timeseries(step=2, out=spill)
spill.flush()
del spill
assert np.array_equal(np.load(npy, mmap_mode="r"), single[::2])

try:
    u.trajectory.timeseries(out=np.empty((3, 3)))
    raise AssertionError("wrong out shape should fail")
except ValueError:
    pass

def expected_positions(table: np.ndarray, columns: list[str], box: list, unwrap: bool) -> np.ndarray:
    "Positions the way LAMMPS computes them, written out on their own as a check"
    (xlo_b, xhi_b, xy), (ylo_b, yhi_b, xz), (zlo, zhi, yz) = box
    xlo = xlo_b - min(0.0, xy, xz, xy + xz)
    xhi = xhi_b - max(0.0, xy, xz, xy + xz)
    ylo = ylo_b - min(0.0, yz)
    yhi = yhi_b - max(0.0, yz)
    lx, ly, lz = xhi - xlo, yhi - ylo, zhi - zlo

    col = {name: table[:, columns.index(name)] for name in columns}
    if "xs" in col:
        x = lx * col["xs"] + xy * col["ys"] + xz * col["zs"] + xlo
        y = ly * col["ys"] + yz * col["zs"] + ylo
        z = lz * col["zs"] + zlo
    else:
        x, y, z = col["x"], col["y"], col["z"]

    if unwrap:
        x = x + lx * col["ix"] + xy * col["iy"] + xz * col["iz"]
        y = y + ly * col["iy"] + yz * col["iz"]
        z = z + lz * col["iz"]

    return np.column_stack([x, y, z])

TRICLINIC_BOX = [(-1.5, 51.5, 0.25), (-2.0, 52.0, -0.5), (0.0, 50.0, 0.125)]
ORTHOGONAL_BOX = [(0.0, 50.0, 0.0), (0.0, 50.0, 0.0), (-25.0, 25.0, 0.0)]

# Scaled coordinates and image flags
for name, columns, unwrap in [
    ("scaled", ("id", "xs", "ys", "zs"), False),
    ("images", ("id", "x", "y", "z", "ix", "iy", "iz"), True),
    ("scaled_images", ("id", "xs", "ys", "zs", "ix", "iy", "iz"), True),
]:
    for triclinic in (False, True):
        path = os.path.join(TMP_DIR, f"{name}_{triclinic}.lammpstrj")
        truth = write_dump(path, n_frames=2, n_atoms=60, columns=columns, triclinic=triclinic)
        box = TRICLINIC_BOX if triclinic else ORTHOGONAL_BOX

        u = trajet.Universe(path, absolute_coordinates=True, unwrap_images=unwrap)
        series = u.trajectory.timeseries()
        for ts, expected in zip(u.trajectory, truth):
            table = expected['table'][np.argsort(expected['table'][:, 0])]
            want = expected_positions(table, list(columns), box, unwrap)
            assert np.array_equal(ts.positions, want), (name, triclinic)
            assert np.array_equal(series[ts.frame], ts.positions), (name, triclinic)

# Positions converted in C are the same bytes real_positions gives, -0.0 included, on
# every id layout, selections and broken rows
from trajet.universe import real_positions

rng = np.random.default_rng(5)
for case in range(40):
    path = os.path.join(TMP_DIR, f"convert_{case}.lammpstrj")
    scaled = case % 2 == 0
    names = ["xs", "ys", "zs"] if scaled else ["x", "y", "z"]
    if rng.random() < 0.7:
        names += ["ix", "iy", "iz"]
    n = int(rng.integers(1, 50))
    first = int(rng.choice([1, 1, 0, 7]))
    ids = rng.permutation(np.arange(first, first + n))
    if rng.random() < 0.2:
        ids = rng.choice(np.arange(1, 4 * n + 2), size=n, replace=False)

    with open(path, "w") as f:
        for step in range(2):
            lo = rng.choice([0.0, -0.0, 1.0], 3) * rng.normal(0, 20, 3)
            hi = lo + rng.uniform(1, 60, 3)
            tilt = rng.choice([0.0, -0.0, 1.0], 3) * rng.normal(0, 5, 3)
            f.write(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n{n}\n")
            f.write("ITEM: BOX BOUNDS xy xz yz pp pp pp\n")
            for k in range(3):
                f.write(f"{float(lo[k])!r} {float(hi[k])!r} {float(tilt[k])!r}\n")
            f.write("ITEM: ATOMS id " + " ".join(names) + "\n")
            for i in ids:
                values = [str(i)]
                for name in names:
                    if name.startswith("i"):
                        values.append(str(rng.integers(-3, 4)))
                    else:
                        values.append(repr(float(rng.choice([0.0, -0.0, rng.uniform(-1.5, 1.5),
                                                              rng.normal(0, 30)]))))
                f.write(" ".join(values) + "\n")
    if rng.random() < 0.15:
        lines = open(path).read().split("\n")
        lines[-2 - int(rng.integers(0, n))] += " junk"
        open(path, "w").write("\n".join(lines))

    for absolute in (False, True):
        reader = trajet.Universe(path, cache_index=False, absolute_coordinates=absolute).trajectory
        for i in range(len(reader)):
            box = reader._frame_info(i)[2]
            coords = "scaled" if scaled else "unscaled"
            picked = np.sort(ids)[::3]
            for subset in (None, picked):
                try:
                    table = reader.read_columns(i, names, ids=subset)
                    want = real_positions(table[:, 0:3], table[:, 3:6] if len(names) == 6 else None,
                                          coords, box, shift=not absolute)
                except trajet.TrajetError as e:
                    want = str(e)
                try:
                    got = reader._read_real(i, names, scaled, ids=subset)
                except trajet.TrajetError as e:
                    got = str(e)
                if isinstance(want, str) or isinstance(got, str):
                    assert want == got, (path, i, want, got)
                elif want.tobytes() != got.tobytes():
                    bad = np.argwhere(want.view(np.int64) != got.view(np.int64))[0]
                    w, g = want[tuple(bad)], got[tuple(bad)]
                    raise AssertionError(
                        f"{path} frame {i}, every atom: {subset is None}, columns {names}, "
                        f"absolute {absolute}: row {bad[0]} axis {bad[1]} wants {w!r} "
                        f"({float(w).hex()}), got {g!r} ({float(g).hex()}); box {box.tolist()}; "
                        f"row read {table[bad[0]].tolist()}")

# Images ignored unless asked for; unscaled positions stay as parsed
path = os.path.join(TMP_DIR, "images_off.lammpstrj")
truth = write_dump(path, n_frames=1, n_atoms=30, columns=("id", "x", "y", "z", "ix", "iy", "iz"))
table = truth[0]['table'][np.argsort(truth[0]['table'][:, 0])]
assert np.array_equal(trajet.Universe(path, absolute_coordinates=True).atoms.positions, table[:, 1:4])

try:
    trajet.Universe(path, lammps_coordinate_convention="nope")
    raise AssertionError("unknown convention should fail")
except ValueError:
    pass

# Every number form against Python's float()
ODD_NUMBERS = [
    ".5", "5.", "-.5", "+1.0", "1e-05", "1E+300", "-0.0", "0e99999", "007.50",
    "4.9406564584124654e-324", "2.2250738585072011e-308", "1.7976931348623157e308",
    "1e-400", "1e400", "-1e400", "9007199254740993", "9007199254740993e-22",
    "0.1234567890123456789012345", "123456789012345678901234567890",
    "1." + "0" * 80 + "1", "inf", "-inf", "Infinity", "nan", "-nan", "NaN",
]

def write_rows(path: str, header: str, rows: list[str]) -> None:
    with open(path, "w") as f:
        f.write(f"ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n{len(rows)}\n")
        f.write("ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n")
        f.write(f"ITEM: ATOMS {header}\n" + "\n".join(rows) + "\n")

path = os.path.join(TMP_DIR, "odd_numbers.lammpstrj")
write_rows(path, "id x y z", [f"{i + 1} {n} {n} {n}" for i, n in enumerate(ODD_NUMBERS)])
got = trajet.Universe(path, absolute_coordinates=True).atoms.positions[:, 0]
want = np.array([float(n) for n in ODD_NUMBERS])

finite = ~np.isnan(want)
assert np.array_equal(np.isnan(got), ~finite)
assert np.array_equal(got[finite].view(np.int64), want[finite].view(np.int64)), \
    [(n, g, w) for n, g, w in zip(ODD_NUMBERS, got, want) if g != w]

# Integers beyond what a double holds
path = os.path.join(TMP_DIR, "int_columns.lammpstrj")
big = 2 ** 62 + 1
write_rows(path, "id type x ix", ["2 1 0.5 -3", f"{big} 7 1.5 9223372036854775807", "1 2 2.5 0"])
reader = trajet.Universe(path).trajectory

ints = reader.read_columns(0, ["id", "type", "ix"], dtype=np.int64)
assert ints.dtype == np.int64
assert ints.tolist() == [[1, 2, 0], [2, 1, -3], [big, 7, 2 ** 63 - 1]]

for bad in (["x"], ["id", "x"]):
    try:
        reader.read_columns(0, bad, dtype=np.int64)
        raise AssertionError("a non-integer read as int64 should fail")
    except trajet.TrajetError:
        pass

assert trajet.Universe(path).atoms.ids.tolist() == [1, 2, big]

path = os.path.join(TMP_DIR, "ranges.lammpstrj")
write_dump(path, n_frames=10, n_atoms=30)
reader = trajet.Universe(path).trajectory
whole = reader.timeseries()

for start, stop, step in [(2, 8, None), (None, None, 3), (-4, None, None), (1, -1, 2), (5, 2, None),
                          (8, 1, -2)]:
    got = reader.timeseries(start=start, stop=stop, step=step)
    assert np.array_equal(got, whole[start:stop:step]), (start, stop, step)

# Atom selection, MDAnalysis style
path = os.path.join(TMP_DIR, "select.lammpstrj")
write_dump(path, n_frames=6, n_atoms=200, triclinic=True,
           columns=("id", "type", "xs", "ys", "zs", "ix", "iy", "iz", "vx"))
for unwrap in (False, True):
    u = trajet.Universe(path, absolute_coordinates=True, unwrap_images=unwrap)
    ids, types = u.atoms.ids, u.atoms.types
    whole = u.trajectory.timeseries()

    assert u.select_atoms("all").n_atoms == 200
    first_type = types[0]
    by_type = u.select_atoms(f"type {first_type}")
    assert np.array_equal(by_type.indices, np.flatnonzero(types == first_type))

    low, high = ids[10], ids[40]
    by_id = u.select_atoms(f"id {ids[0]} {low}:{high}")
    assert np.array_equal(by_id.indices, np.r_[0, 10:41])
    assert np.array_equal(u.select_atoms(f"id {low}-{high}").indices, np.arange(10, 41))
    assert np.array_equal(u.select_atoms("index 5:9 100").indices, np.r_[5:10, 100])
    assert np.array_equal(u.select_atoms("bynum 1:3").indices, [0, 1, 2])
    assert by_id.select_atoms("index 0:10").n_atoms == 2
    assert u.select_atoms("id 999999").n_atoms == 0

    groups = [by_type, by_id, u.atoms[::7], u.atoms[[150, 3, 3, 77]], u.atoms[:0], u.atoms]
    for group in groups:
        for threads in (1, 4):
            got = u.trajectory.timeseries(group, threads=threads)
            assert np.array_equal(got, whole[:, group.indices]), (unwrap, group, threads)

    got = u.trajectory.timeseries(by_id, start=1, step=2, order="afc")
    assert np.array_equal(got, whole[1::2, by_id.indices].transpose(1, 0, 2))

    for bad in ("", "name CA", "type", "id 1:x"):
        try:
            u.select_atoms(bad)
            raise AssertionError(f"selection {bad!r} should fail")
        except ValueError:
            pass

# Plain x y z are the parsed values, also without an id column
for columns in (("id", "type", "x", "y", "z"), ("type", "x", "y", "z")):
    path = os.path.join(TMP_DIR, "select_plain.lammpstrj")
    write_dump(path, n_frames=3, n_atoms=80, shuffle="id" in columns, columns=columns)
    u = trajet.Universe(path, absolute_coordinates=True)
    group = u.select_atoms("bynum 3:9 40 80")
    assert np.array_equal(u.trajectory.timeseries(group), u.trajectory.timeseries()[:, group.indices])
    u.trajectory.close()  # Windows can't overwrite a mapped file

rng = np.random.default_rng(3)
sparse_ids = np.sort(rng.choice(np.arange(1, 10 ** 6), size=300, replace=False))
path = os.path.join(TMP_DIR, "select_sparse.lammpstrj")
with open(path, "w") as f:
    for step in range(4):
        rows = [f"{i} {i % 3 + 1} {x:.6g} {y:.6g} {z:.6g}"
                for i, (x, y, z) in zip(rng.permutation(sparse_ids), rng.random((300, 3)) * 10)]
        f.write(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n300\n")
        f.write("ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n")
        f.write("ITEM: ATOMS id type x y z\n" + "\n".join(rows) + "\n")

u = trajet.Universe(path, absolute_coordinates=True)
assert np.array_equal(u.atoms.ids, sparse_ids)
whole = u.trajectory.timeseries()
for group in (u.select_atoms("type 2"), u.select_atoms(f"id {sparse_ids[5]}:{sparse_ids[90]}"),
              u.atoms[::-3]):
    assert np.array_equal(u.trajectory.timeseries(group), whole[:, group.indices])

for selection in ("type 1 and id 5", "id 1 or 2", "type not 1"):
    try:
        trajet.Universe(os.path.join(TMP_DIR, "many_columns.lammpstrj")).select_atoms(selection)
        raise AssertionError(f"{selection!r} should fail")
    except ValueError:
        pass

# A group of every atom still works when later frames gain atoms
path = os.path.join(TMP_DIR, "grows.lammpstrj")
with open(path, "w") as f:
    for step, n in enumerate((3, 5)):
        f.write(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n{n}\n")
        f.write("ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\nITEM: ATOMS id x y z\n")
        f.write("".join(f"{i} {i + step} 0 0\n" for i in range(n, 0, -1)))
u = trajet.Universe(path)
series = u.trajectory.timeseries(u.atoms)
assert np.array_equal(series[:, :, 0], [[1, 2, 3], [2, 3, 4]])
assert np.array_equal(series, u.trajectory.timeseries(u.select_atoms("id 1:3")))

path = os.path.join(TMP_DIR, "select_missing.lammpstrj")
write_dump(path, n_frames=4, n_atoms=50, varying_atoms=True)
u = trajet.Universe(path, absolute_coordinates=True)
present = set(u.atoms.ids)
for i in range(1, len(u.trajectory)):
    present &= set(u.trajectory.read_columns(i, ["id"], dtype=np.int64)[:, 0])

kept = u.atoms[np.isin(u.atoms.ids, sorted(present))]
assert kept.n_atoms > 0
series = u.trajectory.timeseries(kept)
for i in range(len(u.trajectory)):
    frame_ids = u.trajectory.read_columns(i, ["id"], dtype=np.int64)[:, 0]
    frame_xyz = u.trajectory.read_columns(i, ["x", "y", "z"])
    assert np.array_equal(series[i], frame_xyz[np.searchsorted(frame_ids, kept.ids)])

if len(present) < 50:
    try:
        u.trajectory.timeseries(u.atoms)
        raise AssertionError("a changing atom count should fail without a selection")
    except trajet.TrajetError:
        pass
    try:
        u.trajectory.timeseries(u.atoms[[i for i, a in enumerate(u.atoms.ids) if a not in present][:1]])
        raise AssertionError("a missing selected atom should fail")
    except trajet.TrajetError as e:
        assert "not in this frame" in str(e), str(e)

# Threads: argument, then TRAJET_NUM_THREADS, then the cores
os.environ["TRAJET_NUM_THREADS"] = "3"
assert trajet.universe.default_threads() == 3
for bad in ("0", "-2", "many"):
    os.environ["TRAJET_NUM_THREADS"] = bad
    try:
        trajet.universe.default_threads()
        raise AssertionError(f"TRAJET_NUM_THREADS={bad} should fail")
    except ValueError:
        pass
del os.environ["TRAJET_NUM_THREADS"]
assert trajet.universe.default_threads() >= 1
try:
    reader.timeseries(threads=-1)
    raise AssertionError("negative threads should fail")
except ValueError:
    pass

# Cached index: saved once the dump is old enough, reused, rebuilt when the dump changes
import time

path = os.path.join(TMP_DIR, "cached.lammpstrj")
cache = trajet.universe.index_path(path)
write_dump(path, n_frames=5, n_atoms=60, triclinic=True)
trajet.Universe(path)
assert not os.path.exists(cache), "a dump changed just now must not be cached"

old = time.time() - 3600
os.utime(path, (old, old))
expected = trajet.Universe(path, cache_index=False).trajectory.timeseries()
assert not os.path.exists(cache)

def read_all(path: str) -> tuple:
    reader = trajet.Universe(path).trajectory
    steps = [ts.data['step'] for ts in reader]
    dims = [ts.dimensions.copy() for ts in reader]
    return reader.timeseries(), steps, dims, reader.truncated_frames

first = read_all(path)
assert os.path.exists(cache)
saved = os.stat(cache).st_mtime_ns
second = read_all(path)
assert os.stat(cache).st_mtime_ns == saved, "a matching index should be reused, not rewritten"
assert np.array_equal(first[0], expected) and np.array_equal(second[0], expected)
assert first[1] == second[1]
assert all(np.array_equal(a, b) for a, b in zip(first[2], second[2]))

# Same name, new content, also old
write_dump(path, n_frames=7, n_atoms=60, truncate_last=True, seed=5)
os.utime(path, (old + 10, old + 10))
fresh = trajet.Universe(path, cache_index=False).trajectory
got = read_all(path)
assert got[0].shape == (len(fresh), 60, 3) and got[3] == fresh.truncated_frames == 1
assert np.array_equal(got[0], fresh.timeseries())

with open(cache, "r+b") as f:
    f.truncate(40)
assert np.array_equal(read_all(path)[0], fresh.timeseries())
assert os.path.getsize(cache) > 40

# Parsed pages are given back and read back the same (Linux only)
def file_pages_mb() -> float:
    "File-backed resident memory, in MB"
    total = 0
    for line in open("/proc/self/status"):
        if line.startswith(("RssFile:", "RssShmem:")):
            total += int(line.split()[1])
    return total / 1024

if os.path.exists("/proc/self/status"):
    path = os.path.join(TMP_DIR, "release.lammpstrj")
    write_dump(path, n_frames=4, n_atoms=50000, columns=("id", "type", "x", "y", "z", "vx", "vy", "vz"))
    size_mb = os.path.getsize(path) / 2 ** 20

    before = file_pages_mb()
    u = trajet.Universe(path, cache_index=False)
    first = u.trajectory.timeseries(threads=4)
    for ts in u.trajectory:
        assert np.array_equal(ts.positions, first[ts.frame])
    held = file_pages_mb() - before

    assert size_mb > 10 and held < size_mb / 4, (size_mb, held)
    assert np.array_equal(u.trajectory.timeseries(threads=1), first)
    group = u.select_atoms("index 100:200")
    assert np.array_equal(u.trajectory.timeseries(group), first[:, 100:201])

# Both scanners give the same values, errors and error lines
from trajet._lib import lib

def read_everything(path: str) -> list:
    seen = []
    try:
        u = trajet.Universe(path, cache_index=False)
        n_frames = len(u.trajectory)    # A compressed dump finds a bad header only here
    except trajet.TrajetError as e:
        return [str(e)]

    reader = u.trajectory
    for i in range(n_frames):
        columns = reader.columns(i)
        for names, dtype in ((columns, np.float64), (columns[:1], np.int64), (columns[::-1], np.float64)):
            try:
                seen.append(reader.read_columns(i, names, dtype=dtype).tobytes())
            except (trajet.TrajetError, KeyError) as e:
                seen.append(str(e))
        try:
            seen.append(reader.read_columns(i, columns, ids=u.atoms.ids[::3]).tobytes())
        except trajet.TrajetError as e:
            seen.append(str(e))
        for name in columns:
            try:
                seen.append(list(reader.read_text(i, name)))
            except trajet.TrajetError as e:
                seen.append(str(e))
    return seen

def spaced(rng: np.random.Generator, values: list[str]) -> str:
    gap = lambda: "".join(rng.choice([" ", " ", " ", "\t"], size=rng.integers(1, 9)))
    row = gap().join(values)
    if rng.random() < 0.3:
        row = gap() + row
    if rng.random() < 0.3:
        row = row + gap()
    return row

assert lib.tj_simd(-1) in (0, 1)
# Every wheel's CPU has the SIMD scanner; Windows builds once lost it silently
if os.environ.get("TRAJET_SIMD") != "0" and platform.machine().lower() in (
        "x86_64", "amd64", "aarch64", "arm64"):
    assert lib.tj_simd(-1) == 1, "built without the SIMD scanner"
rng = np.random.default_rng(11)
paths = []
for case in range(60):
    path = os.path.join(TMP_DIR, f"scan_{case}.lammpstrj")
    paths.append(path)
    n = int(rng.integers(1, 40))
    ids = rng.permutation(np.arange(1, n + 1))
    rows = []
    for i in ids:
        values = [str(i), str(rng.integers(1, 4))] + \
                 [f"{v:.{rng.integers(1, 18)}g}" for v in rng.normal(0, 10.0 ** rng.integers(-3, 4), 3)]
        rows.append(spaced(rng, values))

    broken = rng.random() < 0.3
    if broken:
        k = int(rng.integers(0, n))
        rows[k] = rng.choice([rows[k] + " 7", " ".join(rows[k].split()[:-1]), rows[k].replace(".", ",", 1),
                              "", "   ", rows[k] + "\v"])

    end = "\r\n" if rng.random() < 0.3 else "\n"
    with open(path, "w", newline="") as f:
        for step in range(int(rng.integers(1, 4))):
            f.write(f"ITEM: TIMESTEP{end}{step}{end}ITEM: NUMBER OF ATOMS{end}{n}{end}")
            f.write(f"ITEM: BOX BOUNDS pp pp pp{end}0 10{end}0 10{end}0 10{end}")
            f.write(f"ITEM: ATOMS id type x y z{end}" + end.join(rows))
            f.write(end if rng.random() < 0.8 or step == 0 else "")
paths += [os.path.join(TMP_DIR, name) for name in sorted(os.listdir(TMP_DIR)) if name.endswith(".lammpstrj")]

before = lib.tj_simd(-1)
try:
    for path in paths:
        lib.tj_simd(0)
        scalar = read_everything(path)
        lib.tj_simd(1)
        simd = read_everything(path)
        assert scalar == simd, path
finally:
    lib.tj_simd(before)

for path in paths[:60]:
    text = open(path, newline="").read().replace("\r\n", "\n")
    try:
        reader = trajet.Universe(path, cache_index=False).trajectory
        texts = [reader.read_text(i, name) for i in range(len(reader)) for name in ("id", "x")]
    except trajet.TrajetError:
        continue
    frames = text.split("ITEM: TIMESTEP")[1:]
    for i, frame in enumerate(frames[:len(reader)]):
        rows = [line.split() for line in frame.split("\n")[9:] if line.strip()]
        rows.sort(key=lambda row: int(row[0]))
        assert list(texts[2 * i]) == [row[0] for row in rows], path
        assert list(texts[2 * i + 1]) == [row[2] for row in rows], path

# A decimal-comma locale changes nothing; skipped where none is installed
import locale

path = os.path.join(TMP_DIR, "locale.lammpstrj")
write_dump(path, n_frames=2, n_atoms=50, triclinic=True)
expected = trajet.Universe(path).trajectory.timeseries()

# musl accepts any locale name but keeps '.'
comma_locale = None
for name in ("de_DE.UTF-8", "de_DE.utf8", "fr_FR.UTF-8", "fr_FR.utf8", "ru_RU.UTF-8", "German"):
    try:
        locale.setlocale(locale.LC_NUMERIC, name)
    except locale.Error:
        continue
    if locale.localeconv()['decimal_point'] == ",":
        comma_locale = name
        break
    locale.setlocale(locale.LC_NUMERIC, "C")

if comma_locale:
    try:
        assert np.array_equal(trajet.Universe(path).trajectory.timeseries(), expected)
    finally:
        locale.setlocale(locale.LC_NUMERIC, "C")
    print(f"locale check passed under {comma_locale}")
else:
    print("locale check skipped: no decimal-comma locale installed")

# Text columns come back as text, sorted by id
import warnings

ELEMENTS = ["C", "O", "Fe", "H", "Na", "Uuo_very_long_label_x"]

def text_dump(path: str, n_frames: int = 3, n_atoms: int = 30, seed: int = 0) -> list[dict]:
    rng = np.random.default_rng(seed)
    elements = rng.choice(ELEMENTS, n_atoms)
    truth = []
    with open(path, "w") as f:
        for step in range(n_frames):
            ids = rng.permutation(np.arange(1, n_atoms + 1))
            q = rng.normal(0, 1, n_atoms)
            xyz = rng.uniform(0, 10, (n_atoms, 3))
            f.write(f"ITEM: TIMESTEP\n{step * 10}\nITEM: NUMBER OF ATOMS\n{n_atoms}\n")
            f.write("ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n")
            f.write("ITEM: ATOMS id type element x y z q\n")
            for r, i in enumerate(ids):
                e = elements[i - 1]
                values = [repr(float(v)) for v in (*xyz[r], q[r])]
                f.write(f"{i} {e.lower()}t {e} " + " ".join(values) + "\n")
            order = np.argsort(ids)
            truth.append({'q': q[order], 'xyz': xyz[order]})
    return elements, truth

path = os.path.join(TMP_DIR, "text.lammpstrj")
elements, truth = text_dump(path)
u = trajet.Universe(path, additional_columns=True)
assert list(u.atoms.elements) == list(elements)
assert list(u.atoms.types) == [e.lower() + "t" for e in elements]
assert u.atoms.elements.dtype.kind == "U"
assert len(u.select_atoms("type fet")) == list(elements).count("Fe")
for ts, want in zip(u.trajectory, truth):
    assert sorted(ts.data) == ["element", "q", "step", "time", "type"], sorted(ts.data)
    assert list(ts.data['element']) == list(elements)
    assert np.array_equal(ts.data['q'], want['q'])
    assert np.array_equal(ts.positions, want['xyz'])
    assert ts.data['time'] == ts.data['step'] * ts.dt
assert list(u.trajectory.read_text(1, "element")) == list(elements)

# Text read as numbers names the column
try:
    u.trajectory.read_columns(0, ["x", "element"])
    raise AssertionError("element read as a number should fail")
except trajet.TrajetError as e:
    assert "'element'" in str(e) and "read_text" in str(e), e

broken = os.path.join(TMP_DIR, "text_broken.lammpstrj")
lines = open(path).read().split("\n")
lines[-3] = " ".join(lines[-3].split()[:-1] + ["oops"])
open(broken, "w").write("\n".join(lines))
u = trajet.Universe(broken, additional_columns=["q"])
try:
    u.trajectory[2]
    raise AssertionError("a word in the q column should fail")
except trajet.TrajetError as e:
    assert "'q'" in str(e) and "line" in str(e), e

# A missing column warns, as in MDAnalysis; unwrapping without image flags is an error
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    u = trajet.Universe(path, additional_columns=["q", "nope"])
assert any("nope" in str(w.message) for w in caught)
assert sorted(u.trajectory.ts.data) == ["q", "step", "time"]
try:
    trajet.Universe(path, unwrap_images=True)
    raise AssertionError("unwrap_images without ix iy iz should fail")
except ValueError:
    pass

# additional_columns=True picks what MDAnalysis picks
try:
    import MDAnalysis as mda
except ImportError:
    mda = None
if mda is not None:
    path = os.path.join(TMP_DIR, "mda_extra.lammpstrj")
    write_dump(path, n_frames=2, n_atoms=40,
               columns=("id", "type", "x", "y", "z", "ix", "iy", "iz", "vx", "vy", "vz", "c_pe"))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        theirs = mda.Universe(path, format="LAMMPSDUMP", additional_columns=True)
    ours = trajet.Universe(path, additional_columns=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pairs = [(dict(a.data), dict(b.data)) for a, b in zip(theirs.trajectory, ours.trajectory)]
    for a, b in pairs:
        assert sorted(a) == sorted(b), (sorted(a), sorted(b))
        for key in a:
            assert np.allclose(np.asarray(a[key], dtype=float), b[key]), key

# Many files: patterns by timestep, lists in order, processor files merged
def frames_of(path: str) -> list[str]:
    text = open(path).read()
    return ["ITEM: TIMESTEP" + part for part in text.split("ITEM: TIMESTEP")[1:]]

def split_frame(frame: str, n_parts: int, rng) -> list[str]:
    lines = frame.rstrip("\n").split("\n")
    header, rows = lines[:9], lines[9:]
    cuts = np.sort(rng.integers(0, len(rows) + 1, n_parts - 1))
    parts = np.split(np.array(rows, dtype=object), cuts)
    out = []
    for part in parts:
        head = header.copy()
        head[3] = str(len(part))
        out.append("\n".join(head + list(part)) + "\n")
    return out

def everything_of(target, **kw) -> list:
    try:
        u = trajet.Universe(target, cache_index=False, **kw)
    except (trajet.TrajetError, ValueError) as e:
        return [str(e)]
    seen = [list(u.atoms.ids), list(u.atoms.types) if u.atoms.types is not None else None]
    group = u.atoms[::3]
    seen.append(u.trajectory.timeseries().tobytes())
    seen.append(u.trajectory.timeseries(group).tobytes())
    for ts in u.trajectory:
        seen.append((ts.frame, ts.data['step'], ts.positions.tobytes(), ts.dimensions.tobytes(),
                     None if ts.velocities is None else ts.velocities.tobytes(),
                     {k: np.asarray(v).tobytes() for k, v in ts.data.items()}))
    return seen

rng = np.random.default_rng(3)
for case, columns in enumerate([("id", "type", "x", "y", "z", "vx", "vy", "vz", "c_pe"),
                                ("id", "type", "xs", "ys", "zs", "ix", "iy", "iz")]):
    whole = os.path.join(TMP_DIR, f"whole_{case}.lammpstrj")
    write_dump(whole, n_frames=4, n_atoms=50, columns=columns, triclinic=case == 1, seed=case)
    kw = {'additional_columns': True, 'unwrap_images': case == 1}
    want = everything_of(whole, **kw)

    # Named so text sorting would get the order wrong
    folder = os.path.join(TMP_DIR, f"steps_{case}")
    os.mkdir(folder)
    frames = frames_of(whole)
    steps = [int(frame.split("\n")[1]) for frame in frames]
    for frame, step in zip(frames, steps):
        open(os.path.join(folder, f"dump.{step * 10 + 2}.lammpstrj"), "w").write(frame)
    assert everything_of(os.path.join(folder, "dump.*.lammpstrj"), **kw) == want, case

    listed = [os.path.join(folder, f"dump.{step * 10 + 2}.lammpstrj") for step in steps]
    assert everything_of(listed, **kw) == want, case
    backwards = everything_of(listed[::-1], **kw)
    assert backwards[2] != want[2]

    folder = os.path.join(TMP_DIR, f"procs_{case}")
    os.mkdir(folder)
    shares = [split_frame(frame, 3, rng) for frame in frames]
    for proc in range(3):
        with open(os.path.join(folder, f"dump.{proc}.lammpstrj"), "w") as f:
            f.write("".join(share[proc] for share in shares))
    assert everything_of(os.path.join(folder, "dump.%.lammpstrj"), **kw) == want, case

    folder = os.path.join(TMP_DIR, f"both_{case}")
    os.mkdir(folder)
    for share, step in zip(shares, steps):
        for proc in range(3):
            open(os.path.join(folder, f"d.{step}.{proc}.lammpstrj"), "w").write(share[proc])
    assert everything_of(os.path.join(folder, "d.*.%.lammpstrj"), **kw) == want, case

path = os.path.join(TMP_DIR, "text_whole.lammpstrj")
text_dump(path, n_frames=2, n_atoms=20, seed=4)
folder = os.path.join(TMP_DIR, "text_procs")
os.mkdir(folder)
shares = [split_frame(frame, 2, rng) for frame in frames_of(path)]
for proc in range(2):
    open(os.path.join(folder, f"t.{proc}"), "w").write("".join(share[proc] for share in shares))
assert everything_of(os.path.join(folder, "t.%"), additional_columns=True) == \
       everything_of(path, additional_columns=True)

# Broken sets are errors
folder = os.path.join(TMP_DIR, "repeat")
os.mkdir(folder)
frame = frames_of(os.path.join(TMP_DIR, "whole_0.lammpstrj"))[0]
open(os.path.join(folder, "a.1.lammpstrj"), "w").write(frame)
open(os.path.join(folder, "a.2.lammpstrj"), "w").write(frame)
for target in (os.path.join(folder, "a.*.lammpstrj"), os.path.join(folder, "none.*")):
    try:
        trajet.Universe(target)
        raise AssertionError(f"{target} should fail")
    except trajet.TrajetError:
        pass
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    u = trajet.Universe([os.path.join(folder, "a.1.lammpstrj"), os.path.join(folder, "a.2.lammpstrj")])
assert len(u.trajectory) == 2 and any("timestep" in str(w.message) for w in caught)

for change in ("step", "box", "columns", "frames"):
    folder = os.path.join(TMP_DIR, f"bad_{change}")
    os.mkdir(folder)
    shares = [split_frame(f, 2, rng) for f in frames_of(os.path.join(TMP_DIR, "whole_0.lammpstrj"))]
    second = "".join(share[1] for share in shares)
    if change == "step":
        step = second.split("\n")[1]
        second = second.replace(f"ITEM: TIMESTEP\n{step}\n", f"ITEM: TIMESTEP\n{step}7\n", 1)
    elif change == "box":
        second = second.replace("ITEM: BOX BOUNDS pp pp pp\n", "ITEM: BOX BOUNDS pp pp pp\n-1 ", 1)
        second = second.replace("-1 0", "-1", 1)
    elif change == "columns":
        second = second.replace("ITEM: ATOMS id type x y", "ITEM: ATOMS id type y x", 1)
    else:
        second = "".join(share[1] for share in shares[:-1])
    open(os.path.join(folder, "p.0"), "w").write("".join(share[0] for share in shares))
    assert second != "".join(share[1] for share in shares) or change == "frames"
    open(os.path.join(folder, "p.1"), "w").write(second)
    try:
        trajet.Universe(os.path.join(folder, "p.%"))
        raise AssertionError(f"processor files with another {change} should fail")
    except trajet.TrajetError:
        pass

# A run cut off mid-write: the incomplete last frame is dropped
folder = os.path.join(TMP_DIR, "cut")
os.mkdir(folder)
shares = [split_frame(f, 2, rng) for f in frames_of(os.path.join(TMP_DIR, "whole_0.lammpstrj"))]
open(os.path.join(folder, "c.0"), "w").write("".join(share[0] for share in shares))
cut = "".join(share[1] for share in shares)
open(os.path.join(folder, "c.1"), "w").write(cut[:cut.rstrip("\n").rfind("\n", 0, -1)])
u = trajet.Universe(os.path.join(folder, "c.%"))
assert len(u.trajectory) == 3 and u.trajectory.truncated_frames >= 1

# Data files written by LAMMPS (tests/lammps/in.small, in.atomic)
HERE = os.path.dirname(os.path.abspath(__file__))
SMALL_DATA = os.path.join(HERE, "lammps", "small.data")
SMALL_DUMP = os.path.join(HERE, "lammps", "small.lammpstrj")
ATOMIC_DATA = os.path.join(HERE, "lammps", "atomic.data")

def atoms_rows(path: str) -> dict:
    lines = open(path).read().split("\n")
    start = next(k for k, line in enumerate(lines) if line.startswith("Atoms"))
    rows = {}
    for line in lines[start + 2:]:
        if not line.strip():
            break
        fields = line.split()
        rows[int(fields[0])] = fields
    return rows

rows = atoms_rows(SMALL_DATA)
u = trajet.Universe(SMALL_DATA)
ids = sorted(rows)
assert list(u.atoms.ids) == ids and len(u.trajectory) == 1
assert list(u.atoms.resids) == [int(rows[i][1]) for i in ids]
assert list(u.atoms.types) == [rows[i][2] for i in ids]
assert np.array_equal(u.atoms.charges, [float(rows[i][3]) for i in ids])
assert np.array_equal(u.atoms.positions, [[float(v) for v in rows[i][4:7]] for i in ids])
assert set(u.atoms.masses) == {1.0, 2.5}
assert len(u.bonds) == 36 and len(u.angles) == 1 and len(u.dihedrals) == 0
assert u.trajectory.ts.velocities.shape == (len(ids), 3)

first = u.atoms[:1]
assert all(0 in entry for entry in first.bonds.indices) and len(first.bonds) <= len(u.bonds)

if mda is not None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        theirs = mda.Universe(SMALL_DATA)
    assert np.array_equal(theirs.atoms.ids, u.atoms.ids)
    assert np.array_equal(theirs.atoms.resids, u.atoms.resids)
    assert list(theirs.atoms.types) == list(u.atoms.types)
    assert np.allclose(theirs.atoms.charges, u.atoms.charges)
    assert np.array_equal(theirs.atoms.masses, u.atoms.masses)
    assert sorted(map(tuple, theirs.bonds.indices)) == sorted(map(tuple, u.bonds.indices))
    assert sorted(map(tuple, theirs.angles.indices)) == sorted(map(tuple, u.angles.indices))
    assert np.allclose(theirs.atoms.positions, u.atoms.positions, atol=1e-5)
    # MDAnalysis converts data-file velocities to A/ps; trajet keeps them as written
    assert np.allclose(theirs.trajectory.ts.velocities, 1000 * u.trajectory.ts.velocities,
                       rtol=1e-6)
    assert np.allclose(theirs.dimensions, u.trajectory.ts.dimensions, atol=1e-4)

v = trajet.Universe(SMALL_DATA, SMALL_DUMP)
plain = trajet.Universe(SMALL_DUMP)
assert len(v.trajectory) == 4 and np.array_equal(v.atoms.masses, u.atoms.masses)
for a, b in zip(v.trajectory, plain.trajectory):
    assert a.positions.tobytes() == b.positions.tobytes()
assert np.array_equal(v.trajectory.timeseries(), plain.trajectory.timeseries())
for other in (os.path.join(TMP_DIR, "whole_0.lammpstrj"),):
    try:
        trajet.Universe(SMALL_DATA, other)
        raise AssertionError("a dump of other atoms should not match the data file")
    except ValueError:
        pass

# A dump as topology: atoms from the first, frames from the second
w = trajet.Universe(SMALL_DUMP, SMALL_DUMP)
assert np.array_equal(w.trajectory.timeseries(), plain.trajectory.timeseries())

unwrapped = trajet.Universe(SMALL_DATA, unwrap_images=True).atoms.positions
header = open(SMALL_DATA).read()
lo_hi = [[float(v) for v in line.split()[:2]] for line in header.split("\n")
         if line.endswith(("xlo xhi", "ylo yhi", "zlo zhi"))]
xy, xz, yz = [float(v) for v in next(line for line in header.split("\n")
                                     if line.endswith("xy xz yz")).split()[:3]]
lx, ly, lz = [hi - lo for lo, hi in lo_hi]
for k, i in enumerate(ids):
    x, y, z = [float(v) for v in rows[i][4:7]]
    nx, ny, nz = [int(v) for v in rows[i][7:10]]
    want = [x + lx * nx + xy * ny + xz * nz, y + ly * ny + yz * nz, z + lz * nz]
    assert np.array_equal(unwrapped[k], want), (i, unwrapped[k], want)

# atom_style atomic: by its comment, by field count, and by atom_style
rows = atoms_rows(ATOMIC_DATA)
ids = sorted(rows)
want = [[float(v) for v in rows[i][2:5]] for i in ids]
no_comment = os.path.join(TMP_DIR, "atomic_no_comment.data")
open(no_comment, "w").write(open(ATOMIC_DATA).read().replace("Atoms # atomic", "Atoms"))
for path, style in ((ATOMIC_DATA, None), (no_comment, None), (no_comment, "id type x y z"),
                    (no_comment, "atomic")):
    u = trajet.Universe(path, atom_style=style)
    assert list(u.atoms.ids) == ids and u.atoms.resids is None and u.atoms.charges is None
    assert np.array_equal(u.atoms.positions, want), (path, style)
    assert set(u.atoms.masses) == {1.0} and u.bonds is not None and len(u.bonds) == 0

odd = os.path.join(TMP_DIR, "odd_style.data")
open(odd, "w").write(open(ATOMIC_DATA).read().replace("Atoms # atomic", "Atoms # hybrid"))
for path, style in ((odd, None), (ATOMIC_DATA, "id x y z")):
    try:
        trajet.Universe(path, atom_style=style)
        raise AssertionError(f"{path} with {style} should fail")
    except ValueError:
        pass

# Positions start at the box origin by default; absolute_coordinates=True keeps LAMMPS's
from trajet.universe import box_vectors

for case, (columns, triclinic) in enumerate([
    (("id", "type", "x", "y", "z"), False), (("id", "type", "x", "y", "z"), True),
    (("id", "xs", "ys", "zs"), False), (("id", "xs", "ys", "zs"), True),
    (("id", "x", "y", "z", "ix", "iy", "iz"), True), (("id", "xu", "yu", "zu", "vx", "vy", "vz"), True),
]):
    path = os.path.join(TMP_DIR, f"origin_{case}.lammpstrj")
    write_dump(path, n_frames=3, n_atoms=40, columns=columns, triclinic=triclinic, seed=case)
    unwrap = "ix" in columns
    shifted = trajet.Universe(path, unwrap_images=unwrap)
    absolute = trajet.Universe(path, unwrap_images=unwrap, absolute_coordinates=True)
    group = shifted.atoms[::4]
    for a, b in zip(shifted.trajectory, absolute.trajectory):
        origin = box_vectors(absolute.trajectory._frame_info(a.frame)[2])[0]
        assert np.any(origin != 0)
        want = np.column_stack([b.positions[:, k] - origin[k] for k in range(3)])
        assert a.positions.tobytes() == want.tobytes(), (columns, triclinic, a.frame)
        series = shifted.trajectory.timeseries(group, start=a.frame, stop=a.frame + 1)[0]
        assert series.tobytes() == want[group.indices].tobytes()
    assert np.array_equal(shifted.trajectory.timeseries()[-1], want)

    if mda is not None and not unwrap:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            theirs = mda.Universe(path, format="LAMMPSDUMP")
            frames = [ts.positions.copy() for ts in theirs.trajectory]
        # MDAnalysis subtracts the origin twice for scaled positions
        twice = origin if "xs" in columns else np.zeros(3)
        for got, their in zip(shifted.trajectory.timeseries(), frames):
            assert np.allclose(got - twice, their, atol=2e-4), (columns, triclinic)

# +0.0 origin skips the shift; -0.0 is still subtracted
for lo in ("0.0", "-0.0"):
    path = os.path.join(TMP_DIR, f"zero_origin{lo}.lammpstrj")
    with open(path, "w") as f:
        f.write(f"ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\nITEM: BOX BOUNDS pp pp pp\n")
        f.write(f"{lo} 10\n{lo} 10\n{lo} 10\nITEM: ATOMS id x y z\n1 -0.0 1.5 0\n2 2.5 -0.0 3\n")
    got = trajet.Universe(path).atoms.positions
    want = np.array([[-0.0, 1.5, 0.0], [2.5, -0.0, 3.0]]) - float(lo)
    assert got.tobytes() == want.tobytes(), (lo, got)
    assert trajet.Universe(path).trajectory.timeseries()[0].tobytes() == want.tobytes()

folder = os.path.join(TMP_DIR, "origin_procs")
os.mkdir(folder)
whole = os.path.join(TMP_DIR, "origin_4.lammpstrj")
shares = [split_frame(f, 3, rng) for f in frames_of(whole)]
for proc in range(3):
    open(os.path.join(folder, f"o.{proc}"), "w").write("".join(share[proc] for share in shares))
for absolute in (False, True):
    a = trajet.Universe(os.path.join(folder, "o.%"), unwrap_images=True, absolute_coordinates=absolute)
    b = trajet.Universe(whole, unwrap_images=True, absolute_coordinates=absolute)
    assert a.trajectory.timeseries().tobytes() == b.trajectory.timeseries().tobytes()

# A data file's frame is not shifted, as in MDAnalysis
moved = os.path.join(TMP_DIR, "moved.data")
text = open(ATOMIC_DATA).read()
lo, hi = [float(v) for v in next(l for l in text.split("\n") if l.endswith("xlo xhi")).split()[:2]]
text = text.replace(f"{lo:g} {hi!r} xlo xhi", f"-3.5 {hi - 3.5!r} xlo xhi")
assert "-3.5" in text
open(moved, "w").write(text)
assert np.array_equal(trajet.Universe(moved).atoms.positions, trajet.Universe(ATOMIC_DATA).atoms.positions)
if mda is not None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        theirs = mda.Universe(moved, atom_style="id type x y z")
    assert np.allclose(theirs.atoms.positions, trajet.Universe(moved).atoms.positions, atol=1e-5)

# The threaded index pass finds what the serial one does, wherever the file ends; dumps of a
# few MB, so their blocks are split between threads
def frames_with_threads(path: str, threads: int) -> list:
    os.environ["TRAJET_NUM_THREADS"] = str(threads)
    try:
        with trajet.Universe(path, cache_index=False).trajectory as reader:
            found = [reader.truncated_frames]
            for ts in reader:
                found.append((ts.data['step'], ts.n_atoms, ts.dimensions.tobytes(),
                              ts.positions.tobytes()))
            return found
    except trajet.TrajetError as e:
        return [str(e)]
    finally:
        del os.environ["TRAJET_NUM_THREADS"]

big = os.path.join(TMP_DIR, "threaded_index.lammpstrj")
quirks = [{}, {'varying_atoms': True, 'extra_items': True}, {'crlf': True},
          {'no_final_newline': True}, {'truncate_last': True}]
for kw in quirks:
    write_dump(big, n_frames=6, n_atoms=20000, seed=7, **kw)
    serial = frames_with_threads(big, 1)
    assert len(serial) > 1 and os.path.getsize(big) > 4 << 20, kw
    for threads in (2, 3, 8):
        assert frames_with_threads(big, threads) == serial, (kw, threads)

whole = open(big, "rb").read()
atoms_item = whole.find(b"ITEM: ATOMS", 1 << 21)
cuts = [*np.random.default_rng(3).integers(0, len(whole), 20), atoms_item, atoms_item + 30,
        whole.find(b"\n", 3 << 20) + 1, len(whole) - 1, len(whole) // 2]
for cut in cuts:
    open(big, "wb").write(whole[:cut])
    serial = frames_with_threads(big, 1)
    for threads in (2, 8):
        assert frames_with_threads(big, threads) == serial, (int(cut), threads)

# gzip and zstd dumps read exactly as the plain ones, whatever the chunk size, as nearly every
# chunk ends inside a line
import gzip

try:
    from compression import zstd as zstd_module
    zstd_compress = zstd_module.compress
except ImportError:
    try:
        import zstandard
        zstd_compress = zstandard.ZstdCompressor().compress
    except ImportError:
        zstd_compress = None

from trajet.compressed import Ahead, CompressedDump

def compressed_copies(path: str) -> list[str]:
    raw = open(path, "rb").read()
    copies = [path + ".gz"]
    open(copies[0], "wb").write(gzip.compress(raw))
    if zstd_compress:
        copies.append(path + ".zst")
        open(copies[1], "wb").write(zstd_compress(raw))
    return copies

def read_everything_chunked(path: str, chunk_size: int) -> list:
    original = trajet.Universe.__init__.__kwdefaults__['chunk_size']
    trajet.Universe.__init__.__kwdefaults__['chunk_size'] = chunk_size
    try:
        seen = read_everything(path)
    finally:
        trajet.Universe.__init__.__kwdefaults__['chunk_size'] = original
    plain = path.rsplit(".", 1)[0]      # Messages name the file: the plain one's name
    return [item.replace(path, plain) if isinstance(item, str) else item for item in seen]

chunks = np.random.default_rng(11)
for path in paths:
    want = read_everything(path)
    for copy in compressed_copies(path):
        chunk = int(chunks.choice([1, 2, 7, 64, 333, 4096, 65536]))
        assert read_everything_chunked(copy, chunk) == want, (path, copy, chunk)

for case in range(2):
    whole = os.path.join(TMP_DIR, f"whole_{case}.lammpstrj")
    kw = {'additional_columns': True, 'unwrap_images': case == 1}
    want = everything_of(whole, **kw)
    for copy in compressed_copies(whole):
        for chunk in (1, 100, 65536):
            assert everything_of(copy, chunk_size=chunk, **kw) == want, (copy, chunk)

        # Backwards starts over; forwards goes on
        u = trajet.Universe(copy, chunk_size=50, cache_index=False)
        plain = trajet.Universe(whole, cache_index=False)
        for i in (3, 0, 2, 1, 3, 3, 0):
            assert u.trajectory[i].positions.tobytes() == plain.trajectory[i].positions.tobytes()

        # Several files: a pattern, a list mixing plain and compressed, processor files
        folder = os.path.join(TMP_DIR, f"packed_{case}_{copy[-3:]}")
        os.mkdir(folder)
        for k, frame in enumerate(frames_of(whole)):
            name = os.path.join(folder, f"dump.{k}.lammpstrj")
            open(name, "w").write(frame)
            if k % 2 == 0:
                for made in compressed_copies(name):
                    if not made.endswith(copy[-3:]):
                        os.remove(made)
                os.remove(name)
        names = sorted(os.listdir(folder), key=lambda n: int(n.split(".")[1]))
        assert everything_of([os.path.join(folder, n) for n in names], **kw) == want, copy

shares = [split_frame(f, 3, rng) for f in frames_of(os.path.join(TMP_DIR, "origin_4.lammpstrj"))]
packed = os.path.join(TMP_DIR, "packed_procs")
os.mkdir(packed)
for proc in range(3):
    name = os.path.join(packed, f"o.{proc}")
    open(name, "w").write("".join(share[proc] for share in shares))
    if proc != 1:
        made = compressed_copies(name)
        os.remove(name)
        os.rename(made[-1] if proc else made[0], name)       # One gzip, one zstd if there is zstd
        for other in made:
            if os.path.exists(other):
                os.remove(other)
mixed = trajet.Universe(os.path.join(packed, "o.%"), unwrap_images=True)
whole = trajet.Universe(os.path.join(TMP_DIR, "origin_4.lammpstrj"), unwrap_images=True)
assert mixed.trajectory.timeseries().tobytes() == whole.trajectory.timeseries().tobytes()

# A data file and a compressed dump; a data file is never taken for a compressed dump
small_copy = os.path.join(TMP_DIR, "small.lammpstrj")
open(small_copy, "wb").write(open(SMALL_DUMP, "rb").read())
small_gz = compressed_copies(small_copy)
a = trajet.Universe(SMALL_DATA, small_gz[0])
b = trajet.Universe(SMALL_DATA, SMALL_DUMP)
assert a.trajectory.timeseries().tobytes() == b.trajectory.timeseries().tobytes()
assert not trajet.universe.is_data_file(small_gz[0])

# Members joined end to end, as cat a.gz b.gz makes
joined = os.path.join(TMP_DIR, "joined.lammpstrj")
frames = frames_of(os.path.join(TMP_DIR, "whole_0.lammpstrj"))
open(joined, "w").write("".join(frames))
open(joined + ".gz", "wb").write(b"".join(gzip.compress(f.encode()) for f in frames))
assert read_everything_chunked(joined + ".gz", 97) == read_everything(joined)

# Cut off mid-stream, as a run still writing it leaves it: whole frames read, the rest dropped
packed = gzip.compress(open(joined, "rb").read())
for cut in (len(packed) // 3, len(packed) // 2, len(packed) - 9):
    cut_path = f"{joined}.{cut}"      # Windows can't overwrite a file still mapped
    open(cut_path + ".gz", "wb").write(packed[:cut])
    prefix = b""
    with gzip.open(cut_path + ".gz") as cut_reader:
        try:
            while chunk_read := cut_reader.read1(1000):
                prefix += chunk_read
        except EOFError:
            pass
    assert len(prefix) > len(packed[:cut]), cut     # Text squeezes well: there is data to read
    open(cut_path, "wb").write(prefix)
    assert read_everything_chunked(cut_path + ".gz", 61) == read_everything(cut_path)
    try:
        got = trajet.Universe(cut_path + ".gz", cache_index=False).trajectory
    except trajet.TrajetError:
        continue    # No whole frame yet; the plain file said the same above
    plain = trajet.Universe(cut_path, cache_index=False).trajectory
    assert (len(got), got.truncated_frames) == (len(plain), plain.truncated_frames), cut

# Corrupt data is an error, not frames
broken = bytearray(packed)
broken[len(broken) // 2] ^= 0xFF
open(joined + ".bad.gz", "wb").write(bytes(broken))
try:
    trajet.Universe(joined + ".bad.gz").trajectory.timeseries()
    raise AssertionError("a corrupt gzip dump was read")
except trajet.TrajetError as e:
    assert "could not be decompressed" in str(e), e

# One pass over the stream reads all of it, with threads and without, and whatever is cut
long_dump = os.path.join(TMP_DIR, "long.lammpstrj")
write_dump(long_dump, n_frames=90, n_atoms=40, seed=5)
plain = trajet.Universe(long_dump, cache_index=False).trajectory
whole = plain.timeseries()
opened = []
real_open = CompressedDump._open
CompressedDump._open = lambda self: opened.append(self.path) or real_open(self)
saved_threads = os.environ.get("TRAJET_NUM_THREADS")
try:
    for cores in ("1", "4"):
        os.environ["TRAJET_NUM_THREADS"] = cores
        for copy in compressed_copies(long_dump):
            for chunk in (50, 5000, 1 << 20):
                def fresh():
                    opened.clear()
                    return trajet.Universe(copy, chunk_size=chunk).trajectory

                t = fresh()
                assert "uncounted" in repr(t) or t._files.counted
                got = t.timeseries()
                assert got.tobytes() == whole.tobytes() and got.flags.owndata
                assert len(opened) == 1, (cores, chunk, opened)
                assert len(t) == 90 and t.truncated_frames == 0 and len(opened) == 1
                assert repr(t) == repr(plain).replace(repr(long_dump), repr(copy))

                t = fresh()
                assert [ts.positions.tobytes() for ts in t] == [f.tobytes() for f in whole]
                assert len(opened) <= 2     # The second is the rewind to frame 0

                for cut in (slice(3, 60, 7), slice(5, None, 3), slice(80, 500), slice(95, None),
                            slice(-5, None), slice(None, None, -9), slice(20, 10), slice(0, 0)):
                    assert fresh().timeseries(start=cut.start, stop=cut.stop, step=cut.step) \
                        .tobytes() == whole[cut].tobytes(), cut
                    assert [ts.frame for ts in fresh()[cut]] == list(range(90))[cut], cut
                for order in ("fca", "afc", "caf"):
                    assert np.array_equal(fresh().timeseries(order=order),
                                          plain.timeseries(order=order)), order
                out = np.empty_like(whole)
                assert fresh().timeseries(out=out) is out and out.tobytes() == whole.tobytes()
                assert fresh()[-1].positions.tobytes() == whole[-1].tobytes()
                for bad in (90, -91):
                    try:
                        fresh()[bad]
                        raise AssertionError("a frame past the end was read")
                    except IndexError:
                        pass

                # Left half way: closing ends the thread, and nothing is read after it
                t = fresh()
                t[2]
                stream = t._files.frames.stream
                worker = stream._stream._thread if isinstance(stream._stream, Ahead) else None
                assert cores == "4" or worker is None
                t.close()
                assert worker is None or not worker.is_alive()

    # Left open when Python exits: no message, no hang
    script = f"import trajet; u = trajet.Universe({long_dump + '.gz'!r}, chunk_size=50)"
    ran = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, timeout=60,
                         cwd=Path(trajet.__file__).parents[1],
                         env={**os.environ, 'TRAJET_NUM_THREADS': "4"})
    assert (ran.returncode, ran.stderr) == (0, ""), ran.stderr

    # A bad row in the middle is the error, not a bad header further on
    os.environ["TRAJET_NUM_THREADS"] = "4"
    frames = frames_of(long_dump)
    rows = frames[40].split("\n")
    rows[12] = "7 1 x y z"
    frames[40] = "\n".join(rows)
    frames[70] = frames[70].replace("NUMBER OF ATOMS", "NUMBER OF ATOMZ")
    broken = os.path.join(TMP_DIR, "two_errors.lammpstrj")
    open(broken, "w").write("".join(frames))
    for chunk in (50, 5000, 1 << 20):
        try:
            trajet.Universe(compressed_copies(broken)[0], chunk_size=chunk).trajectory.timeseries()
            raise AssertionError("a broken dump was read")
        except trajet.TrajetError as e:
            # A window as big as the file has the bad header in it
            assert "frame 40" in str(e) or chunk == 1 << 20, (chunk, e)

    # Many files share the buffers they keep, and hold no file open
    folder = os.path.join(TMP_DIR, "many")
    os.mkdir(folder)
    for k, frame in enumerate(frames_of(long_dump)):
        open(os.path.join(folder, f"d.{k}.gz"), "wb").write(gzip.compress(frame.encode()))
    u = trajet.Universe(os.path.join(folder, "d.*.gz"))
    assert u.trajectory.timeseries().tobytes() == whole.tobytes()
    assert len(u.trajectory._files._recent) <= 4
    assert all(stream._stream is None for stream in u.trajectory._files._streams)
finally:
    CompressedDump._open = real_open
    os.environ.pop("TRAJET_NUM_THREADS")
    if saved_threads is not None:
        os.environ["TRAJET_NUM_THREADS"] = saved_threads

try:
    trajet.Universe(joined + ".gz", chunk_size=0)
    raise AssertionError("chunk_size=0 accepted")
except ValueError:
    pass

# A dump's ids, types and elements are read when first asked for, and are what they were
from trajet.files import decode

lazy = os.path.join(TMP_DIR, "lazy.lammpstrj")
with open(lazy, "w") as f:
    for step in range(3):
        f.write(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n4\nITEM: BOX BOUNDS pp pp pp\n"
                "0 9\n0 9\n0 9\nITEM: ATOMS id element x y z type\n"
                "7 Na 1 2 3 1\n3 O 4 5 6 long_type\n9 H 1 1 1 2\n5 C 2 2 2 1\n")

u = trajet.Universe(lazy, cache_index=False)
assert u._first == {} and u.atoms.n_atoms == len(u.atoms) == 4
u.trajectory.timeseries()
assert u._first == {}
assert list(u.atoms.ids) == [3, 5, 7, 9] and list(u._first) == ["id"]
assert list(u.atoms.types) == ["long_type", "1", "1", "2"] and u.atoms.types.dtype == "U9"
assert list(u.atoms.elements) == ["O", "C", "Na", "H"]
assert u.atoms.types is not None and u._types is u._types
assert list(u.select_atoms("type 1").ids) == [5, 7]

# So is frame 0 itself, whichever way it is asked for
def frame_0(open_it, use) -> bytes:
    reader = open_it()
    assert reader._unread and reader.n_atoms == 4 and reader.frame == 0 and reader.dt == 1.0
    ts = use(reader)
    assert not reader._unread and ts is reader.ts and ts.frame == 0 and ts.n_atoms == 4
    return ts.positions.tobytes()

opened = lambda: trajet.Universe(lazy, cache_index=False).trajectory
want = trajet.Universe(lazy, cache_index=False).trajectory[0].positions.tobytes()
for use in (lambda r: r.ts, lambda r: r[0], lambda r: r.rewind(), lambda r: (r.close(), r.ts)[1],
            lambda r: (r.timeseries(), r.ts)[1], lambda r: (list(r), r.ts)[1]):
    assert frame_0(opened, use) == want
assert opened().next().frame == 1
u = trajet.Universe(lazy, cache_index=False)
assert u.atoms.positions.tobytes() == want

# Threads asking for it at once all see it whole
from concurrent.futures import ThreadPoolExecutor
for _ in range(50):
    reader = opened()
    with ThreadPoolExecutor(8) as pool:
        got = list(pool.map(lambda _: reader.ts.positions.tobytes(), range(8)))
    assert got == [want] * 8

# Atoms picked by id, in batches: the same as taking them from the whole frame, whatever the ids,
# the order and the numbers, with errors in the rows asked for and in the others
rng = np.random.default_rng(11)
STYLES = ("{:.6g}", "{:.8f}", "{:.17g}", "{:.0f}")

def write_picking(ids: np.ndarray, style: str, id_last: bool = False) -> list[str]:
    global picking
    picking = new_path("picking")
    names = ["id", "x", "y", "z", "ix", "iy", "iz", "q"]
    rows = []
    for atom in ids:
        row = [str(atom), *(style.format(v) for v in rng.normal(size=3) * 9),
               *map(str, rng.integers(-2, 3, 3)), style.format(rng.normal())]
        rows.append(" ".join(row[1:] + row[:1] if id_last else row))
    write_rows(picking, " ".join(names[1:] + names[:1] if id_last else names), rows)
    return rows

def pick(ids: list, columns: list[str] = ["x", "z", "q"]) -> np.ndarray:
    reader = trajet.Universe(picking, cache_index=False).trajectory
    return reader.read_columns(0, columns, ids=np.array(ids, dtype=np.int64))

for n in (1, 2, 63, 64, 65, 127, 128, 129, 400):
    for ids in (np.arange(1, n + 1), np.arange(n) - n // 2, np.arange(n) * 15 + 10**9,
                np.arange(n) * 10**6 + 3, np.unique(rng.integers(-n, 9 * n, n))):
        for style in STYLES:
            write_picking(rng.permutation(ids), style, id_last=n % 2 == 0)
            for options in ({}, {'unwrap_images': True}, {'absolute_coordinates': True}):
                reader = trajet.Universe(picking, cache_index=False, **options)
                whole = reader.trajectory.timeseries()
                table = reader.trajectory.read_columns(0, ["x", "z", "q"])
                for share in (0.02, 0.5, 1.0):
                    at = np.flatnonzero(rng.random(len(ids)) < share)
                    got = reader.trajectory.timeseries(reader.atoms[at])
                    assert got.tobytes() == whole[:, at].tobytes(), (n, style, options, share)
                    got = reader.trajectory.read_columns(0, ["x", "z", "q"], ids=ids[at])
                    assert got.tobytes() == table[at].tobytes(), (n, style, share)

for bad in (0, 63, 64, 130, 199):
    for column, asked_only in ((1, True), (0, False)):
        rows = write_picking(np.arange(1, 201), "{:.6g}")
        fields = rows[bad].split()
        fields[column] += "x"
        rows[bad] = " ".join(fields)
        picking = new_path("picking")
        write_rows(picking, "id x y z ix iy iz q", rows)
        others = [k for k in range(1, 201) if k != bad + 1]
        for ids, broken in ((others, not asked_only), (range(1, 201), True)):
            try:
                assert pick(ids).shape == (len(ids), 3) and not broken, (bad, column)
            except trajet.TrajetError as e:
                assert broken and f"line {bad + 10})" in str(e), (bad, column, e)

# An id twice is an error only if it is asked for, as is one that is not there
write_picking(np.array([*range(1, 101), 7]), "{:.6g}")
assert pick([6, 8]).shape == (2, 3)
for ids, text in (([6, 7, 8], "repeated"), ([6, 101], "not in this frame"),
                  ([-2**61, 2**61], "not in this frame")):
    try:
        pick(ids)
        raise AssertionError(f"ids {ids} were read")
    except trajet.TrajetError as e:
        assert text in str(e), e
assert pick([]).shape == (0, 3)
passed += 1

# positions, velocities and forces are parsed when asked for, and from then on at every move
import copy
import itertools
import pickle

GROUP_NAMES = ("positions", "velocities", "forces")

def write_groups(coords: str = "x y z ix iy iz", bad: str | None = None) -> str:
    "The path of a dump of 5 frames; the last atom of frame 2 has a word in column bad"
    path = new_path("on_demand")
    names = f"id {coords} vx vy vz fx fy fz c_pe".split()
    rng = np.random.default_rng(5)
    with open(path, "w") as f:
        for frame in range(5):
            f.write(f"ITEM: TIMESTEP\n{frame}\nITEM: NUMBER OF ATOMS\n70\n"
                    f"ITEM: BOX BOUNDS pp pp pp\n-1.5 9\n0.25 7\n0 9\nITEM: ATOMS {' '.join(names)}\n")
            for atom in rng.permutation(70) + 1:
                row = [str(atom), *(f"{v:.6g}" for v in rng.normal(size=len(names) - 1))]
                for k, name in enumerate(names):
                    if name in ("ix", "iy", "iz"):
                        row[k] = str(rng.integers(-2, 3))
                f.write(" ".join(row) + "\n")
    if bad:
        lines = open(path).read().split("\n")
        at = 3 * 79 - 1
        row = lines[at].split()
        row[names.index(bad)] = "oops"
        lines[at] = " ".join(row)
        path = new_path("on_demand")
        open(path, "w").write("\n".join(lines))
    return path

def reads_of(reader) -> list:
    "What is parsed from now on, as (frame, groups)"
    reads, source = [], reader._ts._source
    for one in (reader, source):
        def spy(plan, groups, arrays, extras=(), read=one._read_groups):
            if groups or extras:
                reads.append((plan.index, *groups))
            return read(plan, groups, arrays, extras)
        one._read_groups = spy
    return reads

for coords, options in (("x y z ix iy iz", {}), ("x y z", {'absolute_coordinates': True}),
                        ("x y z ix iy iz", {'unwrap_images': True}), ("xs ys zs", {}),
                        ("x y z", {'additional_columns': ["c_pe", "vx"]})):
    on_demand = write_groups(coords)
    fresh = lambda path=on_demand: trajet.Universe(path, cache_index=False, **options).trajectory
    want = {'positions': fresh().timeseries(),
            'velocities': fresh().timeseries(columns="velocities"),
            'forces': fresh().timeseries(columns="forces")}
    pe = fresh().timeseries(columns="c_pe")[:, :, 0]
    for path in (on_demand, compressed_copies(on_demand)[0]):
        for size in range(4):
            for asked in itertools.combinations(GROUP_NAMES, size):
                reader = fresh(path)
                for ts in reader:
                    assert ts.has_positions and ts.has_velocities and ts.has_forces
                    for name in asked:
                        assert getattr(ts, name).tobytes() == want[name][ts.frame].tobytes(), \
                            (coords, options, asked, name, ts.frame)
                    if 'additional_columns' in options:
                        assert np.array_equal(ts.data["c_pe"], pe[ts.frame])
                        assert np.array_equal(ts.data["vx"], want['velocities'][ts.frame, :, 0])
                    assert ts._used == set(asked)

on_demand = write_groups()
opened_groups = lambda path=None: trajet.Universe(path or on_demand, cache_index=False).trajectory
first, vel = opened_groups().timeseries(), opened_groups().timeseries(columns="velocities")

reader = opened_groups()
reads = reads_of(reader)
for ts in reader:
    pass
assert reads == []
for ts in reader:
    ts.positions, ts.positions
assert reads == [(k, "positions") for k in (0, 1, 2, 3, 4, 0)], reads    # Then rewinds
reads.clear()
reader[3].velocities
reader[4]
assert reads == [(3, "positions"), (3, "velocities"), (4, "positions", "velocities")], reads

# An array handed out follows the Timestep, asked for again or not; so does one put there
reader = opened_groups()
held = reader.ts.positions
for ts in reader:
    assert np.array_equal(held, first[ts.frame])
assert reader.ts.positions is held
for mine in (np.zeros((70, 3), dtype=np.float32), np.zeros((70, 6))[:, ::2],
             np.zeros((70, 3), order="F")):
    reader[1].positions = mine
    assert reader.ts.positions is mine and not mine.any()
    reader[2]
    assert reader.ts.positions is mine and np.array_equal(mine, first[2].astype(mine.dtype))
reader = opened_groups()
reader.ts.positions += 1
assert np.array_equal(reader.ts.positions, first[0] + 1)
assert np.array_equal(reader[0].positions, first[0])

# After closing, with the reader gone, and in copies
reader = opened_groups()
ts = reader[3]
reader.close()
assert np.array_equal(ts.velocities, vel[3]) and np.array_equal(ts.positions, first[3])
assert np.array_equal(opened_groups()[2].velocities, vel[2])
reader = opened_groups()
for clone in (copy.copy, copy.deepcopy, lambda ts: pickle.loads(pickle.dumps(ts))):
    kept = clone(reader[1])
    assert kept.frame == 1 and kept.data == reader.ts.data
    assert np.array_equal(kept.positions, first[1]) and np.array_equal(kept.velocities, vel[1])
kept = copy.deepcopy(reader[1])
reader[2]
assert np.array_equal(kept.positions, first[1]) and np.array_equal(reader.ts.positions, first[2])

# Nothing holds the file once the reader and its Timestep are gone, without waiting for gc
gc.disable()
try:
    reader = opened_groups()
    reader[1].positions
    files = weakref.ref(reader._files)
    del reader
    assert files() is None
finally:
    gc.enable()

# A bad number is an error when its group is asked for, and leaves the frame before whole
on_demand = write_groups(bad="vz")
for path in (on_demand, compressed_copies(on_demand)[0]):
    reader = opened_groups(path)
    assert len([ts.positions for ts in reader]) == 5
    try:
        reader[2].velocities
        raise AssertionError("a word in vz was read")
    except trajet.TrajetError as e:
        assert "frame 2" in str(e) and "'vz'" in str(e), e
    reader = opened_groups(path)
    held = reader[1].velocities
    good = held.copy()
    try:
        reader[2]
        raise AssertionError("a word in vz was read at a move")
    except trajet.TrajetError as e:
        assert "frame 2" in str(e), e
    assert reader.frame == reader.ts.frame == 1 and reader.ts.data['step'] == 1
    assert np.array_equal(reader.ts.velocities, good) and reader.ts.velocities is held
    assert np.array_equal(reader[3].velocities, opened_groups()[3].velocities)

# Threads asking for different groups at once
on_demand = write_groups()
for _ in range(30):
    ts = opened_groups()[1]
    with ThreadPoolExecutor(6) as pool:
        got = list(pool.map(lambda name: getattr(ts, name).tobytes(), GROUP_NAMES[:2] * 3))
    assert got == [first[1].tobytes(), vel[1].tobytes()] * 3
passed += 1

# What the header shows is still an error on opening
try:
    trajet.Universe(lazy, cache_index=False, unwrap_images=True)
    raise AssertionError("unwrapping without image flags was accepted")
except ValueError as e:
    assert "image flag" in str(e), e

# After closing, and from another frame, it is still frame 0's
u = trajet.Universe(lazy, cache_index=False)
u.trajectory[2]
u.trajectory.close()
assert list(u.atoms.ids) == [3, 5, 7, 9] and list(u.atoms.elements) == ["O", "C", "Na", "H"]

# A compressed dump has them from the start: going back for them could cost a whole pass
assert set(trajet.Universe(compressed_copies(lazy)[0])._first) == {"id", "type", "element"}
v = trajet.Universe(lazy, compressed_copies(lazy)[0])
assert list(v.atoms.types) == ["long_type", "1", "1", "2"]

for values in ([], [b""], [b"", b""], [b"C", b"Na", b""], ["é".encode(), b"abc"], [b"12345678"],
               [b"a" * 16, b"b"], [b"x\0y", b"z"], ["日本".encode()]):
    for width in (16, 24):
        raw = np.array(values, dtype=f"S{width}")
        want = np.char.decode(raw, "utf-8")
        got = decode(raw)
        assert got.dtype == want.dtype and got.tolist() == want.tolist(), (values, got, want)

# timeseries of other columns: what reading them frame by frame gives, however it is asked for
def fails(error: type, text: str, call) -> None:
    try:
        call()
    except error as e:
        assert text in str(e), (text, e)
        return
    raise AssertionError(f"expected {error.__name__}: {text}")

names = ["id", "type", "x", "y", "z", "vx", "vy", "vz", "fx", "fy", "fz", "c_pe"]
sets = [(["vx", "vy", "vz"], "velocities"), (["fx", "fy", "fz"], "forces"), (["c_pe"], "c_pe"),
        (["c_pe", "z", "vx", "type", "id"], ["c_pe", "z", "vx", "type", "id"]),
        (["c_pe", "vx", "vy", "vz"], ["c_pe", "velocities"])]
for case, kw in enumerate(({}, {'id_gaps': True, 'triclinic': True}, {'crlf': True},
                           {'columns': names[1:], 'shuffle': False})):
    # A file each: Windows can't overwrite one still mapped
    moving = os.path.join(TMP_DIR, f"moving_{case}.lammpstrj")
    kw = {'n_frames': 20, 'n_atoms': 30, 'columns': names, **kw}
    truth = write_dump(moving, seed=case, **kw)
    # With gaps every frame has other ids, so only all atoms are in each
    groups = [slice(None)] if "id_gaps" in kw else [slice(None), slice(4, 20, 3), [7, 2, 7, 0], [5]]
    split = os.path.join(TMP_DIR, f"parts_{case}.%.lammpstrj")
    targets = [moving, *compressed_copies(moving)]
    if "id" in kw['columns']:
        rng = np.random.default_rng(case)
        shares = [split_frame(frame, 3, rng) for frame in frames_of(moving)]
        for proc in range(3):
            with open(split.replace("%", str(proc)), "w") as f:
                f.write("".join(share[proc] for share in shares))
        targets.append(split)

    for target in targets:
        for wanted, asked in sets:
            if not set(wanted) <= set(truth[0]['columns']):
                continue
            at = [truth[0]['columns'].index(name) for name in wanted]
            want = np.stack([frame['table'][:, at] for frame in truth])
            for threads in (1, 4):
                def read(group=None, **more):
                    u = trajet.Universe(target, cache_index=False)
                    atoms = None if group is None else u.atoms[group]
                    return u.trajectory.timeseries(atoms, columns=asked, threads=threads, **more)

                assert read().tobytes() == want.tobytes(), (target, asked)
                for group in groups:
                    assert np.array_equal(read(group, start=3, stop=17, step=4),
                                          want[3:17:4][:, group]), (target, asked, group)
                for order in ("afc", "caf", "fca"):
                    axes = ["fac".index(axis) for axis in order]
                    assert np.array_equal(read(order=order), want.transpose(axes)), order
                out = np.full(want.shape, np.nan, dtype=np.float32)
                assert read(out=out) is out and np.array_equal(out, want.astype(np.float32))
                fails(ValueError, "out must have shape", lambda: read(out=np.empty((20, 30, 9))))

        # The current frame's own arrays, and positions, are the same as ever
        u = trajet.Universe(target, cache_index=False)
        vel = u.trajectory.timeseries(columns="velocities")
        force = u.trajectory.timeseries(columns="forces")
        for ts, xyz in zip(u.trajectory, u.trajectory.timeseries()):
            assert ts.velocities.tobytes() == vel[ts.frame].tobytes()
            assert ts.forces.tobytes() == force[ts.frame].tobytes()
            assert ts.positions.tobytes() == xyz.tobytes()

    t = trajet.Universe(moving, cache_index=False).trajectory
    for bad in ([], ["vx", "vx"], ["velocities", "vy"], "", ["positions"]):
        fails((KeyError if bad == "" else ValueError), "", lambda: t.timeseries(columns=bad))
    fails(KeyError, "'nope' not in frame 0", lambda: t.timeseries(columns=["vx", "nope"]))

# As the file has them: a scaled column is not converted, nor an origin subtracted
scaled = os.path.join(TMP_DIR, "scaled_columns.lammpstrj")
truth = write_dump(scaled, columns=("id", "xs", "ys", "zs"), triclinic=True)
got = trajet.Universe(scaled, cache_index=False).trajectory.timeseries(columns=["xs", "ys", "zs"])
assert got.tobytes() == np.stack([frame['table'][:, 1:] for frame in truth]).tobytes()

# Atoms that come and go: an error, or the group's rows
varied = os.path.join(TMP_DIR, "varied_columns.lammpstrj")
truth = write_dump(varied, n_frames=6, n_atoms=40, columns=names, varying_atoms=True, seed=3)
u = trajet.Universe(varied, cache_index=False)
fails(trajet.TrajetError, "atom count changes",
      lambda: u.trajectory.timeseries(columns="velocities"))
got = u.trajectory.timeseries(u.atoms[:20], columns="velocities")
assert np.array_equal(got, np.stack([frame['table'][:20, 5:8] for frame in truth]))

# Text says so; so does a column that later frames lack
t = trajet.Universe(lazy, cache_index=False).trajectory
fails(trajet.TrajetError, "'element' (it holds text", lambda: t.timeseries(columns="element"))
fails(trajet.TrajetError, "'element' (it holds text",
      lambda: t.timeseries(columns=["x", "element"]))
frames = frames_of(moving)
frames[9] = frames[9].replace("c_pe", "c_ke")
fewer = os.path.join(TMP_DIR, "fewer.lammpstrj")
with open(fewer, "w") as f:
    f.write("".join(frames))
t = trajet.Universe(fewer, cache_index=False).trajectory
fails(KeyError, "'c_pe' not in frame 9", lambda: t.timeseries(columns="c_pe"))

# A data file has velocities only
u = trajet.Universe(SMALL_DATA)
want = u.trajectory.ts.velocities
assert np.array_equal(u.trajectory.timeseries(columns="velocities"), want[None])
assert np.array_equal(u.trajectory.timeseries(u.atoms[3:9], columns=["vz", "vx"], order="afc"),
                      want[3:9][:, None, [2, 0]])
assert u.trajectory.timeseries(start=1).shape == (0, len(want), 3)
fails(KeyError, "'fx' not in the data file", lambda: u.trajectory.timeseries(columns="forces"))

# Small frames are read many to a call: the same as one at a time, wherever a frame differs from
# the ones before it, over steps, threads, files and selections
def one_by_one(u, group=None, start=None, stop=None, step=None) -> np.ndarray:
    picked = slice(None) if group is None else group.indices
    return np.stack([ts.positions[picked].copy() for ts in u.trajectory[start:stop:step]])

for columns, options in ((("id", "type", "x", "y", "z"), {}),
                         (("id", "xs", "ys", "zs"), {}),
                         (("x", "y", "z", "id", "vx"), {'absolute_coordinates': True}),
                         (("id", "x", "y", "z", "ix", "iy", "iz"), {'unwrap_images': True})):
    for triclinic in (False, True):
        path = new_path("runs")
        write_dump(path, n_frames=150, n_atoms=7, columns=columns, triclinic=triclinic, seed=5)
        u = trajet.Universe(path, cache_index=False, **options)
        for steps in ({}, {'start': 3, 'stop': 140, 'step': 7},
                      {'step': -3}):
            want = one_by_one(u, **steps)
            for threads in (1, 3, 40):
                got = u.trajectory.timeseries(threads=threads, **steps)
                assert got.tobytes() == want.tobytes(), (columns, triclinic, steps, threads)
        group = u.atoms[2:5]
        got = u.trajectory.timeseries(group, threads=2)
        assert got.tobytes() == one_by_one(u, group).tobytes()

# Frames whose columns move, or that are of another file
path = new_path("runs")
write_dump(path, n_frames=60, n_atoms=7, columns=("id", "x", "y", "z"), seed=6)
frames = frames_of(path)
for k in (0, 17, 18, 40, 59):
    lines = frames[k].splitlines()
    rows = [f"{z} {i} {x} {y}" for i, x, y, z in map(str.split, lines[9:])]
    frames[k] = "\n".join([*lines[:8], "ITEM: ATOMS z id x y", *rows, ""])
moved = new_path("runs")
with open(moved, "w") as f:
    f.write("".join(frames))
u, v = (trajet.Universe(p, cache_index=False) for p in (path, moved))
for threads in (1, 2):
    assert v.trajectory.timeseries(threads=threads).tobytes() == one_by_one(u).tobytes()
with warnings.catch_warnings():
    warnings.simplefilter("ignore")     # Repeated timesteps
    both = trajet.Universe([path, moved], cache_index=False)
assert both.trajectory.timeseries(threads=2).tobytes() == one_by_one(both).tobytes()

# A bad row in the middle of a run is the one named
frames[33] = frames[33].replace(frames[33].splitlines()[11], "3 1 x 2", 1)
bad = new_path("runs")
with open(bad, "w") as f:
    f.write("".join(frames))
u = trajet.Universe(bad, cache_index=False)
line = sum(frame.count("\n") for frame in frames[:33]) + 12
for threads in (1, 4):
    fails(trajet.TrajetError, f"frame 33, line {line}",
          lambda: u.trajectory.timeseries(threads=threads))

# With many columns after those read, the rest are counted, not listed: the same values, and a
# row with one too few or too many is still an error
rng = np.random.default_rng(8)
for n_columns, n_atoms in ((60, 1), (60, 130), (900, 90), (9000, 3)):
    names = ["id", "x", "y", "z", *(f"c{k}" for k in range(n_columns - 4))]
    table = rng.normal(size=(n_atoms, n_columns))
    rows = [" ".join([str(k + 1), *(f"{v:g}" for v in table[k, 1:])])
            for k in rng.permutation(n_atoms)]
    header = " ".join(names)
    path = new_path("many_columns")
    write_rows(path, header, rows)
    want = np.array([[float(v) for v in row.split()] for row in rows])
    want = want[np.argsort(want[:, 0])]
    t = trajet.Universe(path, cache_index=False).trajectory
    for some in (["x", "y", "z"], ["z", "id"], names[-2:], names):
        columns = [names.index(name) for name in some]
        assert np.array_equal(t.read_columns(0, some), want[:, columns])
    odd = np.arange(1, n_atoms + 1, 2)
    assert np.array_equal(t.read_columns(0, ["y"], ids=odd), want[::2, 2:3])

    for changed in (rows[-1] + " 1", rows[-1].rsplit(" ", 1)[0]):
        path = new_path("many_columns")
        write_rows(path, header, [*rows[:-1], changed])
        fails(trajet.TrajetError, f"line {n_atoms + 9}",
              lambda: trajet.Universe(path, cache_index=False).trajectory.read_columns(0, ["x"]))

print(f"all {passed} generated cases + error cases passed")
