# trajet

[![PyPI](https://img.shields.io/pypi/v/trajet)](https://pypi.org/project/trajet/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25157403.svg)](https://doi.org/10.5281/zenodo.25157403)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/farismuhammad17/trajet/blob/main/LICENSE)
[![wheels](https://github.com/farismuhammad17/trajet/actions/workflows/wheels.yml/badge.svg)](https://github.com/farismuhammad17/trajet/actions/workflows/wheels.yml)

trajet is the fastest of every LAMMPS dump reader we've benchmarked, including MDAnalysis, OVITO, ASE, and mdapy, with bit-identical output.

```python
import trajet

u = trajet.Universe("run.lammpstrj")
xyz = u.trajectory.timeseries()         # (frames, atoms, 3) float64, sorted by atom id
```

Coming from MDAnalysis, ASE, OVITO or a hand-written reader? See [Porting](https://github.com/farismuhammad17/trajet/tree/main/Porting). We also provide [instructions](https://github.com/farismuhammad17/trajet/tree/main/Porting/INTEGRATION.md) on how you can integrate trajet into your codebase without having to lose the features of the libraries you currently use.

## Benchmark

![Read time of trajet, MDAnalysis, ASE, OVITO and mdapy](https://raw.githubusercontent.com/farismuhammad17/trajet/main/benchmark/results/time.png)

<img src="https://raw.githubusercontent.com/farismuhammad17/trajet/main/benchmark/results/throughput.png" alt="Read speed in MB/s of each reader" width="49%"> <img src="https://raw.githubusercontent.com/farismuhammad17/trajet/main/benchmark/results/memory.png" alt="Peak memory of each reader" width="49%">

Every atom position of every frame of a LAMMPS melt dump, read into one array, warm page cache. Every reader's array is checked against trajet's. How it is measured, and how to run it yourself, is in [benchmark/README.md](https://github.com/farismuhammad17/trajet/blob/main/benchmark/README.md); the raw numbers are in [benchmark/results](https://github.com/farismuhammad17/trajet/tree/main/benchmark/results). This table is copied from `benchmark/results/benchmark.md` whenever the benchmark runs:

<!-- benchmark:start -->

aarch64, 8 cores, Linux-6.18.33.2-microsoft-standard-WSL2-aarch64-with-glibc2.43, Python 3.14.4. 1 untimed warm-up round, then the timed runs in rotating order, as many as the runs column says, warm page cache, median shown.

| library | version | file | runs | read, median s (min-max) | MB/s | import (s) | import + read (s) | first run (s) | cores used | peak memory (MB) | of which imports (MB) | max abs diff vs first library |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| trajet | 1.4.0 | 10mb | 5 | 0.041 (0.032-0.065) | 249.5 | 0.014 | 0.054 | 0.084 | 1.3 | 58 | 37 | 0.00e+00 |
| trajet, 1 thread | 1.4.0 | 10mb | 5 | 0.017 (0.012-0.035) | 588.5 | 0.010 | 0.026 | 0.054 | 1.0 | 43 | 37 | 0.00e+00 |
| MDAnalysis | 2.11.0 | 10mb | 5 | 0.658 (0.577-0.770) | 15.5 | 0.367 | 1.077 | 1.290 | 1.0 | 94 | 89 | 9.52e-07 |
| ASE | 3.30.0 | 10mb | 5 | 0.242 (0.232-0.291) | 42.1 | 0.332 | 0.572 | 0.879 | 1.0 | 102 | 86 | 0.00e+00 |
| OVITO | 3.18.0 | 10mb | 5 | 0.175 (0.146-0.251) | 58.3 | 0.148 | 0.321 | 0.701 | 1.0 | 105 | 87 | 0.00e+00 |
| mdapy | 2.3.0 | 10mb | 5 | 0.183 (0.123-0.264) | 55.9 | 0.220 | 0.417 | 0.370 | 1.0 | 120 | 89 | 0.00e+00 |
| trajet | 1.4.0 | 50mb | 5 | 0.062 (0.029-0.077) | 793.4 | 0.011 | 0.077 | 0.087 | 2.2 | 83 | 37 | 0.00e+00 |
| trajet, 1 thread | 1.4.0 | 50mb | 5 | 0.062 (0.043-0.088) | 800.8 | 0.010 | 0.071 | 0.069 | 1.0 | 61 | 37 | 0.00e+00 |
| MDAnalysis | 2.11.0 | 50mb | 5 | 2.962 (2.882-3.164) | 16.7 | 0.345 | 3.288 | 3.378 | 1.0 | 111 | 89 | 9.52e-07 |
| ASE | 3.30.0 | 50mb | 5 | 1.218 (1.077-1.507) | 40.6 | 0.349 | 1.567 | 1.451 | 1.0 | 162 | 86 | 0.00e+00 |
| OVITO | 3.18.0 | 50mb | 5 | 0.582 (0.542-0.788) | 84.9 | 0.149 | 0.758 | 0.672 | 1.0 | 138 | 87 | 0.00e+00 |
| mdapy | 2.3.0 | 50mb | 5 | 0.629 (0.357-0.795) | 78.6 | 0.212 | 0.846 | 0.580 | 1.0 | 176 | 89 | 0.00e+00 |
| trajet | 1.4.0 | 100mb | 5 | 0.084 (0.038-0.102) | 1232.7 | 0.011 | 0.092 | 0.094 | 3.9 | 106 | 37 | 0.00e+00 |
| trajet, 1 thread | 1.4.0 | 100mb | 5 | 0.093 (0.058-0.224) | 1114.6 | 0.013 | 0.108 | 0.201 | 1.0 | 80 | 37 | 0.00e+00 |
| MDAnalysis | 2.11.0 | 100mb | 5 | 6.145 (5.982-6.604) | 16.8 | 0.344 | 6.523 | 6.683 | 1.0 | 131 | 89 | 1.90e-06 |
| ASE | 3.30.0 | 100mb | 5 | 2.690 (2.399-3.062) | 38.4 | 0.344 | 3.019 | 2.876 | 1.0 | 246 | 86 | 0.00e+00 |
| OVITO | 3.18.0 | 100mb | 5 | 1.177 (1.019-1.360) | 87.7 | 0.154 | 1.334 | 1.171 | 1.0 | 181 | 87 | 0.00e+00 |
| mdapy | 2.3.0 | 100mb | 5 | 0.989 (0.743-1.145) | 104.4 | 0.221 | 1.210 | 0.964 | 1.0 | 251 | 89 | 0.00e+00 |
| trajet | 1.4.0 | 500mb | 5 | 0.135 (0.098-0.377) | 3702.5 | 0.014 | 0.150 | 0.575 | 4.8 | 311 | 37 | 0.00e+00 |
| trajet, 1 thread | 1.4.0 | 500mb | 5 | 0.433 (0.373-0.685) | 1158.5 | 0.013 | 0.480 | 0.968 | 1.0 | 232 | 37 | 0.00e+00 |
| MDAnalysis | 2.11.0 | 500mb | 5 | 28.902 (26.624-30.052) | 17.4 | 0.367 | 29.269 | 30.837 | 1.0 | 297 | 89 | 1.90e-06 |
| ASE | 3.30.0 | 500mb | 5 | 13.316 (12.106-14.499) | 37.7 | 0.388 | 13.755 | 15.873 | 1.0 | 838 | 86 | 0.00e+00 |
| OVITO | 3.18.0 | 500mb | 5 | 5.176 (4.842-5.619) | 96.9 | 0.158 | 5.334 | 5.496 | 1.0 | 507 | 87 | 0.00e+00 |
| mdapy | 2.3.0 | 500mb | 5 | 3.252 (3.061-3.786) | 154.2 | 0.254 | 3.456 | 5.169 | 1.0 | 817 | 89 | 0.00e+00 |
| trajet | 1.4.0 | 1gb | 10 | 0.209 (0.133-0.689) | 4969.7 | 0.012 | 0.223 | 0.162 | 5.7 | 550 | 37 | 0.00e+00 |
| trajet, 1 thread | 1.4.0 | 1gb | 10 | 0.689 (0.487-1.028) | 1505.7 | 0.011 | 0.701 | 1.141 | 0.9 | 436 | 37 | 0.00e+00 |
| MDAnalysis | 2.11.0 | 1gb | 5 | 61.063 (58.339-61.665) | 17.0 | 0.379 | 61.422 | 61.434 | 1.0 | 507 | 89 | 3.81e-06 |
| ASE | 3.30.0 | 1gb | 5 | 28.499 (27.793-30.096) | 36.4 | 0.383 | 28.889 | 33.875 | 1.0 | 1626 | 86 | 0.00e+00 |
| OVITO | 3.18.0 | 1gb | 5 | 10.332 (9.958-10.832) | 100.4 | 0.152 | 10.490 | 10.810 | 1.0 | 907 | 87 | 0.00e+00 |
| mdapy | 2.3.0 | 1gb | 5 | 7.094 (6.854-7.148) | 146.2 | 0.254 | 7.369 | 12.797 | 1.0 | 1564 | 89 | 0.00e+00 |
| trajet | 1.4.0 | 3gb | 10 | 0.505 (0.446-0.876) | 6020.5 | 0.012 | 0.517 | 0.785 | 6.5 | 1563 | 37 | 0.00e+00 |
| trajet, 1 thread | 1.4.0 | 3gb | 10 | 1.967 (1.751-2.750) | 1544.9 | 0.012 | 1.978 | 3.155 | 1.0 | 1210 | 37 | 0.00e+00 |

read: the read alone, ranked and plotted. import: the library's own imports on top of numpy, median. import + read: what a script waits for, median. first run: the untimed warm-up run, import + read, the first time the library's files load after the previous size or library; for information, it changes from run to run.

<!-- benchmark:end -->

## Install

```bash
pip install trajet
```

```bash
conda install -c conda-forge trajet
```

Until 1.1.0 trajet was called lammpsx; the API is the same under the new name.

The only dependency is numpy. Extras install the libraries trajet is compared and used with: `trajet[mdanalysis]`, `trajet[zstd]` (for `.zst` dumps before Python 3.14), `trajet[benchmark]` (MDAnalysis, ASE, OVITO, mdapy, matplotlib) and `trajet[all]` (all of those, LAMMPS's Python package and `build`).

Wheels are built for a CPU's baseline (SSE2 on x86-64, NEON on arm64), so they run on any machine of their kind. To build for your own CPU instead (`-march=native`):

```bash
TRAJET_NATIVE=1 pip install --no-binary trajet trajet
```

From a clone:

```bash
pip install -e ".[all]"     # or: make, then use the folder as it is
```

## Use

The API is MDAnalysis's: a `Universe` holds the atoms, and its `trajectory` moves between frames.

```python
u = trajet.Universe("run.lammpstrj")
u.atoms.ids, u.atoms.types
len(u.trajectory)

for ts in u.trajectory[::10]:
    ts.frame, ts.time, ts.data["step"]
    ts.positions, ts.velocities, ts.forces
    ts.dimensions                       # [lx, ly, lz, alpha, beta, gamma]

u.trajectory[500]
u.atoms[:100].positions                 # follows the current frame
xyz = u.trajectory.timeseries()         # (frames, atoms, 3), parsed on every core

oxygen = u.select_atoms("type 2")       # also "id 1:100", "index 0:9", "bynum 1-10", "all"
u.trajectory.timeseries(oxygen, start=100, step=10)
vel = u.trajectory.timeseries(columns="velocities")         # or "forces", or any columns
```

Rows are sorted by `id`, values are float64, and ids are exact int64s. The Timestep is refilled in place on every frame, so copy an array to keep it. Its positions, velocities and forces are parsed when you first ask for them, and from then on at every frame, so a loop that uses only positions never parses the rest, and a bad number is an error when its group is read. Other columns go in `ts.data` with `additional_columns=["c_pe"]`, or `True` for every column MDAnalysis does not read itself.

### Opening files

```python
trajet.Universe("run.lammpstrj")                     # atoms and frames from one dump
trajet.Universe("system.data", "run.lammpstrj")      # topology from a data file
trajet.Universe("system.data", "a.lammpstrj", "b.lammpstrj")     # frames of both, in order
trajet.Universe("system.data")                       # the data file's one frame
trajet.Universe("dump.*.lammpstrj")                  # one file per timestep
trajet.Universe("dump.%.lammpstrj")                  # per-processor files
trajet.Universe(["a.lammpstrj", "b.lammpstrj"])      # a list, in the order given
trajet.Universe("run.lammpstrj.gz")                  # gzip or zstd, as LAMMPS writes them
```

- **Data files** give `atoms.resids`, `atoms.charges`, `atoms.masses`, `atoms.types`, and `u.bonds`, `u.angles`, `u.dihedrals`, `u.impropers` (`.indices` and `.types`). The Atoms columns come from `atom_style` (`"full"`, or MDAnalysis's `"id resid type charge x y z"`), else from the `Atoms # full` comment LAMMPS writes, else from the field count.
- **Patterns**: `*` stands for the timestep and `%` for the processor, as in LAMMPS dump names. Frames are ordered by the timestep inside them, and a timestep found twice is an error. A list keeps its order.
- **Per-processor files** are merged into one frame per timestep, and must agree on timestep, columns and box.
- **Compressed dumps**, gzip (`.gz`) or zstd (`.zst`), are found by their first bytes, whatever their name, and work everywhere a plain dump does: in lists, patterns and processor files. Python only decompresses, `chunk_size` bytes at a time (64 KiB by default, `Universe(..., chunk_size=1 << 20)` for more), straight into a buffer the C core indexes and parses in place, so values are the same as from the plain file. A frame cut off at the end of a chunk is carried into the next one, and a buffer grows to hold a whole frame. Memory stays at a few buffers, whatever the file's size.
- **A compressed dump reads front to back.** Frames are found as the stream reaches them, so opening is quick, and iterating or one `timeseries` decompresses the file once. Going back to an earlier frame starts again from the beginning. The number of frames is known only at the end: `len(u.trajectory)`, `n_frames`, `truncated_frames`, negative indices, and `timeseries` with `out` or an `order` that does not start with `f` read on to it first if it was not reached yet, which costs a second pass. So does every compressed file in a list or pattern, as its frames are counted on opening. The next buffers are decompressed ahead on a thread of their own while frames are parsed (not with `TRAJET_NUM_THREADS=1`). Speed is set by decompression, which runs on one core: gzip at a few hundred MB/s, zstd several times faster. Its index is not saved, and a stream cut off mid-way, as a run still writing it leaves it, is read up to its last whole frame.
- **zstd** needs Python 3.14 or later, or the `zstandard` package (`pip install "trajet[zstd]"`); gzip needs nothing.

### Positions

`lammps_coordinate_convention` picks the columns, as in MDAnalysis: `"unscaled"` (`x y z`), `"scaled"` (`xs ys zs`), `"unwrapped"` (`xu yu zu`), `"scaled_unwrapped"` (`xsu ysu zsu`), or `"auto"`. `unwrap_images=True` adds the `ix iy iz` images. Scaling and unwrapping use LAMMPS's own formula in LAMMPS's order, so they round as LAMMPS does. As in MDAnalysis, positions are shifted so the box starts at 0; `absolute_coordinates=True` keeps LAMMPS's own.

### Text columns

`element` and type labels are read as text: `ts.data["element"]` is a `str` array, and `u.atoms.types` and `u.atoms.elements` are strings, so `select_atoms("type C")` works with labels. `u.trajectory.read_text(frame, name)` reads any column as text.

### Raw columns

```python
u.trajectory.timeseries(columns=["vx", "c_pe"])                     # (frames, atoms, 2), every core
u.trajectory.read_columns(frame, ["x", "c_pe"])                     # float64, sorted by id
u.trajectory.read_columns(frame, ["id", "type", "ix"], dtype=np.int64)  # exact integers
```

`timeseries(columns=...)` takes a name, a list of them, `"velocities"` (`vx vy vz`) or `"forces"` (`fx fy fz`), and every other argument it takes for positions. Columns come as the dump has them: `x y z` or `xs ys zs` asked for by name are neither scaled nor shifted, which positions, read without `columns`, are.

### Threads, subsets and memory

- `timeseries` uses `threads=`, else `TRAJET_NUM_THREADS`, else every core the process may use; opening a dump uses as many to index it. Set `TRAJET_NUM_THREADS=1` when you run your own multiprocessing.
- `timeseries(atomgroup)` parses only that group's rows: the rest are skipped as soon as their id is read.
- `timeseries(out=...)` fills your own array, such as a `.npy` memmap that spills to disk:

```python
shape = (len(u.trajectory), u.atoms.n_atoms, 3)
out = np.lib.format.open_memmap("xyz.npy", mode="w+", dtype=np.float64, shape=shape)
u.trajectory.timeseries(out=out)
```

- Each frame's pages are given back to the system once parsed, so dumps larger than memory read with memory for the output only.

### Reopening

The frame index is saved next to the dump (`.NAME_trajet.idx`), like MDAnalysis's offsets, and reused while the dump's size and modification time are unchanged. A dump changed in the last 2 seconds is not cached, so one still being written never is. `cache_index=False` turns it off.

### Windows

A dump trajet has open is memory-mapped, and Windows does not let a mapped file be overwritten or truncated (LAMMPS appending to it is fine). It is let go as soon as nothing refers to the Universe any more, or at once with `u.trajectory.close()`.

### What it reads

trajet reads LAMMPS text dumps from `dump atom` and `dump custom`, plain or compressed with gzip or zstd. Other dump styles (`local`, `grid`, `xyz`, `yaml`, `cfg`) and binary dumps are not read.

- Any columns named in `ITEM: ATOMS`, numbers or text; orthogonal and triclinic boxes (`xy xz yz`)
- Atom counts that change between frames, ids that are not 1..N
- `ITEM: UNITS` and `ITEM: TIME`, CRLF line endings, no final newline
- A truncated last frame (dropped, and counted in `trajectory.truncated_frames`)
- `nan`, `inf`, `.5`, `5.`, `1E+300`, subnormals, 17-digit output, in any locale
- Bad rows, reported with their frame and line

General triclinic boxes (`ITEM: BOX BOUNDS abc origin`, from `dump_modify triclinic/general yes`) are refused with an error, not read: their atoms are in a rotated frame. A box line with more numbers than its header says is an error too.

## Why it is so fast

Reading a dump is turning text into numbers. trajet does that in C, straight from the file's mapped bytes into the output array, and never runs Python per atom or per frame.

1. **A plain dump is mapped, not read.** `mmap` (`MapViewOfFile` on Windows) gives the parser the page cache's own bytes: no copying into buffers, and no line objects.
2. **Frames are indexed once, on every core.** Opening reads only frame headers. The newlines between them are counted on every core, in 64 KB blocks with vector adds, and atom rows are jumped over by those counts, searching only the block where a frame ends; the frames found are exactly those of a one-thread pass. The index is saved next to the dump, so reopening costs nothing.
3. **Rows are split with SIMD, 64 at a time.** 64 bytes at a time become a bitmask of separators, and each byte of the mask looks up where its bits are, so eight token starts are listed at once with no branch to guess wrong. It is plain C with vector extensions, which compile to SSE2 on x86-64 and NEON on arm64, plus a few instructions of each CPU: no CPU checks at run time.
4. **Numbers are converted two at a time.** A token ends just before the next one starts, so no number looks for its end. Two rows' numbers are checked and converted together with SIMD: the decimal point is slid out, and all the digits become one integer. Each column settles on the parser its numbers need: up to 8 characters as `%g` prints, 16, or 32 as `%.17g` does, with exponents or without.
5. **Floats take the shortest exact path.** Up to 15 digits with a small exponent, which is what LAMMPS writes, take Clinger's path: one exactly rounded division. Up to 19 digits take Eisel–Lemire, one 128-bit multiply by a tabulated power of five, or on arm64 two divisions with an exact remainder between them, for two numbers at once. Only longer numbers fall back to `strtod`.
6. **Only what is asked for is parsed.** Each read plans the columns it needs and skips the rest. `timeseries(group)` drops a row as soon as its id says it is not wanted.
7. **Rows go straight to their place.** When ids are 1..N, as LAMMPS writes them, each row is written at its final index while parsing, so there is no sort; other ids are sorted after.
8. **Conversions happen while parsing.** Scaled coordinates, image unwrapping and the origin shift are done on each row in C, as it is parsed.
9. **Frames are parsed in parallel.** `timeseries` hands frames to every core, and small ones many at a time; the C core releases the GIL and a file can be read by many threads at once.

None of this changes a value. Every fast path has a slow reference it must equal, bit for bit: the SIMD scanner against the scalar one, the parsers against `strtod`, the conversions against LAMMPS's formulas. `scripts/check.sh -f` checks hundreds of millions of cases, and the tests read every case with the SIMD and the scalar scanner.

## How it is built

The C core (`src/`) is compiled into a plain shared library, `trajet/_trajet.so` (`.dylib` on macOS, `.dll` on Windows), which `trajet/_lib.py` loads with ctypes. It links against no Python, so one wheel per platform (`py3-none-<platform>`) serves every Python 3.10+.

- **Flags**: `-O3 -std=c11`, plus `-ffp-contract=off` always: a fused multiply-add rounds differently from LAMMPS's multiply then add, so it is never allowed.
- **Portable by default**: no `-march=native`, so a library runs on any CPU of its kind. SIMD still works, as the baselines (SSE2, NEON) have it.
- **Compilers**: GCC or Clang. On Windows, Clang (the C uses GCC/Clang vector extensions, which MSVC lacks); `setup.py` uses `clang` there unless `CC` says otherwise.
- **pip** runs `setup.py`, which compiles the core with those flags into the package; `CC`, `CFLAGS`, `LDFLAGS`, `ARCHFLAGS` and `TRAJET_NATIVE=1` are honoured.
- **conda**: `conda/recipe.yaml` is the conda-forge recipe, built from the PyPI sdist; `rattler-build build --recipe conda/` builds it locally.
- **CI** (`.github/workflows/`): `wheels.yml` builds a wheel for Linux (x86-64 and arm64, glibc and musl), Windows and macOS, installs each into a clean environment and runs the whole test suite with both row scanners. It calls `fuzz.yml`, which fuzzes the C core on x86-64 and arm64 with GCC and with Clang, since the SIMD code is different machine code on each.
- **Releasing**: push to `main` a commit whose message starts with `v`. Once everything above passed, CI makes a draft GitHub release of `__version__` with every wheel and the sdist attached. Publishing the draft (Latest or not, your choice there) creates the tag and uploads exactly those files to PyPI. The scripts do the steps: `scripts/version.sh 1.2.0` sets the version in every file, `scripts/wheels.sh` runs CI on the work branch, and `scripts/release.sh BRANCH` puts the branch on `main` as one commit whose message is `CHANGELOG.txt`. [scripts/README.md](https://github.com/farismuhammad17/trajet/blob/main/scripts/README.md) explains them.

For working on trajet:

```bash
make                # the portable library, into trajet/
make native         # the same, tuned for this CPU (-march=native); make -B undoes it
make benchmark      # benchmark/benchmark.py; see benchmark/README.md
make profile        # perf profile of one read, into benchmark/profile/profile.txt
make dist           # the sdist and wheel pip would build, into dist/
make clean

scripts/check.sh    # every test and fuzzer, with gcc and clang; -h lists flags to pick some
scripts/ipb.sh      # CPU cycles and instructions per row and per byte
```

`make profile` builds with the usual flags plus debug symbols, so small helpers are inlined and count towards the function that calls them: use it to see where time goes, and the benchmark to see how fast it is. `make -C benchmark 5gb` writes a melt dump of any size. `python3 src/pow5.py > src/pow5.h` regenerates the Eisel–Lemire table.

## C API

`src/trajet.h`. Every read returns `TJ_OK` (0) or an error code, with `tj_strerror` for its message and, for a bad row, its line in `error_line`. A file can be read by several threads at once.

| function | does |
| --- | --- |
| `tj_open(path, &err)` | maps the file and indexes every frame |
| `tj_open_cached(path, index_path, &err)` | the same, reusing or saving the frame index at `index_path` |
| `tj_open_threads(path, index_path, threads, &err)` | the same, the index built on up to `threads` threads; `tj_open` and `tj_open_cached` use one |
| `tj_open_memory(data, size, more, &err)` | indexes a buffer in place, which must outlive the handle; with `more`, only whole lines, and a frame cut off at the end is truncated |
| `tj_indexed_end(file, &lines)` | bytes and lines up to the end of the last whole frame: where the next piece of a stream starts |
| `tj_close(file)` | unmaps and frees |
| `tj_nframes`, `tj_ntruncated` | complete frames, and truncated ones dropped at the end |
| `tj_frame_info(file, i, ...)` | timestep, atom count, box (lo, hi, tilt rows), triclinic flag |
| `tj_frame_columns(file, i, buf, cap)` | the column names after `ITEM: ATOMS` |
| `tj_read(file, i, cols, n_cols, sort, out, rows, &line)` | columns as float64, by id if `sort` |
| `tj_read_int(...)` | the same as exact int64 |
| `tj_read_ids(file, i, cols, n_cols, ids, n_ids, out, &line)` | only the atoms with these ascending ids |
| `tj_read_positions(file, i, cols, n_cols, flags, ids, n_ids, out, rows, &line)` | real positions, converted while parsing; `flags`: `TJ_SCALED`, `TJ_SHIFT` (subtract the box origin); `ids` NULL for every atom |
| `tj_read_run(file, first, step, count, cols, n_cols, flags, ids, rows, out)` | many frames in one call, for small ones; returns how many it read, stopping early at one that fails or whose atom count or columns differ from the first's, for the calls above to read or explain. `flags` as `tj_read_positions`, or -1 for the columns as they are |
| `tj_read_text(file, i, col, sort, out, width, rows, &longest, &line)` | one column as text, `width` bytes per row (a multiple of 8), NUL-padded; `TJ_EWIDTH` and the longest length when it does not fit |
| `tj_parse_f64(text, n, &value)` | parses one number the way atom values are parsed; 1 if it is one |
| `tj_simd(enable)` | SIMD scanner on (1) or off (0); -1 asks |
| `tj_error_line(file)` | the line of a malformed header found while indexing |

## Layout

    src/trajet.c          index pass and frame parser
    src/trajet.h          C API
    src/parse.h           float and integer parsers: SWAR digits, Clinger, Eisel–Lemire
    src/scan.h            row scanners: SIMD, and the scalar reference
    src/platform.h        file mapping and files, for POSIX and Windows
    src/pow5.h, pow5.py   128-bit powers of five for Eisel–Lemire, and their generator
    trajet/               the Python package: Universe, readers, data files, many files
    tests/                tests, dump generator, fuzzers; tests/lammps holds files LAMMPS wrote
    benchmark/            benchmark against MDAnalysis, ASE, OVITO and mdapy
    Porting/              moving from MDAnalysis, ASE, OVITO or a hand-written reader
    examples/             MSD, RDF and temperature from a dump
    scripts/              version bump, local checks, cycles per byte, CI on a branch, release, zig wheels
    conda/                conda recipe
    setup.py              builds the C core for pip

## Citing

If trajet helps your research, please cite it: see [CITATION.cff](https://github.com/farismuhammad17/trajet/blob/main/CITATION.cff), or GitHub's "Cite this repository".

---

*This project is licensed under the MIT license. See [LICENSE](https://github.com/farismuhammad17/trajet/blob/main/LICENSE) for more information.*
