# Benchmark

`benchmark.py` reads every atom position of every frame of LAMMPS dumps of several sizes with trajet and with other readers, checks they all got the same numbers, and plots the time and peak memory each one needed.

| library | how it reads |
| --- | --- |
| trajet | `Universe(path, cache_index=False).trajectory.timeseries()`, on every core |
| trajet, 1 thread | the same, `threads=1` |
| MDAnalysis | `Universe(path, format="LAMMPSDUMP")`, one `trajectory.timeseries(order="fac")` call |
| ASE | `ase.io.iread(path, format="lammps-dump-text")`, positions of each `Atoms` |
| OVITO | `import_file(path)`, positions of each computed frame |
| mdapy | `mdapy.io.read_trajectory(path, format="lammps-dump")`, positions of each `System` |

Install all required libraries with (pip skips libraries already installed by default):

```
pip install "trajet[benchmark]"       # or, from a clone: pip install -e ".[benchmark]"
```

## Run

    make 10mb                 # the dumps first, see below
    python3 benchmark.py      # every data/melt_NAME.lammpstrj there is

    python3 benchmark.py --sizes 10mb 5gb     # only data/melt_10mb.lammpstrj and data/melt_5gb.lammpstrj
    python3 benchmark.py --libraries trajet mdanalysis --timeout 600 --rounds 3
    python3 benchmark.py --cold               # read from disk instead of the page cache
    python3 benchmark.py --fresh              # forget earlier results
    python3 benchmark.py --no-save            # print the results, write nothing
    python3 benchmark.py --plot-only

Any dump in `data/` named `melt_NAME.lammpstrj` can be run, and is called NAME in the table and on the plot; `--sizes` takes those names. Without `--sizes`, only the ones in `DEFAULT_SIZES` at the top of `benchmark.py` run (10mb, 50mb, 100mb, 500mb and 1gb, those that are made), so a big one-off dump can sit in `data/` without joining every run; `--sizes all` runs every dump there.

Results go to `results/`: `benchmark.json` (raw numbers), `benchmark.md` (the same as a table) and three plots against file size: `time.png` (read time), `throughput.png` (MB/s) and `memory.png` (peak memory). Each run adds to the results already there: a library and size measured again replaces its old numbers, the rest stay, so sizes can be run one at a time and still end up on one plot. Each can have its own `--rounds`; the table's runs column says how many it had. Results are only combined when they were measured the same way (same CPU, core count and cache mode); otherwise, or with `--fresh`, the new run replaces them. `--no-save` only prints the table, leaving `results/` and the README alone.

The plot is log-log: time against file size, with every dump as a named tick. A library whose time grows in proportion to the file is a straight line, and the vertical gap between two lines is how many times faster one is, the same at every size.

## What is measured

- **Time** of the read alone: the median of `--rounds` runs (default 5), with the fastest and slowest kept in the table and drawn as bars on the plot. This is the ranked number.
- **Import time**, measured separately in every run, as a median: what each library's own imports add on top of numpy. This includes modules a reader would otherwise load lazily during its first read (ASE loads its LAMMPS reader on first use), so that cost is never charged to the read.
- **Import + read**: the median of the two together, what a script actually waits for.
- **First run**: the untimed warm-up run, import + read. For information only: it is the first time that library's files load in a while, and it changes from run to run.
- **Cores used**: CPU time of every thread of the process over the read, divided by its time.
- **Peak memory** of that process (resident set), and how much of it the imports alone took.
- **Agreement**: every library's positions, sorted by atom id, against the first library's (trajet by default), as the largest absolute difference. MDAnalysis stores positions as float32, so expect differences around 1e-6 from it; float64 readers should match exactly.
- **Versions** of every library, and the CPU, system and Python, are written with the results.

A run past `--timeout` (default 30 min) is stopped, listed under the plot instead of drawn, and not run again.

## Fairness

Every library gets the same conditions, and trajet gets nothing the others do not:

- **A fresh Python process for every single run**, started with the same environment (`TRAJET_NUM_THREADS` is removed, so "every core" means every core), except that "trajet, 1 thread" (`TRAJET_NUM_THREADS=1`) and mdapy (`MDAPY_NUM_THREADS=1`, `POLARS_MAX_THREADS=1`) are held to one thread.
- **The same file state before every run**: read once into the page cache, or with `--cold` dropped from it, so each run reads from disk.
- **A quiet process when the clock starts.** Importing numpy starts one OpenBLAS thread per core that spins for a moment. A library that imports quickly (trajet) would start its read while those threads still burn CPU, and a slow import would hide it, so every run waits until no background thread uses the CPU before starting the clock.
- **One warm-up round** of every library (`--warmup`), not counted in the median, so the CPU clock is up to speed for everyone; the first round ran 30-50% slower for every library without it. Its time is still shown, as "first run".
- **Imports timed apart from the read**, so a library that is slow to load is not charged for it in the read time, and a library that is quick to load still gets credit for it in "import" and "import + read".
- **Rotating order**: each round runs every library once, and the order shifts by one each round, so no library always runs first on a cool CPU or right after a heavy one.
- **The median, not the best run**, so one lucky run does not count.
- **No cached work**: trajet's saved frame index is off (`cache_index=False`), so it indexes the file every run, as the others do.
- **The fastest standard way to get positions** from each library: for MDAnalysis its own `timeseries`, which measured the same as its frame loop.
- **One core for every library but trajet.** MDAnalysis, ASE and OVITO read on one core by default, and mdapy is held to one, so "trajet, 1 thread" is the like-for-like comparison with all of them, and "trajet" shows what every core adds.
- **The same result** from everyone: every position of every frame, sorted by atom id. The conversion to float64 for the agreement check is done after the clock stops.

## The dumps

`make` generates them with LAMMPS into `data/`, which is not in the repository. Any size works, as a number and kb, mb, gb or tb:

    make 10mb      # ~15 s
    make 50mb      # ~15 s
    make 100mb     # ~1 min
    make 500mb     # ~3 min
    make 1gb       # ~5 min
    make           # those five

    make 1mb
    make 5gb
    make 250mb 2.5gb

    python3 sizes.py 5gb --describe     # what `make 5gb` will build, and roughly how long it takes

Point `LMP` at your LAMMPS binary if it is not called `lmp`: `make 1gb LMP=lmp_serial`. LAMMPS comes from any of:

    conda install -c conda-forge lammps
    sudo apt install lammps
    pip install lammps mpich     # then: export LD_LIBRARY_PATH=$VIRTUAL_ENV/lib

## How the dumps are made

`in.melt` is the Lennard-Jones melt from the LAMMPS `examples/melt` folder: an fcc crystal at reduced density 0.8442, given velocities for T = 3.0 so it melts, run under NVE with a 2.5 sigma cutoff in LJ units. The only changes are that the size, frame count and dump interval are variables, and the dump is a custom one:

    dump 1 all custom ${every} ${file} id type x y z ix iy iz vx vy vz

so the files carry wrapped positions, image flags and velocities. Sizes differ only in the box and the number of frames. The original three keep the settings they were made with:

| file | fcc cells | atoms | frames | steps between frames |
| --- | --- | --- | --- | --- |
| `melt_10mb.lammpstrj` | 10³ | 4,000 | 40 | 100 |
| `melt_100mb.lammpstrj` | 20³ | 32,000 | 50 | 50 |
| `melt_1gb.lammpstrj` | 40³ | 256,000 | 62 | 20 |

For any other size, `sizes.py` picks the box so that about 50 frames, 20 steps apart, fill the size, then the frame count that lands on it. It knows how many bytes an atom row takes (about 64, a byte more for every digit of the atom ids, fitted to the three above), so files come out within a few percent of their name: `make 1mb` writes 256 atoms in 62 frames, 1.02 MB; `make 5gb` writes 1,492,992 atoms in 51 frames.

Each run also writes its LAMMPS log next to the dump. Every run uses the same velocity seed, so the files are reproducible.
