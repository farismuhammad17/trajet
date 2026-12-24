# Copyright (c) 2026 Faris Muhammad
# SPDX-License-Identifier: MIT

"""
Times every library reading every position of the melt dumps, checks they agree, and plots
it. Each run is a fresh process with the file in the same cache state; order rotates between
rounds and the median counts. See README.md, "Fairness".

    python3 benchmark.py
    python3 benchmark.py --sizes 10mb 100mb --timeout 600
    python3 benchmark.py --sizes all    # every dump in data/, not only DEFAULT_SIZES
    python3 benchmark.py --libraries trajet mdanalysis --rounds 3
    python3 benchmark.py --no-save      # print the results, write nothing
    python3 benchmark.py --cold         # evict the file from the page cache before each run
    python3 benchmark.py --fresh        # forget earlier results
    python3 benchmark.py --plot-only    # redraw from results/benchmark.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import platform
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

try:
    import resource
except ImportError:
    resource = None
    import psutil

import numpy as np

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "data"
RESULTS_DIR = HERE / "results"
README = HERE.parent / "README.md"
README_START = "<!-- benchmark:start -->"
README_END = "<!-- benchmark:end -->"

# Run when --sizes is not given; other dumps in data/ run only when named
DEFAULT_SIZES = ["10mb", "50mb", "100mb", "500mb", "1gb"]
REPO_ROOT = HERE.parent

# This checkout when it is built, else the installed package
if any((REPO_ROOT / "trajet").glob("_trajet.*")):
    sys.path.insert(0, str(REPO_ROOT))

def find_sizes() -> dict[str, Path]:
    "data/melt_NAME.lammpstrj by NAME, smallest first"
    dumps = sorted(DATA_DIR.glob("melt_*.lammpstrj"), key=lambda path: path.stat().st_size)
    return {path.stem.removeprefix("melt_"): path for path in dumps}

def read_trajet(path: Path, threads: int | None = None) -> np.ndarray:
    "One timeseries call on every core; no saved index, so every run indexes like the others"
    import trajet
    return trajet.Universe(path, cache_index=False).trajectory.timeseries(threads=threads)

def read_trajet_one_thread(path: Path) -> np.ndarray:
    return read_trajet(path, threads=1)

def read_mdanalysis(path: Path) -> np.ndarray:
    import MDAnalysis as mda
    u = mda.Universe(str(path), format="LAMMPSDUMP")
    order = np.argsort(u.atoms.ids)
    return u.trajectory.timeseries(order="fac")[:, order]

def read_ase(path: Path) -> np.ndarray:
    from ase.io import iread
    return np.stack([atoms.get_positions() for atoms in iread(str(path), index=":",
                                                              format="lammps-dump-text")])

def read_ovito(path: Path) -> np.ndarray:
    from ovito.io import import_file
    pipeline = import_file(str(path))
    frames = []
    for frame in range(pipeline.source.num_frames):
        data = pipeline.compute(frame)
        order = np.argsort(np.asarray(data.particles.identifiers))
        frames.append(np.asarray(data.particles.positions)[order])

    return np.stack(frames)

def read_mdapy(path: Path) -> np.ndarray:
    import mdapy
    frames = []
    for system in mdapy.io.read_trajectory(str(path), format="lammps-dump"):
        frames.append(system["positions"][np.argsort(system["id"])])

    return np.stack(frames)

# name: (reader, module needed, label)
LIBRARIES = {
    'trajet':         (read_trajet,             "trajet",     "trajet"),
    'trajet-1':       (read_trajet_one_thread,  "trajet",     "trajet, 1 thread"),
    'mdanalysis':     (read_mdanalysis,         "MDAnalysis", "MDAnalysis"),
    'ase':            (read_ase,                "ase",        "ASE"),
    'ovito':          (read_ovito,              "ovito",      "OVITO"),
    'mdapy':          (read_mdapy,              "mdapy",      "mdapy"),
}

# Imported before the clock starts, lazy imports too (ASE loads its reader on first use)
IMPORTS = {
    'trajet':         ["trajet"],
    'trajet-1':       ["trajet"],
    'mdanalysis':     ["MDAnalysis"],
    'ase':            ["ase.io", "ase.io.lammpsrun"],
    'ovito':          ["ovito.io"],
    'mdapy':          ["mdapy", "numpy.ma"],
}

STYLES = {
    'trajet':         {'color': "#257de0", 'linestyle': "-",  'marker': "o"},
    'trajet-1':       {'color': "#257de0", 'linestyle': "--", 'marker': "o"},
    'mdanalysis':     {'color': "#f47230", 'linestyle': "-",  'marker': "s"},
    'ase':            {'color': "#00b894", 'linestyle': "-",  'marker': "^"},
    'ovito':          {'color': "#f2a600", 'linestyle': "-",  'marker': "D"},
    'mdapy':          {'color': "#8e6bd8", 'linestyle': "-",  'marker': "v"},
}

# Every library but trajet on one core, like "trajet, 1 thread"; read when mdapy and polars load
ENVIRONMENT = {
    'trajet-1':       {'TRAJET_NUM_THREADS': "1"},      # The index pass too, not only timeseries
    'mdapy':          {'MDAPY_NUM_THREADS': "1", 'POLARS_MAX_THREADS': "1"},
}

def thread_ticks() -> int | None:
    "CPU ticks of every thread but the main one; None off Linux"
    tasks = Path("/proc/self/task")
    if not tasks.is_dir():
        return None

    total = 0
    for task in tasks.iterdir():
        if int(task.name) == os.getpid():
            continue
        try:
            fields = (task / "stat").read_text().rsplit(")", 1)[1].split()
        except OSError:
            continue  # thread ended
        total += int(fields[11]) + int(fields[12])

    return total

def settle(timeout: float = 10.0) -> None:
    "Waits for numpy's OpenBLAS threads to stop spinning, so every clock starts on a quiet process"
    last = thread_ticks()
    if last is None:
        time.sleep(1.0)
        return

    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        time.sleep(0.25)
        now = thread_ticks()
        if now == last:
            return
        last = now

def resident_mb(field: str = "VmRSS") -> float:
    "VmRSS (now) or VmHWM (peak) of this process in MB; 0 off Linux"
    status = Path("/proc/self/status")
    if not status.exists():
        return 0.0

    for line in status.read_text().splitlines():
        if line.startswith(field + ":"):
            return int(line.split()[1]) * 1024 / 1e6
    return 0.0

def cpu_and_peak() -> tuple[float, float]:
    "CPU seconds so far and peak memory in MB"
    if resource is None:
        process = psutil.Process()
        times = process.cpu_times()
        return times.user + times.system, process.memory_info().peak_wset / 1e6

    usage = resource.getrusage(resource.RUSAGE_SELF)
    # Not ru_maxrss on Linux: a new process can inherit its parent's. It is bytes on macOS
    peak = usage.ru_maxrss / 1e6 if sys.platform == "darwin" else resident_mb("VmHWM")
    return usage.ru_utime + usage.ru_stime, peak

def worker(library: str, dump: Path, out: Path | None) -> None:
    "Runs one library on one dump in this process and prints its timings as JSON, last line"
    reader = LIBRARIES[library][0]

    start = time.perf_counter()
    for name in IMPORTS[library]:
        importlib.import_module(name)
    import_seconds = time.perf_counter() - start

    module = importlib.import_module(LIBRARIES[library][1])
    version = getattr(module, "__version__", None) or getattr(module, "version_string", None) \
              or ".".join(map(str, getattr(module, "version", ()))) or "unknown"

    settle()
    import_mb = resident_mb()

    cpu_before, _ = cpu_and_peak()
    start = time.perf_counter()
    positions = reader(dump)
    seconds = time.perf_counter() - start
    cpu_after, peak_mb = cpu_and_peak()

    cpu_seconds = cpu_after - cpu_before

    if out is not None:
        np.save(out, np.asarray(positions, dtype=np.float64))
    print(json.dumps({'seconds': seconds, 'import_seconds': import_seconds,
                      'cpu_seconds': cpu_seconds, 'peak_mb': peak_mb, 'import_mb': import_mb,
                      'version': str(version)}))

def warm_cache(dump: Path) -> None:
    with open(dump, "rb") as f:
        while f.read(1 << 24):
            pass

def evict_cache(dump: Path) -> None:
    with open(dump, "rb") as f:
        os.fsync(f.fileno())
        os.posix_fadvise(f.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)

def run_one(library: str, dump: Path, out: Path | None, timeout: float) -> dict:
    "worker() in a fresh process, without TRAJET_NUM_THREADS"
    command = [sys.executable, __file__, "--worker", library, str(dump), str(out or "-")]
    env = {key: value for key, value in os.environ.items() if key != "TRAJET_NUM_THREADS"}
    env.update(ENVIRONMENT.get(library, {}))

    try:
        proc = subprocess.run(command, capture_output=True, text=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        return {'status': "timeout"}

    if proc.returncode != 0:
        last = proc.stderr.strip().splitlines()[-1:] or ["no output"]
        return {'status': "error", 'error': last[0]}

    return {'status': "ok", **json.loads(proc.stdout.strip().splitlines()[-1])}

def max_difference(reference: Path, other: Path) -> float:
    "Compared frame by frame, so neither array is in memory twice"
    a = np.load(reference, mmap_mode="r")
    b = np.load(other, mmap_mode="r")
    if a.shape != b.shape:
        return float("inf")

    return max((float(np.max(np.abs(a[k] - b[k]))) for k in range(len(a))), default=0.0)

def summarize(result: dict, runs: list[dict], first: dict | None) -> dict:
    "Medians of the runs, the middle run's cores and memory, and the spread"
    ok = sorted((run for run in runs if run['status'] == "ok"), key=lambda r: r['seconds'])
    if not ok:
        return {**result, **runs[0]}

    middle = ok[(len(ok) - 1) // 2]
    seconds = [run['seconds'] for run in ok]
    summary = {**result, **middle, 'seconds': statistics.median(seconds), 'min_seconds': seconds[0],
               'max_seconds': seconds[-1], 'all_seconds': seconds, 'failed_runs': len(runs) - len(ok),
               'import_seconds': statistics.median(run['import_seconds'] for run in ok),
               'total_seconds': statistics.median(run['import_seconds'] + run['seconds'] for run in ok)}

    if first is not None and first['status'] == "ok":
        summary['first_seconds'] = first['import_seconds'] + first['seconds']
    return summary

def run_benchmark(sizes: dict[str, Path], libraries: list[str], timeout: float, rounds: int,
                  cold: bool, warmup: int) -> list[dict]:
    """
    Every library on every size, the order rotated each round; the first round also
    checks positions against the first library's.
    """

    prepare = evict_cache if cold else warm_cache
    results = []

    with tempfile.TemporaryDirectory() as tmp:
        for size, dump in sizes.items():
            file_mb = dump.stat().st_size / 1e6
            print(f"\n{dump.name}: {file_mb:.1f} MB, {warmup} warm-up + {rounds} rounds, "
                  f"{'cold' if cold else 'warm'} cache")

            installed = []
            for library in libraries:
                if importlib.util.find_spec(LIBRARIES[library][1]) is None:
                    results.append({'library': library, 'size': size, 'file_mb': file_mb,
                                    'status': "missing"})
                    print(f"  {library:<12} not installed")
                else:
                    installed.append(library)

            base = {library: {'library': library, 'size': size, 'file_mb': file_mb}
                    for library in installed}
            runs = {library: [] for library in installed}
            first = {library: None for library in installed}
            reference = None

            for round_ in range(-warmup, rounds):
                shift = round_ % max(len(installed), 1)
                for library in installed[shift:] + installed[:shift]:
                    # A library that ran out of time once is not given the time again
                    if any(run['status'] == "timeout" for run in runs[library]):
                        continue

                    out = Path(tmp) / f"{library}_{size}.npy" if round_ == 0 else None
                    prepare(dump)
                    run = run_one(library, dump, out, timeout)
                    if round_ < 0:
                        print(f"  warm-up      {library:<12} {describe_first(run)}")
                        if first[library] is None:
                            first[library] = run
                        if run['status'] == "timeout":
                            runs[library].append(run)
                        continue
                    runs[library].append(run)

                    if out is not None and run['status'] == "ok":
                        if reference is None:
                            reference = out.with_name(f"reference_{size}.npy")
                            out.rename(reference)
                            base[library]['max_diff'] = 0.0
                        else:
                            base[library]['max_diff'] = max_difference(reference, out)
                            out.unlink()

                    print(f"  round {round_ + 1}/{rounds}  {library:<12} "
                          f"{describe({**base[library], **run})}")

            for library in installed:
                result = summarize(base[library], runs[library], first[library])
                results.append(result)
                print(f"  median       {library:<12} {describe(result)}")

            if reference is not None:
                reference.unlink()

    return results

def describe_first(run: dict) -> str:
    if run['status'] != "ok":
        return run['status']
    return f"import {run['import_seconds']:.3f} s + read {run['seconds']:.3f} s"

def describe(result: dict) -> str:
    if result['status'] != "ok":
        return result['status'] + (f": {result['error']}" if result.get('error') else "")

    cores = result['cpu_seconds'] / result['seconds'] if 'cpu_seconds' in result else float("nan")
    diff = f"{result['max_diff']:.2e}" if 'max_diff' in result else "-"
    return f"{result['seconds']:9.3f} s  import {result.get('import_seconds', 0):6.3f} s  " \
           f"{result['file_mb'] / result['seconds']:8.1f} MB/s  " \
           f"cores {cores:4.1f}  peak {result['peak_mb']:8.0f} MB  max |diff| {diff}"

def merge(saved: list[dict], results: list[dict]) -> list[dict]:
    "A library and size measured again replace the old result"
    new = {(r['library'], r['size']) for r in results}
    kept = [r for r in saved if (r['library'], r['size']) not in new and r['library'] in LIBRARIES]
    order = list(LIBRARIES)
    return sorted(kept + results, key=lambda r: (r['file_mb'], order.index(r['library'])))

def machine() -> dict:
    cpu = platform.processor() or platform.machine()
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        names = [line.split(":", 1)[1].strip() for line in cpuinfo.read_text().splitlines()
                 if line.startswith("model name")]
        cpu = names[0] if names else cpu

    return {'cpu': cpu, 'cores': os.cpu_count(), 'system': platform.platform(),
            'python': platform.python_version()}

def update_readme(table: Path, readme: Path) -> None:
    "Copies the table into the README between the markers"
    if not readme.exists():
        return
    text = readme.read_text(encoding="utf-8")
    start, end = text.find(README_START), text.find(README_END)
    if start < 0 or end < start:
        return

    body = table.read_text(encoding="utf-8").strip()
    readme.write_text(text[:start + len(README_START)] + "\n\n" + body + "\n\n" + text[end:],
                        encoding="utf-8")

def table(results: list[dict], meta: dict) -> str:
    lines = []
    if meta:
        lines += [f"{meta.get('cpu')}, {meta.get('cores')} cores, {meta.get('system')}, "
                  f"Python {meta.get('python')}. {meta.get('warmup', 0)} untimed warm-up round, "
                  f"then {meta.get('rounds', meta.get('repeat'))} timed runs each in rotating order, "
                  f"{meta.get('cache')} page cache, median shown.", ""]
    lines += [
        "| library | version | file | read, median s (min-max) | MB/s | import (s) | "
        "import + read (s) | first run (s) | cores used | peak memory (MB) | "
        "of which imports (MB) | max abs diff vs first library |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in results:
        label = LIBRARIES[r['library']][2]
        if r['status'] != "ok":
            lines.append(f"| {label} | | {r['size']} | {r['status']} | | | | | | | | |")
            continue
        cores = f"{r['cpu_seconds'] / r['seconds']:.1f}" if 'cpu_seconds' in r else "n/a"
        spread = f" ({r['min_seconds']:.3f}-{r['max_seconds']:.3f})" if 'min_seconds' in r else ""
        imports = f"{r['import_mb']:.0f}" if r.get('import_mb') else "n/a"
        diff = f"{r['max_diff']:.2e}" if 'max_diff' in r else "n/a"
        timed = [f"{r[key]:.3f}" if key in r else "n/a"
                 for key in ("import_seconds", "total_seconds", "first_seconds")]
        lines.append(f"| {label} | {r.get('version', '')} | {r['size']} | "
                     f"{r['seconds']:.3f}{spread} | {r['file_mb'] / r['seconds']:.1f} | "
                     f"{' | '.join(timed)} | {cores} | {r['peak_mb']:.0f} | {imports} | {diff} |")

    lines += ["", "read: the read alone, ranked and plotted. import: the library's own imports on "
              "top of numpy, median. import + read: what a script waits for, median. first run: "
              "the untimed warm-up run, import + read, the first time the library's files load "
              "after the previous size or library; for information, it changes from run to run."]
    return "\n".join(lines) + "\n"

# Each plot: its title, and a result's median with its fastest-to-slowest range
PLOTS = {
    'time': ("Time to read every position (s, log scale), median of runs; lower is better",
             lambda r: (r['seconds'], r.get('min_seconds', r['seconds']),
                        r.get('max_seconds', r['seconds']))),
    'throughput': ("Read speed (MB/s, log scale), median of runs; higher is better",
                   lambda r: (r['file_mb'] / r['seconds'],
                              r['file_mb'] / r.get('max_seconds', r['seconds']),
                              r['file_mb'] / r.get('min_seconds', r['seconds']))),
    'memory': ("Peak memory of the reading process (MB, log scale); lower is better",
               lambda r: (r['peak_mb'], r['peak_mb'], r['peak_mb'])),
}

def plot(results: list[dict], path: Path, kind: str = "time") -> None:
    "One PLOTS measure against file size, both log, with the fastest-to-slowest range"
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter, NullLocator

    plain = FuncFormatter(lambda value, _: f"{value:g}")

    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)

    drawn = []
    ticks = {}
    for library in LIBRARIES:
        ok = sorted((r for r in results if r['library'] == library and r['status'] == "ok"),
                    key=lambda r: r['file_mb'])
        if not ok:
            continue

        sizes = [r['file_mb'] for r in ok]
        values = [PLOTS[kind][1](r) for r in ok]
        middle = [value for value, _, _ in values]
        low = [value - lowest for value, lowest, _ in values]
        high = [highest - value for value, _, highest in values]
        drawn.extend(highest for _, _, highest in values)
        ticks.update((r['file_mb'], r['size']) for r in ok)
        ax.errorbar(sizes, middle, yerr=[low, high] if any(low + high) else None,
                    label=LIBRARIES[library][2], linewidth=1.5, markersize=7,
                    markeredgecolor="white", markeredgewidth=1.5, capsize=3,
                    ecolor=STYLES[library]['color'], **STYLES[library])

    ax.set_xscale("log")
    ax.set_yscale("log")
    if ticks:
        sizes = sorted(ticks)
        ax.xaxis.set_major_locator(FixedLocator(sizes))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: ticks.get(value, "")))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlim(sizes[0] / 1.6, sizes[-1] * 1.6)
    ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
    ax.yaxis.set_major_formatter(plain)
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_title(PLOTS[kind][0], loc="left", fontsize=11, color="#191919")
    ax.set_xlabel("Dump (log scale by file size)", color="#666666")
    ax.grid(True, which="major", color="#e6e6e6", linewidth=0.8)
    ax.tick_params(colors="#666666", which="both")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#cccccc")

    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncol=len(labels), frameon=False)

    missed = [f"{LIBRARIES[r['library']][2]} {r['size']}: {r['status']}"
              for r in results if r['status'] not in ("ok", "missing")]
    if missed:
        fig.text(0.01, -0.02, "Not drawn: " + "; ".join(missed), fontsize=8, color="#666666")

    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)

def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Benchmark trajet against other LAMMPS readers")
    parser.add_argument("--sizes", nargs="+",
        help="Dumps to run, by NAME of data/melt_NAME.lammpstrj, or all "
             "(default: DEFAULT_SIZES, those there).")
    parser.add_argument("--libraries", nargs="+", default=list(LIBRARIES), choices=list(LIBRARIES),
        help="Libraries to run; the first is the reference for the agreement check.")
    parser.add_argument("--timeout", type=float, default=1800,
        help="Seconds allowed per run before it is stopped (default: 1800).")
    parser.add_argument("--rounds", type=int, default=5,
        help="Runs per library and size, in rotating order; the median counts (default: 5).")
    parser.add_argument("--warmup", type=int, default=1,
        help="Untimed rounds of every library before the timed ones (default: 1).")
    parser.add_argument("--cold", action="store_true",
        help="Evict the dump from the page cache before each run (Linux), instead of warming it.")
    parser.add_argument("--fresh", action="store_true",
        help="Forget earlier results instead of adding this run to them.")
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--no-save", action="store_true",
        help="Print the results only: leave results/ and the README untouched.")
    output.add_argument("--plot-only", action="store_true",
        help="Redraw the plot and table from results/benchmark.json without running anything.")
    parser.add_argument("--worker", nargs=3, metavar=("LIBRARY", "DUMP", "OUT"),
        help=argparse.SUPPRESS)

    return parser.parse_args()

def main() -> None:
    args = get_args()

    if args.worker:
        library, dump, out = args.worker
        worker(library, Path(dump), None if out == "-" else Path(out))
        return

    results_path = RESULTS_DIR / "benchmark.json"

    saved_meta, saved = {}, []
    if results_path.exists():
        loaded = json.loads(results_path.read_text(encoding="utf-8"))
        saved_meta, saved = (loaded['meta'], loaded['results']) if isinstance(loaded, dict) \
                            else ({}, loaded)
    # MDAnalysis once had a per-frame loop as 'mdanalysis'; its timeseries run is the one kept
    if any(r['library'] == "mdanalysis-ts" for r in saved):
        saved = [{**r, 'library': "mdanalysis"} if r['library'] == "mdanalysis-ts" else r
                 for r in saved if r['library'] != "mdanalysis"]

    if args.plot_only:
        meta, results = saved_meta, saved
    else:
        if args.rounds < 1:
            raise SystemExit("--rounds must be at least 1")
        if args.cold and not hasattr(os, "posix_fadvise"):
            raise SystemExit("--cold needs posix_fadvise (Linux)")

        found = find_sizes()
        if args.sizes == ["all"]:
            names = list(found)
        elif args.sizes:
            names = args.sizes
        else:
            names = [name for name in found if name in DEFAULT_SIZES]
            skipped = [name for name in DEFAULT_SIZES if name not in found]
            if skipped:
                print(f"not made yet, skipped: {', '.join(skipped)}")
        unknown = [name for name in names if name not in found]
        if unknown:
            raise SystemExit(f"no data/melt_{unknown[0]}.lammpstrj; make it with `make {unknown[0]}`. "
                             f"Found: {', '.join(found) or 'none'}")
        if not names:
            raise SystemExit("no data/melt_*.lammpstrj yet; make one, e.g. `make 10mb`")

        meta = {**machine(), 'rounds': args.rounds, 'warmup': args.warmup,
                'cache': "cold" if args.cold else "warm"}
        results = run_benchmark({name: found[name] for name in names}, args.libraries,
                                args.timeout, args.rounds, args.cold, args.warmup)
        if args.no_save:
            print("\n" + table(results, meta))
            return

        # Only results measured the same way share a plot
        saved_meta.setdefault('rounds', saved_meta.get('repeat'))  # its name before --rounds
        same = all(saved_meta.get(key) == meta[key] for key in ("cpu", "cores", "cache", "rounds"))
        if saved and not args.fresh and same:
            results = merge(saved, results)
        elif saved and not args.fresh:
            print("\nearlier results were measured differently (machine, cache or rounds), "
                  "so they are replaced")

        RESULTS_DIR.mkdir(exist_ok=True)
        results_path.write_text(json.dumps({'meta': meta, 'results': results}, indent=2),
                                encoding="utf-8")

    (RESULTS_DIR / "benchmark.md").write_text(table(results, meta), encoding="utf-8")
    for kind in PLOTS:
        plot(results, RESULTS_DIR / f"{kind}.png", kind)
    update_readme(RESULTS_DIR / "benchmark.md", README)
    print(f"\nwrote {results_path}, benchmark.md, {', '.join(f'{kind}.png' for kind in PLOTS)} "
          f"in {RESULTS_DIR}, and the table into {README.name}")

if __name__ == "__main__":
    main()
