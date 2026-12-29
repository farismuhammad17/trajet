> [!NOTE]
> These scripts were written with LLM assistance but reviewed by me. I acknowledge these aren't the best, but they are just handy developer tools to help speed up boring processes. They are not part of the library itself.

# scripts

Helpers for working on trajet and releasing it. Run them from anywhere in the repository; each prints its options with `-h`. `wheels.sh` and `release.sh` need the GitHub CLI, `gh`, logged in.

## version.sh

```bash
scripts/version.sh            # what each file says now
scripts/version.sh 1.2.0      # sets 1.2.0, released today
```

The version is written in three places, and this sets all of them: `__version__` in `trajet/__init__.py` (what `pyproject.toml`, the release and PyPI use), `version` and `date-released` in `CITATION.cff` (what Zenodo reads), and the first line of `CHANGELOG.txt`. A changelog with no version heading gets one added. Setting the same version again only moves the release date to today.

`conda/recipe.yaml` is left alone: conda-forge keeps its own copy of the recipe, and its bot follows PyPI.

## check.sh

```bash
scripts/check.sh              # everything, both compilers
scripts/check.sh -t           # tests only (-q does the same)
scripts/check.sh -f           # both fuzzers only
scripts/check.sh -s           # fuzz_scan only: the SIMD row scanner against the scalar one
scripts/check.sh -p           # fuzz_parse only: the number parser against strtod, strtoll
scripts/check.sh -c clang     # one compiler
scripts/check.sh -n 100000    # that many random cases in each fuzzer
scripts/check.sh -r           # random cases only, not the dumps in benchmark/data
```

What a change must pass before it is pushed: the tests (with the SIMD and the scalar scanner) and the fuzzers, once with gcc and once with clang, which build the SIMD code differently. Flags combine, so `scripts/check.sh -tp -c gcc -r` runs the tests and `fuzz_parse` with gcc. It stops at the first failure, uses `.venv`'s Python when there is one, and leaves the default build behind. CI fuzzes with it too.

Both compilers here build for Linux. clang in WSL is not a Windows build; only `wheels.sh` shows what Windows gets.

## ipb.sh

```bash
scripts/ipb.sh                               # trajet, benchmark/data/melt_100mb.lammpstrj
scripts/ipb.sh run.lammpstrj                 # another dump, not a compressed one
scripts/ipb.sh --libraries trajet mdapy      # these, as benchmark.py names them, or all
scripts/ipb.sh -n 9                          # median of 9 runs instead of 5
scripts/ipb.sh --arch x86 arm                # under QEMU, for these, or all
```

CPU cycles and instructions per row and per byte, reading every position on one thread with the readers of `benchmark/benchmark.py`. MB/s follow the clock, which moves with the power mode, the battery and the heat; these hardly do, so they are the numbers to compare two versions of the code, or two libraries, with. They do depend on the CPU, the compiler and the dump, so name those next to them. At a given clock, one core reads about GHz / (cycles per byte) GB/s. The ratio is each library's cycles over the first one's.

It counts with `perf stat`, so it needs Linux and `perf`, and it writes nothing. One run only imports the library, another also reads the dump, and the difference is what counts; opening the file is part of it. Only the program's own cycles are counted, not the system's. With frames of a few hundred atoms, Python's own work for each frame is most of what it shows.

With `--arch` it counts for other kinds of CPU on this one, and needs no `perf`: zig (from the `dev` extra) builds the C core for each, and QEMU (`sudo apt install qemu-user`) runs it on a few frames from the middle of the dump and logs what it ran. It counts instructions only, as cycles need the real CPU. The same code gives the same count every time, so `-n` does nothing here. The builds are clang's, for Linux, and Python is not in them, so compare these counts with each other and not with those of `perf`. QEMU can't run Windows or macOS programs this way.

## wheels.sh

```bash
scripts/wheels.sh                                       # the current branch, and wait for it
scripts/wheels.sh -b wip-1.2.0                          # another branch
scripts/wheels.sh -d dist/ci                            # then download every wheel into dist/ci
scripts/wheels.sh -d dist/ci -a wheels-windows-11-arm   # only that one
scripts/wheels.sh -n                                    # start it and return
```

Runs the wheels workflow on a pushed branch: every wheel built and tested on Linux, macOS and Windows (x64 and ARM64), the sdist, and the fuzzers on x86-64 and arm64. It never makes a release; only a push to `main` starting with "v" does. It builds what GitHub has, so it says when your branch differs from origin's or has uncommitted changes. It prints the run's link, then `passed` or `failed`.

To try a Windows wheel, download it straight into a Windows folder, such as `-d /mnt/c/Users/NAME/trajet-test` from WSL, and install it with pip in a Python of the same architecture (`python -VV` ends in `(ARM64)` or `(AMD64)`).

## make/

```bash
scripts/make/win-arm.sh                 # one wheel, into dist/
scripts/make/win-arm.sh -o dist/zig     # into another folder
scripts/make/all.sh                     # all eight
```

Builds wheels for other systems on your own machine, in seconds, with [zig](https://ziglang.org) as a cross-compiler: `pip install -e ".[dev]"` brings it in, as the `ziglang` package. One script per wheel CI makes:

| script | wheel |
|---|---|
| `linux-x86.sh`, `linux-arm.sh` | Linux with glibc 2.17 or later (manylinux2014), x86-64 and ARM64 |
| `musl-x86.sh`, `musl-arm.sh` | Alpine and other musl Linux (musllinux_1_2) |
| `win-x86.sh`, `win-arm.sh` | Windows x64 and ARM64 |
| `macos-x86.sh`, `macos-arm.sh` | macOS Intel (10.13 or later) and Apple silicon (11 or later) |

Each passes its zig target, `sys.platform` and wheel tag to `make/wheel.sh`, which builds with `python -m build` and `CC` set to zig. A wheel is only tested once it's installed and `tests/run_tests.py` passes on its own system, so for a release CI's wheels are still the ones that go out; these are for trying a build quickly, or on a system CI doesn't have.

Two differences from CI's wheels, with the same compiler underneath (clang): the Windows DLLs use the MinGW runtime headers against the system's UCRT, and the musl libraries name their C library `libc.so`, which musl's loader maps to itself.

## release.sh

```bash
scripts/release.sh wip-1.2.0
scripts/release.sh -f wip-1.2.0     # without the CI check
```

Puts a tested branch on `main` as one commit whose message is `CHANGELOG.txt`. That message starts with the version, such as `v1.2.0`, so pushing it makes the draft release. First it checks that:

- your working tree has no uncommitted changes;
- the branch is pushed, and the same here as on origin;
- the branch's last CI run passed, on exactly that commit (`-f` skips this);
- the changelog's first line is the version in `__version__`;
- that version isn't released yet.

It sets today as the release date and commits, but doesn't push. Then:

1. `git push`: CI builds everything again and makes the draft release with every wheel and the sdist.
2. On GitHub, open the draft, paste in `CHANGELOG.txt` if you like, and publish it. Publishing uploads to PyPI, and Zenodo archives it.
3. Delete the branch: `git branch -D BRANCH && git push origin --delete BRANCH`.
