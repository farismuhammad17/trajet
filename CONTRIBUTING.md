# Contributing to trajet

Bug reports, faster ideas and pull requests are all welcome. trajet has one rule above speed: **every fast path gives exactly the same result as the slow path, bit for bit, or falls back to it.** A change that is faster but changes a single parsed value, even in the last bit, will not be merged.

## Setting up

```bash
git clone https://github.com/farismuhammad17/trajet
cd trajet
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
make
```

`make` builds the portable library (SSE2 on x86-64, NEON on arm64); `make native` builds it for your own CPU, and `make -B` goes back. On Windows, build with clang: MSVC can't compile the vector extensions.

## Testing

```bash
scripts/check.sh        # everything, with gcc and with clang
scripts/check.sh -t     # tests only; -f for the fuzzers, -h for more
```

It stops at the first failure.

- The tests run `tests/test_trajet.py` twice, with the SIMD row scanner and with the scalar one (`TRAJET_SIMD=0`). Both must give the same values, errors and error lines.
- The fuzzers check the SIMD scanner against the scalar one (`fuzz_scan`) and the number parser against `strtod` and `strtoll` (`fuzz_parse`), on random input and every token of the dumps in `benchmark/data/`. They must end with 0 mismatches. Both gcc and clang matter: they compile the SIMD code differently.

A new fast path needs three things: a slow reference it is checked against, cases in the fuzzers that reach it, and tests that pass with both scanners.

To run CI on a branch you've pushed, without a release, use `scripts/wheels.sh`: it starts the wheels workflow (every wheel, the sdist and the fuzzers), waits for it, and with `-d dist/ci` downloads the wheels; `-h` lists the options, and on a fork Actions must be enabled first. It is the way to build and test the Windows wheels without Windows: clang on Linux or in WSL builds for Linux, and only a Windows build shows what Windows gets.

## Benchmarking

```bash
cd benchmark
make 10mb
python3 benchmark.py --sizes 10mb --no-save
```

`--no-save` prints the results and writes nothing. Please don't commit `benchmark/results/`: the published numbers all come from one machine, so they stay comparable. Put your numbers in the pull request instead. How the benchmark is kept fair is in [benchmark/README.md](benchmark/README.md).

## Pull requests

A pull request must:

- pass CI: wheels built and tested on Linux, macOS and Windows, and the fuzzers on x86-64 and arm64 with gcc and clang;
- pass `scripts/check.sh` locally, with no new compiler warnings (`-Wall -Wextra`);
- add tests for what it changes;
- for a speed change, show the before and after from `benchmark.py --no-save`.

Code follows the style already there: [Farix](https://github.com/farismuhammad17/Farix) for C, [Detrace](https://github.com/farismuhammad17/Detrace) for Python, at most 100 characters a line, and short comments only where the code can't say it. In Markdown, each paragraph and list item is one line.

Don't start a commit message with "v": on `main`, that is what makes a release.

## AI tools

You may use AI tools, but say so. If a code assistant or chat model wrote or substantially shaped part of a change, write in the pull request which parts and how you checked them. You are responsible for every line you submit: you should understand it, have tested it, and be able to explain it in review. Pull requests or issues generated wholesale and not reviewed by a person will be closed.

## License

Contributions are released under the [MIT license](LICENSE), like the rest of trajet.
