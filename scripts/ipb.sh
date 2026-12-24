#!/usr/bin/env bash
# Copyright (c) 2026 Faris Muhammad
# SPDX-License-Identifier: MIT

# CPU cycles and instructions per row and per byte of reading a dump, on one thread: trajet's,
# or those of the benchmark's other libraries. Unlike MB/s these hardly depend on the clock
# speed, so they compare versions of the code, or libraries, on one kind of CPU. Imports are
# left out. Writes nothing; needs Linux's perf.
#
#     scripts/ipb.sh                                 # trajet, benchmark/data/melt_100mb.lammpstrj
#     scripts/ipb.sh run.lammpstrj                   # another dump, not a compressed one
#     scripts/ipb.sh --libraries trajet mdapy        # these, as benchmark.py names them, or all
#     scripts/ipb.sh -n 9                            # median of 9 runs instead of 5

set -euo pipefail

fail() {
    echo "$1" >&2
    exit 1
}

root=$(cd "$(dirname "$0")/.." && pwd)
python=python3
[ -x "$root/.venv/bin/python" ] && python=$root/.venv/bin/python

# The benchmark's readers, each its library's fastest usual way to every position
names() {
    PYTHONPATH=$root/benchmark "$python" -c 'import benchmark; print(*benchmark.LIBRARIES)'
}

runs=5
dump=""
libraries=()
while [ $# -gt 0 ]; do
    case $1 in
        -h|--help)
            sed -n '5,13p' "$0" | sed 's/^# \{0,1\}//'
            exit 0 ;;
        -n)
            runs=${2:-}
            [[ $runs =~ ^[1-9][0-9]*$ ]] || fail "-n takes a number of runs"
            shift 2 ;;
        --libraries)
            shift
            known=$(names)
            while [ $# -gt 0 ] && [[ " $known all " == *" $1 "* ]]; do
                if [ "$1" = all ]; then
                    # trajet is on one thread here anyway
                    read -ra libraries <<< "${known/ trajet-1/}"
                else
                    libraries+=("$1")
                fi
                shift
            done
            [ ${#libraries[@]} -gt 0 ] || fail "--libraries takes any of: $known all" ;;
        -*)
            fail "no option $1; see scripts/ipb.sh -h" ;;
        *)
            [ -f "$1" ] || fail "$1 is not a dump here, nor a library after --libraries"
            [ -z "$dump" ] || fail "one dump at a time, not $dump and $1"
            dump=$1
            shift ;;
    esac
done
[ ${#libraries[@]} -gt 0 ] || libraries=(trajet)

dump=${dump:-$root/benchmark/data/melt_100mb.lammpstrj}
[ -f "$dump" ] || fail "no dump at $dump; make -C benchmark 100mb writes the default one"
dump=$(realpath "$dump")
cd "$root"

command -v perf > /dev/null || fail "needs perf (linux-tools)"
make -s > /dev/null

# Imports library $1, reads the dump $2 times, and prints the rows of one read
read_dump='
import importlib, sys
from pathlib import Path
import benchmark
library, times, dump = sys.argv[1], int(sys.argv[2]), Path(sys.argv[3])
try:
    for name in benchmark.IMPORTS[library]:
        importlib.import_module(name)
except ImportError as e:
    sys.exit(f"{library} is not installed: {e}")
shape = (0, 0)
for _ in range(times):
    shape = benchmark.LIBRARIES[library][0](dump).shape
print(shape[0] * shape[1])
'

export PYTHONPATH=$root/benchmark PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
export TRAJET_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MDAPY_NUM_THREADS=1 POLARS_MAX_THREADS=1

# Cycles, instructions and milliseconds of $2 reads with library $1. A CPU with two kinds of
# core has a line for each, which add up
count() {
    local out
    out=$(perf stat -x, -e cycles:u,instructions:u,task-clock -- \
          "$python" -c "$read_dump" "$1" "$2" "$dump" 2>&1 > /dev/null) || fail "$out"
    awk -F, '/,cycles/ {c += $1} /,instructions/ {i += $1} /,task-clock/ {t += $1}
             END {printf "%.0f %.0f %.3f\n", c, i, t}' <<< "$out"
}

"$python" -c 'import sys; from trajet.compressed import compression
sys.exit(compression(sys.argv[1]) is not None)' "$dump" \
    || fail "a compressed dump would measure its decompression"
rows=$("$python" -c "$read_dump" trajet 1 "$dump") || exit 1
bytes=$(stat -c %s "$dump")
[ "$rows" -gt 0 ] || fail "no whole frame in $dump"

awk -v name="$(basename "$dump")" -v rows="$rows" -v bytes="$bytes" -v runs="$runs" 'BEGIN {
    printf "%s: %d rows of %.1f bytes, 1 thread, median of %d runs\n\n",
           name, rows, bytes / rows, runs
    printf "%-12s %21s %21s %7s\n", "", "cycles", "instructions", "cycles"
    printf "%-12s %10s %10s %10s %10s %7s %6s %7s\n",
           "library", "per row", "per byte", "per row", "per byte", "ratio", "GHz", "MB/s"}'

first=""
for library in "${libraries[@]}"; do
    # Enough reads that what differs from run to run stays small; the others are slower
    enough=100000000
    [[ $library == trajet* ]] && enough=500000000
    times=$((enough / bytes + 1))
    [ "$times" -le 5000 ] || times=5000

    line=$(for _ in $(seq "$runs"); do
        none=$(count "$library" 0)
        all=$(count "$library" "$times")
        echo "$none $all"
    done | awk -v n="$times" '{print ($4 - $1) / n, ($5 - $2) / n, ($6 - $3) / n}' |
        sort -g | awk '{line[NR] = $0} END {print line[int((NR + 1) / 2)]}')

    first=${first:-${line%% *}}
    awk -v library="$library" -v rows="$rows" -v bytes="$bytes" -v first="$first" '{
        if ($1 <= 0 || $2 <= 0) {
            print "perf gave no counts: this CPU or virtual machine hides them" > "/dev/stderr"
            exit 1
        }
        printf "%-12s %10.1f %10.2f %10.1f %10.2f %6.1fx %6.2f %7.0f\n", library,
               $1 / rows, $1 / bytes, $2 / rows, $2 / bytes, $1 / first,
               $1 / $3 / 1e6, bytes / $3 / 1e3}' <<< "$line"
done
