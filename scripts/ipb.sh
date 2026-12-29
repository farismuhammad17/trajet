#!/usr/bin/env bash
# Copyright (c) 2026 Faris Muhammad
# SPDX-License-Identifier: MIT

# CPU cycles and instructions per row and per byte of reading a dump, on one thread: trajet's,
# or those of the benchmark's other libraries. Unlike MB/s these hardly depend on the clock
# speed, so they compare versions of the code, or libraries, on one kind of CPU. Imports are
# left out. Writes nothing; needs Linux's perf.
#
# --arch counts for other kinds of CPU too, on this one: zig builds the C core for each, and QEMU
# runs it, logging what it runs. Instructions only, as cycles need the real CPU, and of a
# few frames from the middle of the dump, as it is slow. They are those of clang's code for
# Linux, without Python, so compare them with each other and not with the counts of perf.
#
#     scripts/ipb.sh                                 # trajet, benchmark/data/melt_100mb.lammpstrj
#     scripts/ipb.sh run.lammpstrj                   # another dump, not a compressed one
#     scripts/ipb.sh --libraries trajet mdapy        # these, as benchmark.py names them, or all
#     scripts/ipb.sh -n 9                            # median of 9 runs instead of 5
#     scripts/ipb.sh --arch x86 arm                  # under QEMU, for these, or all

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
arches=()
while [ $# -gt 0 ]; do
    case $1 in
        -h|--help)
            sed -n '5,19p' "$0" | sed 's/^# \{0,1\}//'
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
        --arch)
            shift
            while [ $# -gt 0 ] && [[ " x86 arm all " == *" $1 "* ]]; do
                if [ "$1" = all ]; then arches=(x86 arm); else arches+=("$1"); fi
                shift
            done
            [ ${#arches[@]} -gt 0 ] || fail "--arch takes any of: x86 arm all" ;;
        -*)
            fail "no option $1; see scripts/ipb.sh -h" ;;
        *)
            [ -f "$1" ] || fail "$1 is not a dump here, nor a library after --libraries"
            [ -z "$dump" ] || fail "one dump at a time, not $dump and $1"
            dump=$1
            shift ;;
    esac
done
[ ${#arches[@]} = 0 ] || [ ${#libraries[@]} = 0 ] || fail "--arch is for trajet only"
[ ${#libraries[@]} -gt 0 ] || libraries=(trajet)

dump=${dump:-$root/benchmark/data/melt_100mb.lammpstrj}
[ -f "$dump" ] || fail "no dump at $dump; make -C benchmark 100mb writes the default one"
dump=$(realpath "$dump")
cd "$root"

# Instructions per row and per byte on each of $arches
emulate() {
    local tmp arch cpu out rows bytes none all
    "$python" -c "import ziglang" 2> /dev/null || fail "needs ziglang: pip install ziglang"
    for arch in "${arches[@]}"; do
        cpu=${arch/#x86/x86_64}
        command -v "qemu-${cpu/#arm/aarch64}" > /dev/null \
            || fail "needs QEMU: apt install qemu-user"
    done
    tmp=$(mktemp -d)
    trap "rm -rf '$tmp'" EXIT

    # Whole frames from the middle on, 20000 rows or more: the first is often a perfect lattice
    "$python" - "$dump" "$tmp/dump" <<'PY' || exit 1
import mmap, sys
MARK = b"ITEM: TIMESTEP"
with open(sys.argv[1], "rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as data:
    start = data.rfind(MARK, 0, len(data) // 2)
    if start < 0:
        sys.exit("no frame in the first half of the dump, or it is compressed")
    end, rows = start, 0
    while rows < 20000 and end < len(data):
        after = data.find(MARK, end + 1)
        after = len(data) if after < 0 else after
        rows += data[end:after].count(b"\n") - 9
        end = after
    with open(sys.argv[2], "wb") as out:
        out.write(data[start:end])
PY

    # What timeseries does: opens and indexes the dump, then reads every position by id
    cat > "$tmp/read.c" <<'C'
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "trajet.h"

static int fail(const char* why) {
    fprintf(stderr, "%s\n", why);
    return 1;
}

// read DUMP TIMES; prints the rows of one read
int main(int argc, char** argv) {
    static const char* const names[][3] = {
        {"x", "y", "z"}, {"xs", "ys", "zs"}, {"xu", "yu", "zu"}, {"xsu", "ysu", "zsu"}
    };
    int64_t rows = 0;
    for (int k = 0; argc == 3 && k < atoi(argv[2]); k++) {
        int err, triclinic;
        int64_t timestep, atoms;
        double box[9];
        char text[4096];
        tj_file* file = tj_open_threads(argv[1], NULL, 1, &err);
        if (!file) return fail(tj_strerror(err));
        int64_t frames = tj_nframes(file);
        if (frames < 1) return fail("no whole frame in the dump");
        err = tj_frame_info(file, 0, &timestep, &atoms, box, &triclinic);
        if (err) return fail(tj_strerror(err));
        int64_t length = tj_frame_columns(file, 0, text, sizeof(text) - 1);
        if (length < 0 || length >= (int64_t) sizeof(text)) return fail("too many columns");
        text[length] = 0;

        int32_t cols[4][3], found[4] = {0}, at = 0;
        for (char* name = strtok(text, " \t\r\n"); name; name = strtok(NULL, " \t\r\n"), at++)
            for (int i = 0; i < 12; i++)
                if (!strcmp(name, names[i / 3][i % 3])) {
                    cols[i / 3][i % 3] = at;
                    found[i / 3]++;
                }
        int which = 0;
        while (which < 4 && found[which] != 3) which++;
        if (which == 4) return fail("no positions in the dump");

        double* out = malloc((size_t) (frames * atoms) * 3 * sizeof(double));
        if (!out) return fail("no memory");
        int flags = TJ_SHIFT | (which % 2 ? TJ_SCALED : 0);
        if (tj_read_run(file, 0, 1, frames, cols[which], 3, flags, NULL, atoms, out) != frames)
            return fail("a bad frame, or frames that differ in atoms or columns");
        rows = frames * atoms;
        free(out);
        tj_close(file);
    }
    printf("%lld\n", (long long) rows);
    return 0;
}
C

    bytes=$(stat -c %s "$tmp/dump")
    for arch in "${arches[@]}"; do
        cpu=${arch/#x86/x86_64}
        cpu=${cpu/#arm/aarch64}
        # The flags of the Makefile
        out=$("$python" -m ziglang cc -target "$cpu-linux-musl" -static -O3 -std=c11 \
              -ffp-contract=off -pthread -Isrc -o "$tmp/$cpu" "$tmp/read.c" src/trajet.c 2>&1) \
            || fail "$out"
        rows=$("qemu-$cpu" "$tmp/$cpu" "$tmp/dump" 1) || exit 1
        # Without a read, those of starting
        none=$(traced "qemu-$cpu" "$tmp/$cpu" "$tmp/dump" 0)
        all=$(traced "qemu-$cpu" "$tmp/$cpu" "$tmp/dump" 1)

        [ "$arch" != "${arches[0]}" ] || awk -v name="$(basename "$dump")" -v rows="$rows" \
            -v bytes="$bytes" 'BEGIN {
                printf "%s: %d rows of %.1f bytes from its middle, 1 thread, QEMU\n\n",
                       name, rows, bytes / rows
                printf "%-12s %21s\n%-12s %10s %10s\n", "", "instructions", "CPU", "per row",
                       "per byte"}'
        awk -v cpu="$cpu" -v count=$((all - none)) -v rows="$rows" -v bytes="$bytes" \
            'BEGIN {printf "%-12s %10.1f %10.2f\n", cpu, count / rows, count / bytes}'
    done
}

# Instructions of a program under QEMU. Its log has each block of them once, a line starting with
# ---- for each instruction, and a Trace line with the block's address each time it runs
traced() {
    "$1" -d op,exec,nochain "${@:2}" 2>&1 > /dev/null | awk '
        /^OP:/ {block = ""}
        /^ *---- / {if (block == "") {block = $2; size[block] = 0} size[block]++}
        /^Trace / {split($4, part, "/"); if (!(part[2] in size)) exit bad = 1
                   total += size[part[2]]}
        END {if (bad || !total) exit 1; printf "%.0f\n", total}' || fail "can't read QEMU's log"
}

if [ ${#arches[@]} -gt 0 ]; then
    emulate
    exit
fi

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
# core has a line for each, such as armv8_pmuv3_1/cycles/u instead of cycles:u. They add up
# only unscaled: perf scales each up to the whole run, as if it had not moved between them
count() {
    local out
    out=$(perf stat --no-scale -x, -e cycles:u,instructions:u,task-clock -- \
          "$python" -c "$read_dump" "$1" "$2" "$dump" 2>&1 > /dev/null) || fail "$out"
    awk -F, '/[,\/]cycles/ {c += $1} /[,\/]instructions/ {i += $1} /,task-clock/ {t += $1}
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
