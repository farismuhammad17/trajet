#!/usr/bin/env bash
# Copyright (c) 2026 Faris Muhammad
# SPDX-License-Identifier: MIT

# What a change must pass before it is pushed: the tests and the fuzzers, with gcc and with
# clang, which build the SIMD code differently. Stops at the first failure. Uses .venv's
# Python when there is one.
#
#     scripts/check.sh              # everything, both compilers
#     scripts/check.sh -t           # tests only (-q does the same)
#     scripts/check.sh -f           # both fuzzers only
#     scripts/check.sh -s           # fuzz_scan only: the SIMD row scanner against the scalar one
#     scripts/check.sh -p           # fuzz_parse only: the number parser against strtod, strtoll
#     scripts/check.sh -c clang     # one compiler
#     scripts/check.sh -n 100000    # that many random cases in each fuzzer
#     scripts/check.sh -r           # random cases only, not the dumps in benchmark/data
#
# They combine: scripts/check.sh -tp -c gcc -r runs the tests and fuzz_parse with gcc.

set -euo pipefail
cd "$(dirname "$0")/.."

fail() {
    echo "$1" >&2
    exit 1
}

tests=0
scan=0
parse=0
compilers="gcc clang"
scan_count=2000000
parse_count=10000000
dumps=1
while getopts "tqfspc:n:rh" opt; do
    case $opt in
        t|q) tests=1 ;;
        f) scan=1; parse=1 ;;
        s) scan=1 ;;
        p) parse=1 ;;
        c) compilers=$OPTARG ;;
        n) scan_count=$OPTARG; parse_count=$OPTARG ;;
        r) dumps=0 ;;
        h) sed -n '5,18p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) exit 1 ;;
    esac
done
shift $((OPTIND - 1))
[ $# -eq 0 ] || fail "takes flags only, not $1; see scripts/check.sh -h"
[[ $scan_count =~ ^[1-9][0-9]*$ ]] || fail "-n takes a number of cases, not $scan_count"

# None picked: all of them
if [ $((tests + scan + parse)) = 0 ]; then
    tests=1
    scan=1
    parse=1
fi
for cc in $compilers; do
    command -v "$cc" > /dev/null || fail "no compiler $cc; -c picks another"
done

python=python3
[ -x .venv/bin/python ] && python=.venv/bin/python

files=()
if [ "$dumps" = 1 ]; then
    shopt -s nullglob
    files=(benchmark/data/*.lammpstrj)
fi

# Leave the default build behind, also after a failure
[ "$tests" = 0 ] || trap 'make -B > /dev/null' EXIT

for cc in $compilers; do
    if [ "$tests" = 1 ]; then
        echo "== tests, $cc"
        make -B CC="$cc"
        "$python" tests/run_tests.py
    fi
    if [ "$scan" = 1 ]; then
        echo "== fuzz_scan, $cc"
        make -B CC="$cc" tests/fuzz_scan
        tests/fuzz_scan "$scan_count"
    fi
    if [ "$parse" = 1 ]; then
        echo "== fuzz_parse, $cc"
        make -B CC="$cc" tests/fuzz_parse
        tests/fuzz_parse "$parse_count" ${files[@]+"${files[@]}"}
    fi
done
echo "all passed"
