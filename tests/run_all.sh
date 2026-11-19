#!/bin/sh
# Every test, locally and in CI (Linux, macOS, Windows); stops at the first failure:
#   sh tests/run_all.sh
set -e
cd "$(dirname "$0")/.."
section() { printf '\n== %s\n' "$1"; }

section "build"
./build.sh
./build.sh library

section "the C library (tests/library_test.c)"
./build.sh library_test

section "R (tests/run_tests.R)"
Rscript tests/run_tests.R

section "Julia (tests/library_test.jl)"
env -u LD_LIBRARY_PATH julia tests/library_test.jl # a system library path can shadow Julia's own

printf '\nall tests passed\n'
