#!/bin/sh
# Every test, the same on a computer and in the continuous integration (Linux, macOS, Windows):
#   sh tests/run_all.sh
# Builds the program and the library, then runs the C library's test (with the sanitizers, but
# on Windows), the R tests and Julia's test of the library. Stops at the first that fails.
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
