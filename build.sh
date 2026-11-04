#!/bin/sh
# Builds the command-line program (plain C++17, no dependencies). It is one translation unit:
# src/apps/main.cpp includes src/ectophys.cpp, which includes every module (a unity build), so
# each build is one call of the compiler. The R interface (src/apps/r_interface.cpp) does the
# same, compiled by R itself.
#   ./build.sh              bin/ectophys
#   ./build.sh profiler     bin/ectophys_profile, which reports where the time goes (src/core/profiler.h)
#   ./build.sh debug        bin/ectophys_debug: unoptimised, with the asserts and the address and
#                           undefined-behaviour sanitizers, which also see inside the arenas
#                           (src/core/arena.h); the other builds compile the asserts out
#   ./build.sh fit          bin/vapour_pressure_fit, which makes and checks the polynomial fit of
#                           saturation_vapour_pressure() (tools/vapour_pressure_fit.cpp)
#   ./build.sh clean        removes them
# A program newer than every source is not built again (as R asks for bin/ectophys before
# each use).
set -e
cd "$(dirname "$0")"
CXX=${CXX:-g++}
FLAGS="-std=c++17 -Wall -Wextra"

build() # target, then the flags of its build
{
    target=$1
    shift
    if [ -f "$target" ] && [ -z "$(find src tools -newer "$target" -type f | head -1)" ]; then
        return
    fi
    mkdir -p bin
    echo "$CXX $FLAGS $* -o $target"
    $CXX $FLAGS "$@" -o "$target"
}

case "${1:-release}" in
release) build bin/ectophys -O3 -DNDEBUG src/apps/main.cpp ;;
profiler) build bin/ectophys_profile -O3 -DNDEBUG -DECTOPHYS_PROFILER=1 src/apps/main.cpp ;;
debug) build bin/ectophys_debug -O0 -g -fsanitize=address,undefined src/apps/main.cpp ;;
fit) build bin/vapour_pressure_fit -O3 -DNDEBUG -Wno-unused-function tools/vapour_pressure_fit.cpp ;; # it uses one function of the module
clean) rm -f bin/ectophys bin/ectophys_profile bin/ectophys_debug bin/vapour_pressure_fit; rm -rf .rcpp_cache ;;
*)
    echo "usage: ./build.sh [release | profiler | debug | fit | clean]" >&2
    exit 1
    ;;
esac
