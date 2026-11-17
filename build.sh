#!/bin/sh
# Builds the command-line program (plain C++17, no dependencies). It is one translation unit:
# src/apps/main.cpp includes src/model.cpp, which includes every module (a unity build), so
# each build is one call of the compiler. The C library (src/apps/ectophys.cpp, for R, Julia,
# Python, ...) is one too; R compiles its own, with its interface src/apps/r_glue.c.
#   ./build.sh              bin/ectophys
#   ./build.sh library      bin/libectophys.so (.dylib, .dll), the model as a C library (src/apps/ectophys.h)
#   ./build.sh profiler     bin/ectophys_profile, which reports where the time goes (src/base/profiler.h)
#   ./build.sh debug        bin/ectophys_debug: unoptimised, with the asserts and the address and
#                           undefined-behaviour sanitizers, which also see inside the arenas
#                           (src/base/arena.h); the other builds compile the asserts out
#   ./build.sh library_test bin/library_test, the test of the C library (tests/library_test.c):
#                           runs it built as the debug build, then built as bin/ectophys is,
#                           and compares that run with bin/ectophys's, byte for byte
#   ./build.sh rpackage     bin/ectophys_<version>.tar.gz, the R package (r/) made self-contained:
#                           the model's sources in its src/ (compiled when it is installed) and
#                           the presets in inst/presets; install it with
#                           devtools::install_local("bin/ectophys_<version>.tar.gz")
#   ./build.sh fit          bin/vapour_pressure_fit, which makes and checks the polynomial fit of
#                           saturation_vapour_pressure() (tools/vapour_pressure_fit.cpp)
#   ./build.sh repetition   bin/repetition_test, repetition tests of reading and parsing an input
#                           file (tools/repetition_test.cpp)
#   ./build.sh stress       bin/stress_test, long runs and many runs at once of bin/ectophys, with
#                           their time and peak memory (tools/stress_test.cpp)
#   ./build.sh clean        removes them
# A program newer than every source is not built again (as R asks for bin/ectophys before
# each use).
set -e
cd "$(dirname "$0")"
CXX=${CXX:-g++}
CC=${CC:-gcc}
FLAGS="-std=c++17 -Wall -Wextra -pthread" # -pthread: the threads of many runs at once
# the system's names (a library is .so, .dylib or .dll; a program .exe on Windows) and its sanitizers
# (MinGW has none; there the runtime is linked in, so R and Julia load the library without it)
SANITIZE="-fsanitize=address,undefined"
EXE=
case "$(uname -s)" in
Darwin) LIBRARY=bin/libectophys.dylib ;;
MINGW* | MSYS* | CYGWIN*) LIBRARY=bin/libectophys.dll EXE=.exe SANITIZE= FLAGS="$FLAGS -static" ;;
*) LIBRARY=bin/libectophys.so ;;
esac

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
release) build bin/ectophys$EXE -O3 -DNDEBUG src/apps/main.cpp ;;
library) build $LIBRARY -O3 -DNDEBUG -fPIC -shared -fvisibility=hidden src/apps/ectophys.cpp ;;
profiler) build bin/ectophys_profile$EXE -O3 -DNDEBUG -DECTOPHYS_PROFILER=1 src/apps/main.cpp ;;
debug) build bin/ectophys_debug$EXE -O0 -g $SANITIZE src/apps/main.cpp ;;
library_test)
    build bin/ectophys$EXE -O3 -DNDEBUG src/apps/main.cpp
    mkdir -p bin
    # twice: with the asserts and the sanitizers, for its checks; and with the program's own flags,
    # whose run must be the program's byte for byte (other flags may round a function of a constant
    # at compile time, and the system's library at run time, a digit apart)
    output=$(mktemp -d)
    for flags in "-O0 -g $SANITIZE" "-O3 -DNDEBUG"; do
        echo "$CXX $FLAGS $flags src/apps/ectophys.cpp + $CC tests/library_test.c -o bin/library_test$EXE"
        $CXX $FLAGS $flags -c src/apps/ectophys.cpp -o bin/library_test_ectophys.o
        $CC -std=c11 -Wall -Wextra $flags -c tests/library_test.c -o bin/library_test.o
        $CXX $FLAGS $flags bin/library_test.o bin/library_test_ectophys.o -o bin/library_test$EXE
        rm -f bin/library_test.o bin/library_test_ectophys.o
        bin/library_test$EXE tests/data/madison_year_open.csv "$output/library.csv"
    done
    bin/ectophys$EXE - tests/data/madison_year_open.csv "$output/program.csv" 2>/dev/null
    if cmp -s "$output/library.csv" "$output/program.csv"; then
        echo "library: its run is the command line's, byte for byte"
        rm -rf "$output"
    else
        echo "library: its run DIFFERS from the command line's (see $output); the first differences:" >&2
        diff "$output/library.csv" "$output/program.csv" | head -6 | cut -c1-300 >&2
        exit 1
    fi
    ;;
rpackage)
    # a copy of r/ with what the package needs to stand alone, put together in bin/rpackage/
    # (made again every time, so it is never behind the sources), then built as an R package
    stage=bin/rpackage/ectophys
    rm -rf bin/rpackage
    mkdir -p "$stage/src/ectophys" "$stage/inst"
    cp -r r/DESCRIPTION r/NAMESPACE r/R r/man "$stage/"
    (cd src && find . -type f \( -name '*.cpp' -o -name '*.h' -o -name '*.c' \) ! -path ./apps/main.cpp) |
        while read -r file; do
            mkdir -p "$stage/src/ectophys/$(dirname "$file")"
            cp "src/$file" "$stage/src/ectophys/$file"
        done
    cp -r presets "$stage/inst/presets"
    # R compiles the files at the top of src/: the R interface and the C library (the whole
    # model), each including its file of the copy
    printf '/* the R interface of the model (src/apps/r_glue.c) */\n#include "ectophys/apps/r_glue.c"\n' \
        >"$stage/src/r_glue.c"
    printf '// the model as a C library (src/apps/ectophys.cpp)\n#include "ectophys/apps/ectophys.cpp"\n' \
        >"$stage/src/library.cpp"
    printf 'CXX_STD = CXX17\n' >"$stage/src/Makevars"
    (cd bin && R CMD build --no-build-vignettes --no-manual rpackage/ectophys)
    rm -rf bin/rpackage
    ls bin/ectophys_*.tar.gz
    ;;
fit) build bin/vapour_pressure_fit -O3 -DNDEBUG -Wno-unused-function tools/vapour_pressure_fit.cpp ;; # it uses one function of the module
repetition) build bin/repetition_test -O3 -DNDEBUG -Wno-unused-function tools/repetition_test.cpp ;; # some functions of base/
stress) build bin/stress_test -O3 -DNDEBUG -Wno-unused-function tools/stress_test.cpp ;;
clean)
    rm -f bin/ectophys$EXE $LIBRARY bin/library_test$EXE bin/ectophys_profile$EXE bin/ectophys_debug$EXE \
        bin/vapour_pressure_fit bin/repetition_test bin/stress_test bin/ectophys_*.tar.gz
    rm -rf .r_cache .julia_cache
    ;;
*)
    echo "usage: ./build.sh [release | library | profiler | debug | library_test | rpackage | fit | repetition | stress | clean]" >&2
    exit 1
    ;;
esac
