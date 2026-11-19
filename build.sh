#!/bin/sh
# Unity build: each target is one call of the compiler (C++17, no dependencies).
#   ./build.sh [TARGET]   default bin/ectophys; the targets are the cases below
# A target newer than every source is not rebuilt (R asks for bin/ectophys before each use).
set -e
cd "$(dirname "$0")"
CXX=${CXX:-g++}
CC=${CC:-gcc}
FLAGS="-std=c++17 -Wall -Wextra -pthread" # -pthread: many runs at once
# MinGW has no sanitizers; its runtime is linked in statically so R and Julia can load the library
SANITIZE="-fsanitize=address,undefined"
EXE=
case "$(uname -s)" in
Darwin) LIBRARY=bin/libectophys.dylib ;;
MINGW* | MSYS* | CYGWIN*) LIBRARY=bin/libectophys.dll EXE=.exe SANITIZE= FLAGS="$FLAGS -static" ;;
*) LIBRARY=bin/libectophys.so ;;
esac

build() # target, then its flags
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
    # Only the release flags can match the program byte for byte: other flags may fold a function of
    # a constant at compile time, rounding it a digit apart from the system library at run time.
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
    # staged afresh each time so it is never behind the sources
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
    # R compiles only the files at the top of src/
    printf '/* the R interface of the model (src/apps/r_glue.c) */\n#include "ectophys/apps/r_glue.c"\n' \
        >"$stage/src/r_glue.c"
    printf '// the model as a C library (src/apps/ectophys.cpp)\n#include "ectophys/apps/ectophys.cpp"\n' \
        >"$stage/src/library.cpp"
    printf 'CXX_STD = CXX17\n' >"$stage/src/Makevars"
    (cd bin && R CMD build --no-build-vignettes --no-manual rpackage/ectophys)
    rm -rf bin/rpackage
    ls bin/ectophys_*.tar.gz
    ;;
fit) build bin/vapour_pressure_fit -O3 -DNDEBUG -Wno-unused-function tools/vapour_pressure_fit.cpp ;; # it uses one function of its module
repetition) build bin/repetition_test -O3 -DNDEBUG -Wno-unused-function tools/repetition_test.cpp ;; # and a few of base/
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
