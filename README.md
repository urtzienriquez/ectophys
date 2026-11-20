# ectophys

The water and energy model of Tracy (1976, Ecological Monographs 46:293-326) for a
terrestrial amphibian, as a standalone C++17 program. Where Tracy gives no formulation,
another source's is used, credited in the code and the model description: the air
properties of Tracy et al. (2016), the metabolism of Andrews and Pough (1985, as cited in
NicheMapR), and the respiration, skin humidity from body water potential and eyes of
NicheMapR's ectotherm model (Kearney and Porter 2017, 2020). Other body shapes,
convection, internal conduction and water relations can be selected, so the same
program simulates frogs, newts and lizards; the body can also have the nodes of Tracy
(1982, Biology of the Reptilia 12:275-321), a shell with its own heat capacity and the
limbs, with blood flow that differs while the body warms and cools
(`thermal_layers`, `appendages`), and at the water surface a skin in the air and a
submerged skin at their own temperatures (`skin_regions`). The threshold
behaviour rules are NicheMapR's thermoregulation.

```r
library(NicheMapR)
devtools::load_all("ectophys/r")         # compiles the model the first time
micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365,
                      runmoist = 1, runshade = 1, minshade = 0, maxshade = 90)
site <- model_environment(microclimate = micro)                             # the environment
newt <- model_parameters(preset = "newt", standard_mass_g = 8, shade_percent = 50)   # the animal
settings <- model_settings(on_lethal_dehydration = "rehydrate")             # the run
out <- run_model(site, newt, settings)
plot(out$time_s / 86400, out$temperature_core_C, type = "l")
```

`run_model()` returns a data frame with one row per hour: the temperatures of the body, its
mass, hydration and water potential, every flux of heat and water, and with behaviour where the
animal was; `attr(out, "info")` says how the run ended. The water of a pond comes from aquaclim
(`model_environment(microclimate = micro, run_aqua(...))`). The same model runs from the command line,
`bin/ectophys PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV`.

## Documentation

- [docs/reference.md](docs/reference.md): how to run the model from R and from the command line:
  the animal, the run and the environment, behaviour, drinking, the energy budget and life
  cycles, and what a run returns.
- [docs/values.md](docs/values.md): every value of a run, with its default and description (also
  `model_values()` in R and `bin/ectophys --defaults`).
- [docs/processes.md](docs/processes.md): the decisions where Tracy's paper is incomplete or
  inconsistent, and the references; the equations, as printed and as evaluated, are in the
  comments of the code.
- [docs/code.md](docs/code.md): how the code is organised, how to add to it, how fast it is and
  how it is tested.
- [docs/style.md](docs/style.md): how the code is written, and why.
- In the paper's folder, `paper/docs/model_description.pdf` (the model in full) and
  `paper/docs/ectophys_codebase.pdf` (a guide to every function).

## Installation

The model is plain C++17 with no dependencies.

- R package: R, a C and C++ compiler, and devtools. The package is the folder `r/`, loaded in
  development mode, `devtools::load_all("ectophys/r")`: it is read from its folder every time
  (no install), and every function has its help page (`?run_model`; written from the comments
  of `r/R/ectophys.R` by `roxygen2::roxygenise("ectophys/r")`). It compiles the model the first
  time it is loaded (10-30 s), caches it in `.r_cache/`, and compiles again only when a file in
  `src/` changes. `source("ectophys/r/R/ectophys.R")` also works, without the help pages.
  To install it as a self-contained package instead (no ectophys folder needed, e.g. for
  collaborators), `./build.sh rpackage` makes `bin/ectophys_<version>.tar.gz`, with the
  model's sources and the presets inside, and
  `devtools::install_local("bin/ectophys_0.1.0.tar.gz")` installs it (R compiles the model
  then); after the C++ or R code changes, build and install it again.
  NicheMapR provides the microclimates; aquaclim (`~/Documents/GitHub/aquaclim`) the water of
  ponds.
- Command-line program: `./build.sh` (any C++17 compiler; `CXX=clang++ ./build.sh` for
  another) puts it in `bin/ectophys`; `./build.sh profiler`, `debug`, `fit` and `clean` build the
  other programs or remove them.
- Julia package: the folder `julia/`, added once in development mode, `] dev ectophys/julia`,
  then `using Ectophys`. It gives the functions of R (`model_parameters()`, `model_settings()`,
  `model_environment()`, `run_model()`, `body_geometry()`, `model_values()`), each with its help
  (`?run_model`), with DataFrames; it compiles the model the first time, into `.julia_cache/`,
  and again only when a file in `src/` changes. Runs from a table; a microclimate is given as
  its values by name (no NicheMapR conversion in Julia).
- Other languages: `./build.sh library` makes `bin/libectophys.so` (`.dylib` on macOS, `.dll` on Windows), the model as a C library
  (`src/apps/ectophys.h`), which Julia calls with `ccall` (`tests/library_test.jl` uses it
  directly), Python with `ctypes`, and C or C++ directly.

## Tests

`Rscript tests/run_tests.R` reruns 133 regression cases and compares them with their reference
outputs to a relative tolerance of 1e-12, with identical solver counts; the environments are in
`tests/data/`, so it needs neither NicheMapR nor aquaclim. `Rscript tests/speed.R` times a set of
year-long runs: a year of hourly input takes 0.1-0.4 s. `./build.sh library_test` tests the C
library with the sanitizers and compares its run with the command line's; `julia
tests/library_test.jl` does the same from Julia. `./build.sh stress && bin/stress_test` runs decades-long and parallel
runs and reports their time and peak memory.
