# ectophys

The water and energy model of Tracy (1976, Ecological Monographs 46:293-326) for a
terrestrial amphibian, as a standalone C++17 program. Where Tracy gives no
formulation, the NicheMapR one is used (air properties, metabolism, respiration,
free convection in still air, skin humidity from body water potential, soil
hydraulics). The body shape, convection, internal conduction and water relations can
be switched to NicheMapR's, so the same program simulates frogs, newts (lizard shape,
frog skin) and lizards.

## Quick start (from R)

    library(NicheMapR)
    source("ectophys/R/tracy_model.R")          # compiles once, then loads from cache
    micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365,
                          runmoist = 1, runshade = 1, minshade = 0, maxshade = 90)
    out <- run_model(micro, animal = "newt", shade = 50, standard_mass_g = 8,
                     on_lethal_dehydration = "rehydrate")
    plot(out$time_s / 86400, out$core_temperature_C, type = "l")

The model runs inside R (compiled with `Rcpp::sourceCpp`; needs the Rcpp package and a
C++ compiler) and returns a data frame directly, with no files written. The first
`source()` compiles the C++ code (about 10-30 s); the result is cached in
`.rcpp_cache/` and rebuilt only when a file in `src/` changes. No `setwd()` is needed.

- `run_model(x, animal, shade, mode, ...)`: `x` is a NicheMapR `micro` output or an
  environment data frame. The result has one row per hour (`doy`, `hour`, temperatures,
  body mass, hydration, water potential, every heat flux in W and water flux in g/min,
  cumulative totals); `attr(out, "info")` says how the run ended and
  `attr(out, "parameters")` holds the parameters used.
- `shade` is any percent between the micro run's `minshade` and `maxshade`: each day the
  microclimate is interpolated between the minimum- and maximum-shade outputs, and
  solar radiation is multiplied by (1 - shade/100).
- The site's soil hydraulic properties are taken from `micro` unless given.
- `microhabitat` places the animal: `"surface"` (default), or a retreat (burrow) at a soil
  node, `"retreat_open_10cm"` under open ground or `"retreat_shade_10cm"` under shaded
  ground (any depth of `micro$DEP`): air and substrate at the soil temperature of the node,
  the humidity of the soil air, still air, the thermal radiation of the soil, no sun.
- `environment_from_micro(micro, shade, microhabitat = ...)` does the conversion on its
  own, for inspection or for building modified environments.
- `water_conserving_posture = TRUE` reduces the exposed skin to
  `water_conserving_exposed_fraction` of normal (and the contact area by
  `water_conserving_contact_fraction`); both are 1 (no change) until set.
- Without behaviour an amphibian in the open dies of dehydration within hours on a
  sunny day; `on_lethal_dehydration = "rehydrate"` resets it to full hydration and
  counts the event, so a whole year can be simulated.

## Parameters

Any parameter can be given to `run_model()` by name; parameters not given take their
defaults:

    model_parameter_table()                 # every parameter: group, default, description
    newt <- model_parameters("newt", standard_mass_g = 8, skin_vapour_resistance_s_m = 20)
    out  <- run_model(micro, shade = 0, parameters = newt)

`model_parameters(preset, ...)` starts from the built-in defaults (Tracy's 60 g leopard
frog), applies the preset, then the values given; unknown names and wrong types are
errors. Presets (`preset_parameters()` in `R/tracy_model.R`):

| preset | animal |
|---|---|
| `frog` | Tracy's leopard frog (the built-in defaults) |
| `newt` | lizard-shaped body, NicheMapR heat transfer, frog skin and water relations |
| `lizard` | the NicheMapR ectotherm defaults (40 g lizard) |

The defaults and descriptions come from the C++ code itself, so R and C++ always agree.

## Behaviour

With `thermoregulation = TRUE` and/or `hydroregulation = TRUE` (and a NicheMapR `micro`
output, from which the microhabitats are built), the animal chooses every hour where to be:
its posture, the shade at the surface (any value between the micro run's minimum and
maximum shade), or a retreat at one of `retreat_depths_cm` (under open or shaded ground,
`retreat_ground`).

    lizard <- run_model(micro, animal = "lizard", thermoregulation = TRUE,
                        thermoregulation_precision = 1, on_lethal_dehydration = "rehydrate")
    table(lizard$microhabitat); mean(lizard$active)

- It keeps its body temperature within `T_pref - (1 - p)(T_pref - VT_min)` to
  `T_pref + (1 - p)(VT_max - T_pref)`, with `p = thermoregulation_precision` (1: as close
  to `preferred_temperature_C` as possible; 0: it moves only at the voluntary limits), and
  its hydration above `voluntary_minimum_hydration` (once below it, until back at
  `resume_hydration`). `regulation_priority` says which need comes first when not both
  can be met.
- Options are tried in order: the `microhabitat` and `shade` it returns to, staying, a
  posture, the shade that just brings its temperature to the edge of the range, the
  retreats from the shallowest to the deepest (re-chosen every hour). The first that is
  predicted to meet both targets at the end of the hour is taken; otherwise the one that
  misses least.
- Each option is predicted from one evaluation of the model: the core balance is
  linearised with the model's time constant, and the water balance taken at the mean
  temperature of the hour. A year takes about 1.6-2.2 times as long as without behaviour.
- Outputs add `microhabitat`, `shade_percent`, `retreat_depth_cm`, `sun_orientation`,
  `water_conserving_posture` and `active`; `attr(out, "info")` adds the hours at the
  surface, in retreats and active.
- `explain_behaviour(micro, animal, doy, hour, core_temperature_C, hydration_level, ...)`
  lists the options considered at one hour, their predictions and the choice.
- The voluntary and preferred temperatures and hydration limits are NicheMapR's lizard
  defaults (24, 34, 30 C; 0.85): they must be set for amphibians.
- `active_by_day`, `active_at_twilight`, `active_at_night` (default all TRUE) restrict when the
  animal can be at the surface (NicheMapR's `diurn`, `crepus`, `nocturn`); any combination can
  be set. With the nichemapr rules an animal active only at twilight is, as in NicheMapR,
  allowed at the surface at every hour.
- `retreat_depths_cm = numeric(0)`: no retreats (NicheMapR `burrow = 0`); the animal stays at
  the surface and regulates by posture and shade only.
- `behaviour_rules = "nichemapr"` uses NicheMapR's thermoregulation instead (from its
  ECTOTHERM.f, THERMO.f and SELDEP.f), on the steady state of each option: emergence only
  from a burrow above `emergence_minimum_temperature_C` (T_RB_min), basking down to
  `basking_minimum_temperature_C` (T_B_min) normal to the sun and pressed against warmer
  ground, shade in steps of `shade_step_percent`, NicheMapR's night rules, and the burrow
  depth from the soil temperature between `critical_minimum_temperature_C` and
  CT_max - (CT_max - VT_max) / 2.
- `mode = "steady_state"` with a microclimate solves a steady state every hour at the place
  chosen, as NicheMapR's ectotherm model (`transient = 0`); with the nichemapr rules it puts
  the default NicheMapR lizard in the same kind of place as NicheMapR in all but 3 of 8760
  hours, with body temperatures within 0.13 C (RMSE). `mode = "transient"` integrates in
  time and adds the thermal inertia.
- Transient output rows are recorded at the end of each hour, before the decision for the
  next: the place in a row is that of the hour that ends. Steady-state rows give the place
  of their own hour.
- `frog_silhouette = "nichemapr"` gives the tracy_frog shape NicheMapR's shape-4 silhouettes
  (Eq. 11 at 0 deg normal to the sun, at 90 deg parallel, their mean on average), so that it
  can change its orientation.

## Command-line program

    make            # creates bin/ectophys (no dependencies)
    bin/ectophys - ENVIRONMENT_CSV OUTPUT_CSV [key=value ...]
    bin/ectophys --defaults

- The first argument is `-` (built-in defaults) or a `key = value` file; every
  parameter can be given as `key=value`.
- `mode` selects the calculation: `transient` (core temperature and body water through
  time), `steady_state`, `core_from_surface` (Tracy's Table 3 check), `geometry`.
- ENVIRONMENT_CSV columns are documented in `src/io/environment.h` (SI units).
- OUTPUT_CSV gets the same columns as `run_model()`; `OUTPUT_CSV.info` records the
  parameters used and whether the animal reached lethal dehydration.

## Tests

    Rscript tests/run_tests.R

runs 75 reference cases (every preset and mode, every value of every option, a retreat,
the water-conserving posture and behaviour, transient and at steady state; the
environments are stored in `tests/data/`, so NicheMapR is not needed). It compares them
with `tests/reference/` to a relative tolerance of 1e-12, checks the parameter table, and
reports the run time of year-long runs. `tests/make_reference.R` rewrites the references;
run it only when a change of results is intended.

## Source layout

The code is organised by topic, one folder per kind of process. Each file holds every
formulation of its topic (for example all body shapes in `body/geometry.cpp`, both
convection formulations in `physics/convection.cpp`). `physics/` has one file per
exchange of heat or water between the animal and its surroundings; `physiology/` holds
the properties of the animal itself.

| file | contents |
|---|---|
| `src/core/options.*` | the formulation options (shape, convection, ...) as enums, resolved once from the text parameters |
| `src/core/frog_model.*` | the model state: core balance Eq. 7, water budget Eq. 1, fluxes, steady-state solvers |
| `src/core/simulation.*` | the run modes (transient, steady state, core from surface, geometry), results in memory |
| `src/body/geometry.*` | body shapes: Tracy's frog (Eqs. 8-13) and the NicheMapR shapes; areas, lengths, silhouettes; postures |
| `src/behaviour/behaviour.*` | the hourly choice of place and posture (thermoregulation, hydroregulation) |
| `src/microhabitats/microhabitats.*` | the environment of the surface at any shade and of retreats at soil nodes, from the NicheMapR microclimate |
| `src/physics/radiation.*` | absorbed radiation Eq. 5, sky radiation |
| `src/physics/conduction.*` | core to surface and substrate to core: Tracy's hemispheres (Eqs. 6, 7) and NicheMapR uniform heat generation |
| `src/physics/convection.*` | convection Eqs. 14-15 (Tracy) and NicheMapR CONV.f, free convection |
| `src/physics/evaporation.*` | skin and eye evaporation Eq. 3, skin humidity, skin vapour below 0 C |
| `src/physics/soil_water_uptake.*` | soil water uptake Eq. 2 / Appendix I, soil hydraulics, contact radius |
| `src/physics/surface_balance.*` | surface energy balance Eq. 6: puts the terms together and solves for the skin temperature |
| `src/physics/air_properties.*` | NicheMapR DRYAIR, WETAIR, VAPPRS |
| `src/physics/constants.h` | physical constants |
| `src/physiology/metabolism_respiration.*` | NicheMapR MET.f and RESP.f (Tracy's M and L V (rho_l - rho_a)) |
| `src/physiology/water_potential.*` | body water potential against hydration: Tracy's Eq. 19 or NicheMapR |
| `src/numerics/ode_solver.*` | Dormand-Prince 5(4) integrator driven by the caller (`advance_to`, stops at events such as lethal dehydration) |
| `src/numerics/root_finding.h` | Brent's method from a bracket, or from a guess (used to start each surface-temperature solution from the previous one) |
| `src/io/parameters.*` | every parameter with its default and description; `key = value` files |
| `src/io/environment.*` | the environment table (from a CSV file or from R), interpolation |
| `src/apps/main.cpp` | command-line program (CSV in, CSV out) |
| `src/apps/r_interface.cpp` | R interface (Rcpp), used by `R/tracy_model.R` |

Files include each other with paths relative to their own folder
(`#include "../physics/constants.h"`), which `Rcpp::sourceCpp` needs to find and compile
every module. `r_interface.cpp` includes only headers.
### Adding a formulation

1. Add a value to the option's enum in `src/core/options.h`, and its name to the list
   in `src/core/options.cpp` (and to the error message).
2. Add its branch where the option is used, in the file of its topic (for example a new
   shape in `src/body/geometry.cpp`, a new convection correlation in
   `src/physics/convection.cpp`, a new skin humidity in `src/physics/evaporation.cpp`).
3. Add the new name to the option's description in the table in
   `src/io/parameters.cpp`. If the formulation needs new parameters, add each one with
   its default to `struct Parameters` in `src/io/parameters.h`, and one line (group,
   description) to that table; R picks them up automatically.
4. Run `Rscript tests/run_tests.R`: the existing cases must still pass.

A new option family follows the same steps, with a new enum and a field in
`ModelOptions`.

## Performance

A year of hourly input takes about 0.25 s for a 40-60 g animal and 1.2 s for a 0.5 g
newt. Almost all the time is spent evaluating the derivatives (about 0.6 us each),
and most of that in solving the surface balance (Eq. 6) for T_s. The code follows a
few rules so that it stays fast; keep them when changing it:

- Nothing is computed twice in an evaluation. The text options are resolved once into
  enums (`core/options`); the air properties of the moment are computed once
  (`AirState`, `physics/air_properties.h`) and shared by convection, evaporation,
  radiation and respiration; the parts of Eq. 6 that do not depend on T_s are prepared
  once per solution (`prepare_surface_balance`).
- The surface-balance solution starts from the previous T_s (`find_root_near`), and the
  balance at the root is not evaluated again.
- Functions called inside the root finder are inlined: the root finder is a template
  (`numerics/root_finding.h`) and `evaporation()` is defined in `physics/evaporation.h`.
- No memory is allocated and no strings are compared in the inner loop.
- The transient run owns its loop: the integrator (`numerics/ode_solver.h`) is advanced to
  each output and environment time (`advance_to`) and returns at lethal dehydration, where
  the run rehydrates the animal (`set_state`) and continues, without restarting.

`Rscript tests/run_tests.R` reports the time of the year runs against the reference
times; measure before and after a change that could affect speed.

## Decisions where Tracy's paper is incomplete or inconsistent

- Eq. 19 prints the constant as 0.0214809; 214.809 is needed to reproduce Fig. 15 and
  the potentials quoted in the text.
- The core area A_c is not given; A_c = 3.1 W^(2/3) cm2 reproduces Table 3.
- The frog's specific heat is not given; the NicheMapR value 3073 J/(kg K) is used.
  Fig. 8 implies about 2140 J/(kg K) (see the comparison).
- Soil uptake: Tracy's Table 6 and Fig. 18 predictions need a contact hemisphere of
  area 2 A_v (r0 = sqrt(A_v / pi)); Eq. 2 as printed gives half (option
  `soil_contact_radius = printed`).
- Soil capillary conductivity and diffusivity (Tracy used Gardner's curves of Fig. 1,
  not tabulated) come from NicheMapR's Campbell soil hydraulics, sandy loam by default.
- Below 0 C the skin evaporates at its actual temperature (over ice), not at 0 C as
  in NicheMapR.
- Radiation given per unit area (Tables 4, 5, 7) is applied to F A_s; Eq. 5 terms from
  diffuse sources are also multiplied by F so absorption and emission are consistent.
