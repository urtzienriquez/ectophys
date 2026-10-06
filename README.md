# ectophys

The water and energy model of Tracy (1976, Ecological Monographs 46:293-326) for a
terrestrial amphibian, as a standalone C++17 program. Where Tracy gives no
formulation, one taken from the ectotherm model of NicheMapR (Kearney and Porter 2017,
2020) is used (air properties, metabolism, respiration, skin humidity from body water
potential, eyes), with the sources NicheMapR follows cited in the code. Other body
shapes, convection, internal conduction and water relations can be selected, so the same
program simulates frogs, newts (lizard shape, frog skin) and lizards. The threshold
behaviour rules are NicheMapR's thermoregulation.

## Quick start (from R)

    library(NicheMapR)
    source("ectophys/R/ectophys.R")          # compiles once, then loads from cache
    micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365,
                          runmoist = 1, runshade = 1, minshade = 0, maxshade = 90)
    out <- run_model(micro, animal = "newt", shade = 50, standard_mass_g = 8,
                     on_lethal_dehydration = "rehydrate")
    plot(out$time_s / 86400, out$temperature_core_C, type = "l")

The model runs inside R (compiled with `Rcpp::sourceCpp`; needs the Rcpp package and a
C++ compiler) and returns a data frame directly, with no files written. The first
`source()` compiles the C++ code (about 10-30 s); the result is cached in
`.rcpp_cache/` and rebuilt only when a file in `src/` changes. No `setwd()` is needed.

- `run_model(x, animal, shade, mode, ...)`: `x` is a NicheMapR `micro` output or an
  environment data frame. The result has one row per hour (`doy`, `hour`, temperatures,
  body mass, hydration, water potential, every heat flux in W and water flux in g/min,
  and the water exchanged since the start in g); `attr(out, "info")` says how the run
  ended and `attr(out, "parameters")` holds the parameters used.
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
- `water_conserving = TRUE` reduces the exposed skin to
  `water_conserving_exposed` of normal (and the contact area by
  `water_conserving_contact`); both are 1 (no change) until set.
- Without behaviour an amphibian in the open dies of dehydration within hours on a
  sunny day; `on_lethal_dehydration = "rehydrate"` resets it to full hydration and
  counts the event, so a whole year can be simulated.

## Names

Names say what a value is and group with the part of the model it belongs to:

- The group comes first: `temperature_*` (every temperature, of the animal and of its
  environment: `temperature_core_C`, `temperature_skin_C`, `temperature_air_C`,
  `temperature_preferred_C`, `temperature_voluntary_min_C`, ...), `hydration_*`,
  `humidity_*`, `active_*`, `skin_*`, `eyes_*`, `uptake_*`, `soil_*`, `area_*`, `solar_*`,
  `longwave_*`, `solver_*`. A temperature that only sets one process stays in that
  process's group (`eyes_open_min_C`, `uptake_warm_C`).
- The bare group word switches a process on or chooses its formulation: `metabolism`,
  `respiration`, `urination`, `thermoregulation`, `hydroregulation` (TRUE/FALSE); `shape`,
  `conduction`, `convection`, `water_potential`, `silhouette` (text).
- The unit is the suffix (`_C`, `_s`, `_g`, `_W`, `_g_min`, `_percent`, `_J_kg`, ...);
  fractions and coefficients have none. A rate and its total since the start differ only
  by the unit: `evaporation_g_min` and `evaporation_g`.
- The body surface is the skin (`temperature_skin_C`); "surface" is the surface
  microhabitat.
- A quantity has the same name as a parameter, an environment column, an output column
  and in the C++ code.

In the C++ code every equation is written in a comment where it is computed, with its
source (Tracy's equation number, or the paper or book it comes from).

## Parameters

Any parameter can be given to `run_model()` by name; parameters not given take their
defaults:

    model_parameter_table()                 # every parameter: group, default, description
    newt <- model_parameters("newt", standard_mass_g = 8, skin_resistance_s_m = 20)
    out  <- run_model(micro, shade = 0, parameters = newt)

`model_parameters(preset, ...)` starts from the built-in defaults (Tracy's 60 g leopard
frog), applies the preset, then the values given; unknown names and wrong types are
errors. Presets (`preset_parameters()` in `R/ectophys.R`):

| preset | animal |
|---|---|
| `frog` | Tracy's leopard frog (the built-in defaults) |
| `newt` | lizard-shaped body, mixed convection and uniform-heat-generation conduction, frog skin and water relations |
| `lizard` | a 40 g lizard: the default animal of NicheMapR's ectotherm model |

The defaults and descriptions come from the C++ code itself, so R and C++ always agree.

## Behaviour

With `thermoregulation = TRUE` and/or `hydroregulation = TRUE` (and a `micro` output of
NicheMapR's microclimate model, from which the microhabitats are built), the animal chooses
every hour where to be:
its posture, the shade at the surface (any value between the micro run's minimum and
maximum shade), or a retreat at one of `retreat_depths_cm` (under open or shaded ground,
`retreat_ground`).

    lizard <- run_model(micro, animal = "lizard", thermoregulation = TRUE,
                        temperature_precision = 1, on_lethal_dehydration = "rehydrate")
    table(lizard$microhabitat); mean(lizard$active)

- It keeps its body temperature within `T_pref - (1 - p)(T_pref - VT_min)` to
  `T_pref + (1 - p)(VT_max - T_pref)`, with `p = temperature_precision` (1: as close
  to `temperature_preferred_C` as possible; 0: it moves only at the voluntary limits), and
  its hydration above `hydration_voluntary_min` (once below it, until back at
  `hydration_resume`). `regulation_priority` says which need comes first when not both
  can be met.
- Options are tried in order: the `microhabitat` and `shade` it returns to, staying, a
  posture, the shade that just brings its temperature to the edge of the range, the
  retreats from the shallowest to the deepest (re-chosen every hour). The first that is
  predicted to meet both targets at the end of the hour is taken; otherwise the one that
  misses least.
- Each option is predicted from one evaluation of the model: the core balance is
  linearised with the model's time constant, and the water balance taken at the mean
  temperature of the hour. A year takes about 1.6-2.2 times as long as without behaviour.
- Outputs add `microhabitat`, `shade_percent`, `retreat_depth_cm`, `retreat_shaded`,
  `orientation`, `water_conserving`, `active` and `in_water`; `attr(out, "info")` adds
  `hours_surface`, `hours_retreat`, `hours_water` and `hours_active`.
- `explain_behaviour(micro, animal, doy, hour, temperature_core_C, hydration, ...)`
  lists the options considered at one hour, their predictions and the choice.
- The voluntary and preferred temperatures and hydration limits default to those of the
  lizard preset (24, 34, 30 C; 0.85): they must be set for amphibians.
- `active_day`, `active_twilight`, `active_night` (default all TRUE) restrict when the
  animal can be at the surface; any combination can be set. With the threshold rules an
  animal active only at twilight is allowed at the surface at every hour.
- Water: `micro$temperature_water_C` (one value per hour of `metout`) gives the microclimate a
  pond or stream. `microhabitat = "water"` fixes the animal in it; with the target_range rules,
  `water_refuge = TRUE` makes it a refuge, tried before the soil retreats. In water a
  fraction `submerged_fraction` of the area exchanges heat with the water (free and forced
  convection in water, `water_speed_m_s`) and takes up water; the rest has the air above.
  Outputs: `microhabitat = "water"`, `in_water`, and the heat from the water to the skin,
  `water_to_skin_W`.
- `retreat_depths_cm = numeric(0)`: no retreats; the animal stays at
  the surface and regulates by posture and shade only.
- `behaviour_rules = "thresholds"` uses instead the thermoregulation of NicheMapR's
  ectotherm model (Kearney and Porter 2020), taken from its source code: thresholds on the
  steady state of each option, with emergence only from a burrow above
  `temperature_emergence_min_C`, basking down to `temperature_basking_min_C` normal
  to the sun and pressed against warmer ground, shade in steps of `shade_step_percent`,
  rules for the night, and the burrow depth from the soil temperature between
  `temperature_critical_min_C` and CT_max - (CT_max - VT_max) / 2. The default,
  `behaviour_rules = "target_range"`, is the rule set described above.
- `mode = "steady_state"` with a microclimate solves a steady state every hour at the place
  chosen; with the threshold rules it reproduces NicheMapR's ectotherm model (run at
  steady state) for its default lizard: the same kind of place in all but 3 of 8760 hours,
  body temperatures within 0.13 C (RMSE). `mode = "transient"` integrates in
  time and adds the thermal inertia.
- Transient output rows are recorded at the end of each hour, before the decision for the
  next: the place in a row is that of the hour that ends. Steady-state rows give the place
  of their own hour.
- `silhouette = "normal_parallel"` gives the tracy_frog shape silhouettes normal and
  parallel to the sun (Eq. 11 at 0 and 90 deg, their mean on average), so that it
  can change its orientation.

## Command-line program

    make            # creates bin/ectophys (no dependencies)
    bin/ectophys - ENVIRONMENT_CSV OUTPUT_CSV [key=value ...]
    bin/ectophys --defaults

- The first argument is `-` (built-in defaults) or a `key = value` file; every
  parameter can be given as `key=value`.
- `mode` selects the calculation: `transient` (core temperature and body water through
  time), `steady_state`, `core_from_skin` (Tracy's Table 3 check), `geometry`.
- ENVIRONMENT_CSV columns are documented in `src/io/environment.h` (SI units).
- OUTPUT_CSV gets the same columns as `run_model()`; `OUTPUT_CSV.info` records the
  parameters used and whether the animal reached lethal dehydration.

## Tests

    Rscript tests/run_tests.R

runs 78 reference cases (every preset and mode, every value of every option, a retreat,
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
| `src/core/animal.*` | the model state: core balance Eq. 7, water budget Eq. 1, fluxes, steady-state solvers |
| `src/core/simulation.*` | the run modes (transient, steady state, core from skin, geometry), results in memory |
| `src/body/geometry.*` | body shapes: Tracy's frog (Eqs. 8-13), lizard, cylinder, ellipsoid, custom allometry; areas, lengths, silhouettes; postures |
| `src/behaviour/behaviour.*` | the hourly choice of place and posture (thermoregulation, hydroregulation) |
| `src/microhabitats/microhabitats.*` | the environment of the surface at any shade, the water and retreats at soil nodes, from a microclimate model output |
| `src/physics/radiation.*` | absorbed radiation Eq. 5, sky radiation |
| `src/physics/conduction.*` | core to skin and substrate to core: Tracy's hemispheres (Eqs. 6, 7) and uniform heat generation |
| `src/physics/convection.*` | convection Eqs. 14-15 (Tracy) and mixed free and forced convection by shape; convection in water |
| `src/physics/evaporation.*` | skin and eye evaporation Eq. 3, skin humidity, skin vapour below 0 C |
| `src/physics/soil_water_uptake.*` | soil water uptake Eq. 2 / Appendix I, soil hydraulics, contact radius |
| `src/physics/skin_balance.*` | energy balance of the exposed skin Eq. 6: puts the terms together and solves for the skin temperature |
| `src/physics/air_properties.*` | properties of dry and moist air, saturation vapour pressure |
| `src/physics/constants.h` | physical constants |
| `src/physiology/metabolism_respiration.*` | metabolism and respiratory heat and water loss (Tracy's M and L V (rho_l - rho_a)) |
| `src/physiology/water_potential.*` | body water potential against hydration: Tracy's Eq. 19 or specific hydration |
| `src/numerics/ode_solver.*` | Dormand-Prince 5(4) integrator driven by the caller (`advance_to`, stops at events such as lethal dehydration) |
| `src/numerics/root_finding.h` | Brent's method from a bracket, or from a guess (used to start each skin-temperature solution from the previous one) |
| `src/io/parameters.*` | every parameter with its default and description; `key = value` files |
| `src/io/environment.*` | the environment table (from a CSV file or from R), interpolation |
| `src/apps/main.cpp` | command-line program (CSV in, CSV out) |
| `src/apps/r_interface.cpp` | R interface (Rcpp), used by `R/ectophys.R` |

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
and most of that in solving the skin balance (Eq. 6) for T_s. The code follows a
few rules so that it stays fast; keep them when changing it:

- Nothing is computed twice in an evaluation. The text options are resolved once into
  enums (`core/options`); the air properties of the moment are computed once
  (`AirState`, `physics/air_properties.h`) and shared by convection, evaporation,
  radiation and respiration; the parts of Eq. 6 that do not depend on T_s are prepared
  once per solution (`prepare_skin_balance`).
- The skin-balance solution starts from the previous T_s (`find_root_near`), and the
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
- The frog's specific heat is not given; NicheMapR's 3073 J/(kg K) is used.
  Fig. 8 implies about 2140 J/(kg K) (see the comparison).
- Soil uptake: Tracy's Table 6 and Fig. 18 predictions need a contact hemisphere of
  area 2 A_v (r0 = sqrt(A_v / pi)); Eq. 2 as printed gives half (option
  `uptake_radius = printed`).
- Soil capillary conductivity and diffusivity (Tracy used Gardner's curves of Fig. 1,
  not tabulated) come from Campbell's soil hydraulics (Campbell 1985), sandy loam by default.
- Below 0 C the skin evaporates at its actual temperature (over ice) by default, not at
  0 C (`skin_below_zero`).
- Radiation given per unit area (Tables 4, 5, 7) is applied to F A_s; Eq. 5 terms from
  diffuse sources are also multiplied by F so absorption and emission are consistent.

## References

- Abramowitz, M. and Stegun, I. A. (1964). Handbook of Mathematical Functions. National
  Bureau of Standards.
- Andrews, R. M. and Pough, F. H. (1985). Metabolism of squamate reptiles: allometric and
  ecological relationships. Physiological Zoology 58: 214-231.
- Bird, R. B., Stewart, W. E. and Lightfoot, E. N. (1960, 2002). Transport Phenomena. Wiley.
- Brent, R. P. (1973). Algorithms for Minimization without Derivatives. Prentice-Hall.
- Brunt, D. (1932). Notes on radiation in the atmosphere. Quarterly Journal of the Royal
  Meteorological Society 58: 389-420.
- Campbell, G. S. (1985). Soil Physics with BASIC. Elsevier; Campbell, G. S. and Norman,
  J. M. (1998). An Introduction to Environmental Biophysics. Springer.
- Chato, J. C. (1966). A survey of thermal conductivity and diffusivity data on biological
  materials. ASME paper 66-WA/HT-37.
- Churchill, S. W. (1983). Free convection around immersed bodies. In Heat Exchanger Design
  Handbook, Hemisphere.
- Dormand, J. R. and Prince, P. J. (1980). A family of embedded Runge-Kutta formulae.
  Journal of Computational and Applied Mathematics 6: 19-26; Hairer, E., Norsett, S. P.
  and Wanner, G. (1993). Solving Ordinary Differential Equations I. Springer.
- Kearney, M. R. and Porter, W. P. (2017). NicheMapR - an R package for biophysical
  modelling: the microclimate model. Ecography 40: 664-674.
- Kearney, M. R. and Porter, W. P. (2020). NicheMapR - an R package for biophysical
  modelling: the ectotherm and Dynamic Energy Budget models. Ecography 43: 85-96.
- Kreith, F. (1965). Principles of Heat Transfer. International Textbook Co.
- McAdams, W. H. (1954). Heat Transmission. McGraw-Hill.
- Porter, W. P., Mitchell, J. W., Beckman, W. A. and DeWitt, C. B. (1973). Behavioral
  implications of mechanistic ecology. Oecologia 13: 1-54.
- Porter, W. P. and Tracy, C. R. (1984). Biophysical analyses of energetics, time-space
  utilization, and distributional limits. In Lizard Ecology, Harvard University Press.
- Press, W. H., Teukolsky, S. A., Vetterling, W. T. and Flannery, B. P. (1992). Numerical
  Recipes in C. 2nd edition. Cambridge University Press.
- Tracy, C. R. (1976). A model of the dynamic exchanges of water and energy between a
  terrestrial amphibian and its environment. Ecological Monographs 46: 293-326.
- Tracy, C. R., Welch, W. R., Pinshow, B., Kearney, M. R. and Porter, W. P. (2016).
  Properties of air: a manual for use in biophysical ecology. 5th edition.
- Whitaker, S. (1972). Forced convection heat transfer correlations for flow in pipes,
  past flat plates, single cylinders, single spheres, and for flow in packed beds and tube
  bundles. AIChE Journal 18: 361-371.
