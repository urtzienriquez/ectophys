# Using ectophys

How to run the model from R and from the command line, and what it returns. Every parameter of a run,
with its group, topic, default and description, is listed by `model_values()` in R, by
`bin/ectophys --defaults`, and in [values.md](values.md).

## The R interface

    library(NicheMapR)
    devtools::load_all("ectophys/r")         # compiles once, then loads from cache
    micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365,
                          runmoist = 1, runshade = 1, minshade = 0, maxshade = 90)
    site <- model_environment(microclimate = micro)                             # the environment
    newt <- model_parameters(preset = "newt", standard_mass_g = 8, shade_percent = 50)   # the animal
    settings <- model_settings(on_lethal_dehydration = "rehydrate")             # the run
    out <- run_model(site, newt, settings)
    plot(out$time_s / 86400, out$temperature_core_C, type = "l")

The model runs inside R (the C library of `src/apps/ectophys.h`, compiled with its R
interface by `R CMD SHLIB`; needs a C and C++ compiler) and returns a data frame directly, with
no files written. The R interface is a package, the folder `r/`, loaded in development mode
with devtools: it is read from its folder every time, with nothing to install, and `?run_model`
(or the help of any function) shows its page. The first load compiles the C++ code (about
10-30 s); the result is cached in `.r_cache/` and rebuilt only when a file in `src/` changes.
`source("ectophys/r/R/ectophys.R")` loads the same functions without the help pages. No
`setwd()` is needed.

- `run_model(environment, parameters, settings)` runs three objects, each built by its
  constructor (below), and nothing else. Three settings make independent choices, which
  combine freely: `mode`, how the body temperature is found (`"transient"`, integrated
  through time; `"steady_state"`, the steady state of every hour; `"given"`, read from a
  column `temperature_core_C` of the table, e.g. measured); `deb`, the energy budget
  (below); and behaviour (`regulation`, from a `micro` output). The result has one row per
  hour (`day_of_year`, `hour`, temperatures, body mass, hydration, water potential, every heat flux
  in W and water flux in g/min, and the water exchanged since the start in g);
  `attr(out, "info")` says how the run ended and `attr(out, "parameters")` and
  `attr(out, "settings")` hold the values used.
- `write_model_input(environment, dir)` writes the microclimate of a `micro` output to a
  folder, the environment of the command-line program (section Command-line program).
- `run_models(environment, parameters, settings, threads)` makes many independent runs at
  once, on `threads` threads of the model (as Julia's `run_models` and the command line's
  `batch`): each argument is one object or a list of them, recycled to the longest (sites x
  sizes x settings), and the result is a list of outputs (a run that fails gives its error,
  with a warning). Eight frog sizes for a year take 0.23 s on 16 threads, against 1.01 s one
  after another.
- The usual place of the animal (where it is without behaviour, and returns to with it) is
  a set of parameters: `microhabitat`, `shade_percent` at the surface, and
  `water_depth_fraction` in water.
- The parameter `shade_percent` is any percent between the micro run's `minshade` and
  `maxshade`: each day the microclimate is interpolated between the minimum- and
  maximum-shade outputs, and solar radiation is multiplied by (1 - shade/100).
- The site's soil hydraulic properties are taken from `micro` unless given in
  `model_environment()`.
- The parameter `microhabitat` places the animal: `"surface"` (default), `"water"` (below), or a retreat (burrow) at a soil
  depth, `"retreat_open_10cm"` under open ground or `"retreat_shade_10cm"` under shaded
  ground (any depth of `micro$DEP`): air and substrate at the soil temperature of that depth,
  the humidity of the soil air, still air, the thermal radiation of the soil, no sun.
- `environment_at(environment, parameters, settings)` gives the table of the conditions at the
  usual place of an animal, the environment of a run without behaviour with those settings
  (`model_settings()` by default), for inspection. A pond that dries is settled as the run
  settles it (`on_dry_pond`: the dry bed, or the table ends at the first dry hour); a table run
  then interpolates across the hour of the change, where the run changes place at once.
- Two calculations are not runs: `body_geometry(parameters, standard_mass_g)` (areas,
  lengths, volume and internal conductances for each mass) and
  `core_from_skin(environment, parameters, settings)` (the core temperature from a
  measured skin temperature, Tracy's Table 3).
- Body states are named changes of the body that the animal can take, postures or
  physiological states, combined with any orientation to the sun:
  `body_states = c(body_state("water_conserving", exposed = 0.764, when = "dry"),
  body_state("flattened", silhouette = 1.3, contact = 1.5, when = "cold"),
  body_state("cocoon", exposed = 0.5, skin_resistance_s_m = 2000, when = "dry"))`.
  `exposed`, `contact` and `silhouette` are factors on the usual body (the parts must fit
  the body: exposed plus contact at most the total area, a silhouette at most half the
  visible area); `solar_absorptivity`, `skin_resistance_s_m` and `skin_wet_fraction` replace
  the parameter while the state is taken; `when` (hot, cold, dry) says for which unmet
  needs behaviour tries it, in the order given (at the surface; in a retreat, the first state
  for dry when no depth keeps it from being short of water, if it does better there). `body_state` is the usual state
  (`"usual"`, no change, or a named one); `"pressed"` (contact x 1.2, of NicheMapR's thermoregulation) is built in
  for the threshold rules.
- Without behaviour an amphibian in the open dies of dehydration within hours on a
  sunny day; the setting `on_lethal_dehydration = "rehydrate"` resets it to full hydration and
  counts the event, so a whole year can be simulated.

## The Julia interface

`julia/src/Ectophys.jl` has the functions of R, with the same names, arguments and defaults,
on the same library: `model_values`, `model_defaults`, `model_presets`, `model_parameters`,
`model_settings`, `model_environment`, `model_life_cycle`, `model_period`, `body_state`,
`run_model`, `run_models`, `run_deb`, `run_info`, `body_geometry`, `core_from_skin`,
`environment_at`, `explain_behaviour` and `write_model_input` (`] dev
~/Documents/GitHub/ectophys/julia`, then `using Ectophys`). What differs is only the form of
the language:

- the sources and the changes are keywords, `model_parameters(; preset = "newt", standard_mass_g = 8)`, and so are the
  optional arguments (`run_deb(temperatures, animal, settings; foraging = [true, false])`);
- an output is a DataFrame; its information, parameters and settings are its metadata
  (`run_info(out)`, as R's attributes); a microclimate is a Dict of its values (or a folder);
- the named lists of R are NamedTuples (`run_models(site, (small = a, large = b), settings)`
  gives a NamedTuple of outputs) and a life cycle's periods are pairs, `"breeding" =>
  model_period(...)`;
- a table's `date` column of DateTime values is its dates, as a POSIXct column in R;
- `model_environment(; deb_f = 0.8)`, with no data, holds only conditions (for `run_deb`);
- the NicheMapR micro output is R's: Julia takes its microclimate as a folder written by
  `write_model_input()` in R.

## Names

Names say what a value is and group with the part of the model it belongs to:

- The group comes first: `temperature_*` (every temperature, of the animal and of its
  environment: `temperature_core_C`, `temperature_skin_C`, `temperature_air_C`,
  `temperature_preferred_C`, `temperature_voluntary_min_C`, ...), `hydration_*`,
  `humidity_*`, `active_*`, `skin_*`, `eyes_*`, `uptake_*`, `soil_*`, `area_*`, `solar_*`,
  `longwave_*`, `solver_*`. A temperature that only sets one process stays in that
  process's group (`eyes_open_min_C`, `uptake_warm_C`).
- The bare group word switches a process on or chooses its formulation: `respiration`,
  `urination` (TRUE/FALSE); `regulation` (the names of what is regulated), `deb`,
  `drinking`, `feeding`, `metabolism`, `shape`, `conduction`, `convection`,
  `water_potential`, `silhouette`, `thermal_layers`, `appendages`, `skin_regions`, `turbulence`,
  `sky_radiation`, `behaviour_active`, `behaviour_shelter` (names). A choice
  of formulation or rule set is always a name, so that a new one is added without changing
  the old ones (a value in its family in `parameters/allowed.h` and a case in its module).
- The unit is the suffix (`_C`, `_s`, `_g`, `_W`, `_g_min`, `_percent`, `_J_kg`, ...);
  fractions and coefficients have none. A rate and its total since the start differ only
  by the unit: `evaporation_g_min` and `evaporation_g`. The water columns are the whole
  body's (Eq. 1); the heat columns of Eq. 6 are the torso's skin. With limbs, the limbs'
  own are `limbs_*`: `limbs_evaporation_g_min` is the limbs' part of `evaporation_g_min`,
  and `limbs_evaporation_W` is not in `evaporation_W`.
- The body surface is the skin (`temperature_skin_C`); "surface" is the surface
  microhabitat.
- A quantity has the same name as a parameter, an environment column, an output column
  and in the C++ code.
- R functions whose names start with a dot are internal.

In the C++ code every equation is written in a comment where it is computed, with its
source (Tracy's equation number, or the paper or book it comes from).

## Parameters, settings and environment

Every parameter of a run is in one of three groups (`model_values()`, column `group`), and a
run takes one object of each:

| group | what | built by |
|---|---|---|
| `animal_parameters` | the animal: body, skin, physiology, thermal and water limits, behavioural strategy (rules, refuges, where it forages and spawns, its usual place), how fast it drinks and when it is thirsty, DEB parameters | `model_parameters()`, `model_life_cycle()`, `amp_parameters()` |
| `run_settings` | how the model runs: which processes are on and how they are computed (`regulation`, `deb`, `drinking`, `feeding`, `metabolism`, `respiration`, the formulations of the physics), the mode, the starting state, what to do at lethal dehydration or when a pond dries, the solver | `model_settings()` |
| `environment_conditions` | what the site (a NicheMapR `micro` output or a table) does not give: soil hydraulics, substrate, a pond, water speed, turbulence (`convection_enhancement`), food (`deb_X`, by place and hourly; `deb_f`), water to drink | `model_environment()` |

A choice that switches a process on or says how to compute it is a setting; what describes
the animal, a formulation measured on or fitted to it among them (Tracy's convection and
conduction, the water-potential curve), is a parameter.

The three constructors are used the same way: what to start from is named (at most one
source; none: the built-in defaults), and every other argument is a change, `name = value` or
a list of them, applied from left to right. A value not given keeps its built-in default (for
the animal, Tracy's 60 g leopard frog). The files are those of the command line.

| constructor | starts from |
|---|---|
| `model_parameters()` | `preset` (a preset name), `parameter_file` (a file of `key = value` lines) or `base` (another animal) |
| `model_settings()` | `settings_file` or `base` (other settings) |
| `model_environment()` | `microclimate` (a NicheMapR `micro` output), `microclimate_folder`, `environment_table` (a data frame or the path of a CSV file, read as the command line reads it) or `base` (another environment); none: only conditions, for `run_deb()` |
| `model_life_cycle()` | the animal and its changes, or `life_cycle_file` |

    model_values()                          # every parameter: group, type, topic, hourly, default, allowed, description
    site <- model_environment(microclimate = micro)
    newt <- model_parameters(preset = "newt", standard_mass_g = 8, skin_resistance_s_m = 20)
    pale_newt <- model_parameters(base = newt, solar_absorptivity = 0.9)    # a variant
    steady <- model_settings(mode = "steady_state")
    out <- run_model(site, model_parameters(base = pale_newt, shade_percent = 50), steady)
    rocky <- model_environment(base = site, substrate_conductivity_W_m_K = 2)
    out <- run_model(rocky, newt, steady)
    rules <- list(behaviour_active = "thresholds", behaviour_shelter = "thresholds")
    lizard <- model_parameters(rules, preset = "lizard", temperature_preferred_C = 32)  # a reusable list
    frog <- model_parameters(parameter_file = "analyses/frog.txt")    # the command line's files
    run <- model_settings(settings_file = "analyses/settings.txt")
    open <- model_environment(environment_table = "analyses/open.csv")

Unknown names, values of another group and wrong types are errors; `print()` lists the
values set and where each came from (`[newt]`, `[given]`, ...). `run_model()` takes no
other values, so every run says which site, which animal and which settings it uses.

Every value has a type (column `type`): `number`, `numbers` (a numeric vector), `flag`
(TRUE or FALSE), `text` (any name, e.g. `microhabitat = "retreat_open_10cm"`), `texts` (a
character vector of names), `keyword` (one word of a fixed list, e.g. `shape = "cylinder"`; the
words are in its description) or `keywords` (several words of a fixed list, e.g.
`refuges = c("water", "soil")`, whose order matters where it is an order of preference). A
word that is not in the list is an error where the value is read, and so is a number outside
its range. The values each may take are in the column `allowed`: a number's range (`(0, inf)`,
`[0, 1]`; `inf` only where the range includes it, as the food density's `[0, inf]`) or a
keyword's words.
An empty vector is none. In a file, list items are separated by commas
(`refuges = water, soil`). A number that may be not given has NaN, not given, as its default where
0 is one of its values (`temperature_initial_C`, `latitude_deg`, `deb_X_water`, ...; given as
`NA` in R, `NaN` or `missing` in Julia, `NA` or `NaN` in a file), and 0 where 0 is not
(`deb_E_0 = 0`: computed).

A preset is a file of the parameters of an animal in `presets/` (`model_presets()`), in the
format the command-line program also reads; any other file of an animal is used the same
way:

| preset | animal |
|---|---|
| `frog` | Tracy's leopard frog (the built-in defaults) |
| `newt` | a 5 g newt, an amphibian: Tracy's convection, internal conduction, skin and water relations, with the urodele area of Whitford and Hutchison (1967), the snout-vent length and metabolism of alpine newts and the thermal limits of newts (sources and ASSUMED values in `presets/newt.txt`) |
| `lizard` | a 40 g lizard: the default animal of NicheMapR's ectotherm model, with its allometric body (the desert iguana) |

A species with measured areas is an allometric body with its own coefficients (`area_total_*`,
`area_contact_*`, `snout_vent_*`, `silhouette_*`, `shape_solid`), best kept in a preset of
its own with their sources, e.g. `presets/salamander.txt`; then
`model_parameters(preset = "salamander")`.

The defaults, groups and descriptions come from the C++ code itself, so R and C++ always
agree.

## Behaviour

With the setting `regulation`, the names of what the animal regulates (`"temperature"`
and/or `"water"`), and an environment with a microclimate (a `micro` output of NicheMapR's
microclimate model, or a folder written from one, from which the microhabitats are built), the
animal chooses
every hour where to be:
its posture, the shade at the surface (any value between the micro run's minimum and
maximum shade), or a refuge: a retreat at one of `retreat_depths_cm` (empty, the default:
every soil depth of the micro run below the surface, whatever its `DEP`; under open or shaded
ground, `retreat_ground = c("open", "shaded")`) or the water. The refuges it can use are
the parameter `refuges`, in the order it tries them: `"soil"` (the default), `"water"`, e.g.
`c("water", "soil")`.

The choice is split in two rule sets, each chosen by name and both parameters of the
animal (behavioural traits): `behaviour_active`, in the active periods, decides whether the
animal stays at the surface (and how) or shelters; `behaviour_shelter` decides which refuge
it takes when it shelters, outside its active periods or when the surface fails. The
defaults are `"target_range"` and `"first_in_range"`, described below.

    lizard <- run_model(model_environment(microclimate = micro), model_parameters(preset = "lizard", temperature_precision = 1),
                        model_settings(regulation = "temperature", on_lethal_dehydration = "rehydrate"))
    table(lizard$microhabitat); mean(lizard$active)

- It keeps its body temperature within `T_pref - (1 - p)(T_pref - VT_min)` to
  `T_pref + (1 - p)(VT_max - T_pref)`, with `p = temperature_precision` (1: as close
  to `temperature_preferred_C` as possible; 0: it moves only at the voluntary limits), and
  its hydration above `hydration_voluntary_min` (once below it, until back at
  `hydration_resume`). `regulation_priority` says which need comes first when not both
  can be met.
- Options are tried in order: the `microhabitat` and `shade_percent` it returns to, staying, a
  posture, the shade that just brings its temperature to the edge of the range, then the
  refuges in their order, the retreats from the shallowest to the deepest (re-chosen every
  hour). The first that is predicted to meet both targets at the end of the hour is taken;
  otherwise the one that misses least.
- `behaviour_shelter`: `"first_in_range"` takes the first refuge that meets both targets
  (the same targets as when active; so the shallowest, not the wettest); `"wettest"` takes
  the refuge with the wettest soil (the highest soil water potential; the water has 0)
  among those whose predicted temperature is between `temperature_critical_min_C` and
  `temperature_critical_max_C` (if none, the closest to them), an amphibian seeking moist
  soil; `"thresholds"` is NicheMapR's (below). The wettest is ranked by the soil, not by the
  water gained in the hour: a hydrated animal loses water to any soil, fastest to the
  wettest, which conducts best, but over days it comes to equilibrium with its soil.
- Each option is predicted from one evaluation of the model: the core balance is
  linearised with the model's time constant, and the water balance taken at the mean
  temperature of the hour. A year takes about 2-3 times as long as without behaviour.
- Outputs add `microhabitat`, `shade_percent`, `retreat_depth_cm`, `retreat_shaded`,
  `orientation` and `body_state` (their names), `active` and `in_water`; `attr(out, "info")` adds
  `hours_surface`, `hours_retreat`, `hours_water` and `hours_active` (the hours it was active by
  its state when it chose the hour's place; the column `active` is its state at each output
  time) and `place_changes` (changes of place or posture).
- `explain_behaviour(environment, parameters, settings, day_of_year, hour, now)`, `now` the state
  of the animal (`list(temperature_core_C = 30, hydration = 1)`), explains one decision: every step of the rules in words (the targets, the period, each check
  with its numbers and outcome), every option predicted with its step and predictions
  (`chosen` 1 for the one chosen), and the place chosen. The conditions given hourly (food,
  water to drink) are passed as `run_model()` passes them; what `now` does not give takes the
  model's defaults (hydration 1, at the surface, 0 shade, 3600 s on its soil, the posture of the
  parameters, neither `recovering` nor `thirsty`; give `orientation`, `body_state`,
  `recovering = 1` and `thirsty = 1` to explain a run's hour as the run decided it; the shell and
  limbs are predicted at their steady state for the core, in the run too; the microclimate of one
  year, a day and an hour being one hour). Without an energy budget (`deb = "none"`). The same in Julia
  (`explain_behaviour(...; day_of_year, hour, temperature_core_C)`) and on the command line
  (`ectophys explain`).
- The voluntary and preferred temperatures and hydration limits default to those of the
  lizard preset (24, 34, 30 C; 0.85): they must be set for amphibians.
- `active_periods` (default `c("day", "twilight", "night")`) restricts when the animal can
  be at the surface; any combination can be set, e.g. `"night"`, `c("twilight", "night")`.
  With the threshold rules an animal active only at twilight is allowed at the surface at
  every hour.
- Water: ectophys does not compute the water of a pond; aquaclim does (a program of its own,
  in the repository `~/Documents/GitHub/aquaclim`: the energy balance of the water, its layers
  and their mixing, the sediment, ice and snow, and the water balance, so that the pond fills
  and dries). A run of aquaclim on the same microclimate is given to `model_environment()`,
  which takes the pond from it:

      source("~/Documents/GitHub/aquaclim/R/aquaclim.R")
      pond <- run_aqua(aqua_weather(micro), aqua_parameters(depth_max_m = 1, area_m2 = 100,
                       light_attenuation_per_m = 3), aqua_settings())
      site <- model_environment(microclimate = micro, pond)

  The pond is two conditions of the environment, one row per hour of the microclimate:
  `temperature_water_profile_C`, the water temperature at evenly spaced depth fractions (an
  hour x point matrix; aquaclim gives it at every tenth of the depth), and `water_depth_cm`
  (0 = dry; none = always water), and `water_ice_m`, the ice on it. Measured water
  temperatures are given the same way: one point (a vector) is uniform water, two are the
  surface and the bottom (two loggers). The temperature at a depth is linear between the
  points.
- Ice: while ice covers the pond (`water_ice_m` above 0), an animal elsewhere cannot enter
  the water: an amphibian or a reptile that comes from land stays where it is until the ice
  melts (an adult whose breeding period puts it in the pond waits on land; behaviour does
  not choose the water as a refuge or an active place). An animal already in the water stays
  in it, under the ice. An aquatic animal can enter, and leave: `enters_water_under_ice = TRUE`. The run
  information adds `hours_waiting_ice`, the hours whose usual place was the water but the ice
  kept the animal out. An animal in water is at a depth fraction, 0 at the surface to 1 at the
  bottom (usual depth `water_depth_fraction`). At the surface a fraction
  `submerged_fraction` of the area is under water and the rest has the air above; deeper,
  all of it. The submerged part exchanges heat with the water (free and forced convection
  in water, `water_speed_m_s`, combined as in air with the conduction limit counted once; the
  properties of liquid water by the setting `water_properties`, `"polynomials"` or
  `"reference"`) and takes up water, limited by the skin alone (no soil between it and the
  water: the outputs `soil_conductivity_kg_s_per_m3` Inf and `soil_diffusivity_m2_s` 0). Below the
  surface the animal does not breathe, and receives sunlight only with the setting
  `water_light = "attenuated"`: the light at its depth z, exp(-K_d z), with K_d the
  condition `water_light_attenuation_per_m` (no default) and z from the pond depth
  `water_depth_cm`. `microhabitat = "water"` fixes the animal
  in it; with behaviour, `refuges = c("water", "soil")` makes it a refuge, tried before the
  soil retreats, and `active_places = "water"` makes it where the animal is active: there it
  thermoregulates by its depth, within `water_depth_range` (e.g. `c(0, 1)` the whole
  column; a single depth, no thermoregulation), as it does by the shade at the surface.
  When the pond dries, an animal in it dies (setting `on_dry_pond = "stop"`) or waits on
  the dry bed (`"surface"`). Outputs: `microhabitat = "water"`, `in_water`,
  `water_depth_fraction`, `temperature_water_C` (where the animal is) and the heat from the
  water to the skin, `water_to_skin_W`; the run information adds `hours_dry_bed`.
- Small animals in water have time constants of seconds to a minute; the integrator then
  takes implicit steps (`solver = "automatic"`, below), and a year of a 0.5 g tadpole in
  a pond takes about 0.4 s.
- `refuges = character(0)`: no refuges (an empty `retreat_depths_cm` is every soil depth, not none);
  the animal stays at the surface and regulates by posture and shade only.
- `behaviour_active = "thresholds"` and `behaviour_shelter = "thresholds"` use instead the
  thermoregulation of NicheMapR's
  ectotherm model (Kearney and Porter 2020), taken from its source code: thresholds on the
  steady state of each option, with emergence only from a burrow above
  `temperature_emergence_min_C`, basking down to `temperature_basking_min_C` normal
  to the sun and pressed against warmer ground, shade in steps of `shade_step_percent`,
  rules for the night, and the burrow depth from the soil temperature between
  `temperature_critical_min_C` and CT_max - (CT_max - VT_max) / 2 (they regulate the
  temperature: `regulation` must include it; the water only through a body state for dry in a
  retreat). The rule sets combine freely, e.g. NicheMapR's at the surface with
  the wettest shelter.
- `mode = "steady_state"` with a microclimate solves a steady state every hour at the place
  chosen; with the threshold rules it reproduces NicheMapR's ectotherm model (run at
  steady state) for its default lizard: the same kind of place in all but 3 of 8760 hours,
  body temperatures within 0.13 C (RMSE). `mode = "transient"` integrates in
  time and adds the thermal inertia.
- An output row at time t is of the hour that starts at t (its `hour`), in every mode: the
  place and posture chosen for that hour, `active`, `foraging` and the energy budget's flows
  over it; the temperatures, the body's water and the budget's state are their values at t. A
  transient row at an hour's start is written after that hour's decision (its fluxes are those
  of the place chosen, at t); a steady-state row is the hour's steady state. The last row (the
  end of the run) starts no hour: `foraging` 0 and the flows NA.
- `silhouette = "normal_parallel"` gives the frog (the allometric shape with Tracy's
  Eq. 11) silhouettes normal and parallel to the sun (Eq. 11 at 0 and 90 deg, their mean
  on average), so that it can change its orientation.

## Drinking

An animal can drink where and when there is free water (`src/physiology/drinking.*`).
Whether and how it drinks is the setting `drinking`:
- `"none"`, the default;
- `"rate"`, a flux into the body in Eq. 1 at `drinking_rate_per_h` (a fraction of the standard
  mass per hour) times the water available;
- `"refill"`, the deficit drunk at once at an environment time where there is water
  (after NicheMapR's instant refill).

The water available, a refill and whether the animal is thirsty are decided at each time of
the environment (each row of a table, each hour of a microclimate) and hold until the next:
with half-hourly rows, a thirsty animal can refill twice an hour.

How fast it drinks (`drinking_rate_per_h`) and when it is thirsty are parameters of the animal:
it drinks below `drinking_hydration_start`, until full, with its body temperature at or
above CT_min. The water available (0-1) is that of the place: 1 in the
water, 0 in a retreat. At the surface it comes from the environment condition
`drinking_water`; water is there when any of these holds:
- `"always"`, the default;
- `"rain"`: the rain of the last `drinking_rain_h` is at least `drinking_rain_mm`. The
  rain is the `RAINFALL` of the micro output, or the column `rainfall_mm`.
- `"dew"`: from an hour with dew until `drinking_dew_h` after it. The dew is the `DEW` of
  the micro output or the column `dew_mm_h`, else the ground at or below the dew point.
- `"hours"`: the hours of the day `drinking_hours`.
- `"given"`: `drinking_water_available`, one value or one per hour, between 0 and 1 for
  less water.

A thirsty animal that regulates its hydration goes where it can drink, because the
predictions of its choice include the water drunk.

    out <- run_model(model_environment(microclimate = micro, drinking_water = c("rain", "dew")), model_parameters(preset = "lizard"),
                     model_settings(regulation = c("temperature", "water"), drinking = "rate"))
    attr(out, "info")[c("drinking_g", "drinking_refills")]

The same water wets the ground with the setting `wet_ground = "water_available"`
(`"none"` by default): in the hours with water available at the surface, the soil water
potential under an animal at the surface is 0 (free water), and its skin takes up water
there (Eq. 2), with or without drinking. Choose the patterns of `drinking_water` (`"rain"`,
`"dew"`): with the default `"always"` the surface is always wet.

## Energy budget (DEB)

The setting `deb = "std"` adds the standard dynamic energy budget model (Kooijman 2010) to
a run, in any mode, with or without behaviour: reserve, structure, maturity and
reproduction buffer, with an optional stomach (`feeding = "stomach"`, Kooijman 2010
section 7.3.1: it empties in proportion to its content, in a mean time t_s = `deb_E_sm` L
kappa_X / {p_Am}, and the food that leaves it is assimilated, so a full stomach gives
{p_Am} L^2 and goes on feeding the animal, more slowly as it empties; while foraging it is
fed at the meal rate {p_Xm} f L^2 (`deb_p_Xm`), up to its capacity `deb_E_sm` L^3, where it
takes in only what it empties. Animals that feed in meals eat faster than the mean maximum
{p_Am} / kappa_X, which the book keeps for the mean ingestion, and the book gives no meal
rate: `deb_p_Xm` = 0 computes NicheMapR's 10 {p_Am} / kappa_X. With it, an animal foraging
all the time keeps its stomach full and assimilates {p_Am} L^2 unless f is below 0.1;
food limits it through the hours it can forage. With `deb_p_Xm` = {p_Am} / kappa_X an
animal fed constantly assimilates {p_Am} f L^2, as without a stomach. The animal stops
foraging when its stomach holds `deb_del_s1` of its capacity (1, full, by default) and
starts again below `deb_del_s0` (0.95); `feeding = "stomach_nichemapr"` gives NicheMapR's
stomach instead, for comparisons with it: the same meal rate, capacity and satiation, but it
empties at the full rate {p_Am} L^2 / kappa_X while it holds food) and the ageing
module (hazard and survival, Kooijman 2010 Eq. 6.2; with `deb_ageing_death = "median"` the
animal dies of ageing when its survival falls below 0.5, the median life span of
DEBtool's `get_t50`, and the run stops with `stop_reason = "ageing"`). The energy budget sets
the standard mass (the DEB wet mass, which grows), the metabolic heat and the oxygen
consumption, and adds the water of food and metabolism to the water balance; the animal,
once born, forages where it can (`foraging_places`: `"surface"`, the default, and
optionally `"retreat"`, e.g. amphibians feeding underground, and `"water"`) when within its voluntary
temperatures and hydration (and, with a stomach, not satiated), and lays a clutch when its
buffer holds one (`deb_reproduction = "clutches"`, the default) or, as a male, releases the
whole buffer every hour (`"continuous"`, counted as `reproduction_released_J`, not eggs).
When it breeds is a season opened and closed by cues (`src/deb/reproduction.h`):
`deb_breeding_start` (`always`, `day`, a solstice or equinox for the hemisphere of
`latitude_deg`, or `warm`: the mean body temperature rises to `deb_breeding_start_C`) and
`deb_breeding_end` (`never`, `day`, a solstice or equinox, `cool`, or `buffer_empty`); a new
cue is one case of `cue_fires()`. A calendar start opens the season once on its day (a season
that closes that day stays closed until the next year), and a calendar season must not start
and end on the same day. Clutches can come from a batch prepared in the season at
the rate of Pecquerie et al. (2009) (`deb_batch = "pecquerie"`, `deb_batch_size` `clutch`
or `structure`, `deb_lambda`; column `batch_J`; the column `eggs` counts a whole clutch as
`deb_clutch_size` (at least 1) and any other batch, such as one sized by structure or the last,
smaller one, as its energy / E_0, so it can be fractional, but never below one egg: a batch sized
by structure waits until it holds one), and the animal can be viviparous
(`deb_reproduction_mode = "viviparous"`: a litter ready in the season starts a pregnancy,
the young develop at her body temperature and are born at `deb_young_birth_maturity_J`,
which an unfed embryo from the egg must reach (checked at the start: its maturity peaks and
then falls as its reserve runs out);
the litter's energy leaves her buffers when the pregnancy begins, so that a starving mother
cannot pay her maintenance with it, and she carries its mass until the birth; columns
`pregnant`, `litter_J`, `young_maturity_J`). A run from an egg (`deb_start = "egg"`) follows
the embryo: an egg of an oviparous species stays at its usual place (that of the embryo
stage) whatever the behaviour, until it hatches; an embryo of a viviparous species is
carried by its mother, so until birth the body of the run is hers (the adult's parameters
at her `standard_mass_g`, her allometric metabolism and behaviour) and the embryo develops
at her temperature; the column `standard_mass_g` is the embryo's own wet mass, and the
columns of the heat and water budget (`body_mass_g`, `hydration`, the fluxes) are hers. The egg's reserve is `deb_E_0` when given (a fixed value, as NicheMapR's
`E_0`); otherwise the reserve that gives the reserve density f at birth (the maternal effect)
at the constant food `deb_X`: unlimited by default, so f = `deb_f`, as Add-my-Pet's `E_0`.
Food given hourly is the food of the run, not that of the mother, so it does not change the
egg. All its rates share one temperature correction, so it runs in
physiological time: the heat budget integrates it, and the budget advances once an hour.
The water balance then includes the free water of the food processed (`deb_d_X`: the
food's dry density; the rest is water), the metabolic water of the mass balance, and the
water of the faeces (`deb_faeces_water`) and urine (`deb_urine_water`); the nitrogenous
waste is set by its composition `deb_n_N` (ammonia, urea or uric acid, as DEBtool's
`get_N_waste`: amphibians ureotelic, reptiles uricotelic), whose enthalpy follows from it,
and the respiration exhales the CO2 of the budget (its respiratory quotient).
The parameters of the model are named `deb_` plus their symbol in Add-my-Pet and DEBtool
(`deb_p_Am`, `deb_v`, `deb_kap`, `deb_E_Hb`, `deb_T_A`, ...), in its units (cm, J, d, K,
rates at `deb_T_ref`), so that an Add-my-Pet entry maps one to one:
`amp_parameters("Ichthyosaura alpestris", base = newt)` puts them on an animal, from the
collection `allStat.Rda` (`amp_entry()` gives the whole entry), or from a DEBtool
estimation of one's own, `amp_parameters("results_Ichthyosaura_alpestris.mat", base = newt)`
(read with the R package R.matlab; p_Am = z p_M / kappa, as those files have no p_Am). The switches (`deb`,
`feeding`), the metabolic heat (`metabolism = "auto"`, the default: that of the budget when
it runs, otherwise the allometry; or `"none"`), the initial state (`deb_start`, ...) and
the formulations (`deb_c_T`) are settings. `deb` names the model: `"none"` (the default),
`"std"` (the standard model) or `"romoli"`, the standard model with the
metamorphosis of anuran tadpoles of Romoli et al. (2025): from `deb_E_Hc` (Gosner stage
42) to `deb_E_Hj` (stage 46) the tadpole does not feed and recycles structure into
reserve at constant reserve density (efficiency `deb_kap_V`; column `recycling_W`, the energy
added to the reserve, so that its change is `assimilation_W - mobilisation_W + recycling_W`), and from birth to the end of
the climax kappa falls with the body temperature (`deb_b_N`); see
paper/docs/deb_comparison_with_romoli.pdf. The food is a condition of the environment: its
density `deb_X` where the animal forages (infinite, unlimited, by default), with
`deb_X_surface`, `deb_X_retreat` and `deb_X_water` where it differs, each a single value or
one per hour (the food of the kind of place comes before `deb_X`, whether given once or
hourly; in a table, columns of the same names); the animal's half-saturation coefficient `deb_K` (a parameter, in the units
of X) turns it into the scaled functional response f = deb_f X / (X + K), and `deb_f`
(1 by default, above 1 for food better than the reference f = 1 of the parameters) scales
the functional response without changing the food. The temperature
correction factor `deb_c_T` is DEBtool's `tempcorr` (default) or its former function
`tempcorr_old`. The zoom factor `deb_zoom` (1 by default) gives a
bigger or smaller version of the species by DEB's covariation rules ({p_Am}, `deb_p_Xm` and
`deb_K` times z, the maturity thresholds times z^3, a given E_0 times z^4; the stomach's
capacity per volume, `deb_E_sm`, is unchanged). Males are not a zoom:
they share the egg and the maturity at birth, and differ by {p_Am} = z_m [p_M] / kappa,
with z_m the males' zoom factor of the Add-my-Pet entry, when the entry has it (the DEBtool
estimations of both sexes do; allStat does not): `amp_parameters(..., sex = "male")` gives
the male, {p_Am} times z_m / z, the males' puberty threshold E_Hpm, and the
buffer released continuously (`deb_reproduction = "continuous"`), only where and when he
can spawn (`spawning_places`, e.g. in a breeding period of a life cycle; see below). The defaults are the lizard Eulamprus quoyii of Add-my-Pet. The egg reserve E_0 is computed unless given. The initial state
and the outputs keep descriptive names (`structure_cm3`, `reserve_J`, `maturity_J`, ...).

    out <- run_model(model_environment(microclimate = micro, deb_f = 0.8),
                     model_parameters(preset = "lizard", behaviour_active = "thresholds",
                                      behaviour_shelter = "thresholds"),
                     model_settings(regulation = "temperature", deb = "std", feeding = "stomach"))
    # the energy budget alone, from an egg, at a body temperature series (hourly)
    egg <- run_deb(rep(25, 24 * 365), model_parameters(preset = "lizard"), model_settings(deb_start = "egg"))

A life cycle is an animal and how it differs (a list of changes to it) at each stage of its
life, set by the energy budget from its maturity: embryo (E_H < E_Hb), larva (to
metamorphosis, `deb_E_Hj`, from Add-my-Pet), juvenile (to puberty) and adult; a stage not
given is the animal as it is. Periods (days of the year or any hours, at some stages)
give it other changes, e.g. adults in the pond in the breeding season. Every hour the
animal is the first period that holds, otherwise its stage; the state carries over, and
all share the settings, the environment conditions and the energy budget's parameters.
`spawning_places` says where clutches are laid, or a male releases his buffer (e.g.
`"water"`; `character(0)`: nowhere). The output adds `life_stage` and `period`, and the
information `animal_changes`. As the place, a row's `period` (and the animal its fluxes are
of) is that of the hour that starts there; `life_stage` is the state at the row's time.

    in_pond <- list(microhabitat = "water", active_places = "water", refuges = character(0))
    life <- model_life_cycle(newt, embryo = in_pond, larva = in_pond,
                             periods = list(breeding = model_period(in_pond, stages = "adult",
                                                                    days = 80:172)))
    site <- model_environment(microclimate = micro,
                              run_aqua(aqua_weather(micro), aqua_parameters(light_attenuation_per_m = 3), aqua_settings()))
    out <- run_model(site, life, model_settings(mode = "steady_state", deb = "std", deb_start = "egg"))
    # a male that releases his buffer only in the pond, in the breeding season
    male <- amp_parameters("results_Ichthyosaura_alpestris.mat", base = newt, sex = "male")
    male_life <- model_life_cycle(male, adult = list(spawning_places = character(0)),
      periods = list(breeding = model_period(c(in_pond, list(spawning_places = "water")),
                                             stages = "adult", days = 80:173)))

`run_deb(temperature_C, parameters, settings, model_environment(deb_f = 0.8))` runs the
energy budget alone (`mode = "given"`, the standard model unless the settings name
another): it needs only the body temperature (and whether the animal forages, TRUE or FALSE, in each interval;
`day_of_year` for a breeding season on a day, a solstice or an equinox). The command line's
`deb` calculation is the same, from a CSV file with the columns `time_s`, `temperature_core_C`
and `foraging` (0 or 1), and `day_of_year` when needed.
A given row's temperature and foraging hold until the next row, and so do an output row's
foraging and flows: a run's output can be given back as it is. The DEB columns of a row are
the state at its time and what happens from it to the next row, in every mode; the budget
advances at the environment's times, so with it `output_interval_s` must give outputs at
those times (a multiple of the time step), and a row's flows are their means until the next
row, its `foraging` the fraction of that time spent foraging (0 or 1 with hourly rows). The comparison with NicheMapR's DEB model is in
`paper/docs/deb_comparison_with_nichemapr.tex`.

## Command-line program

    ./build.sh          # creates bin/ectophys (no dependencies; one call of the compiler)
    ./build.sh debug    # bin/ectophys_debug: unoptimised, with the asserts and the sanitizers
    bin/ectophys PARAMETER_FILE ENVIRONMENT OUTPUT_CSV [SETTINGS_FILE] [key=value ...]
    bin/ectophys geometry PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [SETTINGS_FILE] [key=value ...]
    bin/ectophys core_from_skin PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [SETTINGS_FILE] [key=value ...]
    bin/ectophys deb PARAMETER_FILE TEMPERATURES_CSV OUTPUT_CSV [SETTINGS_FILE] [key=value ...]
    bin/ectophys place PARAMETER_FILE MICROCLIMATE_FOLDER OUTPUT_CSV [SETTINGS_FILE] [key=value ...]
    bin/ectophys explain PARAMETER_FILE MICROCLIMATE_FOLDER OUTPUT_CSV [SETTINGS_FILE] now.day_of_year=D now.hour=H now.temperature_core_C=T [now.<name>=value ...]
    bin/ectophys batch BATCH_FILE [threads=N]
    bin/ectophys --defaults

- PARAMETER_FILE holds the parameters of the animal, `key = value` lines (a preset such as
  `presets/newt.txt`, your own file, or `-` for the built-in defaults), or a life cycle (below);
  the optional SETTINGS_FILE holds settings; each file may hold only parameters of its group. Any
  value (parameter, setting or environment condition) can be given as `key=value`; the settings
  and the conditions apply to every stage and period.
- A life cycle file is the animal, then sections that change it, as `model_life_cycle()` in R
  and Julia (which read the same files):

      standard_mass_g = 1
      [stage embryo]
      microhabitat = water
      [period breeding]
      stages = adult
      days = 80-150
      hours_of_day = 6-18
      microhabitat = water

  A section is `[stage <stage>]` or `[period <name>]` (a name in double quotes may hold spaces),
  each given once. A period holds where every one of its `days` (of the year), `hours_of_day` and
  `hours` (a CSV file, beside the life cycle file unless its path is absolute: a header line,
  then a 0 or 1 per hour of the environment in its first column; another value, NA too, is an
  error) holds, and only in its `stages` when given; the days and hours are
  those of the environment (its `day_of_year` and `hour`). The model reads the sections and the
  days and hours of the day (whole numbers, ranges and lists, `80-150, 200`, days from 1 to 366
  and hours from 0 to 23) for all three front ends: `model_period()` in R and Julia takes them as
  numbers or as that text.
- `mode` says how the body temperature is found: `transient`, `steady_state` or `given`
  (columns `time_s`, `temperature_core_C` and `foraging`; with the weather columns the
  heat and water fluxes at that temperature, with `deb=std` the energy budget);
  `deb=std` (or `deb=romoli`) adds the energy budget in any mode.
- `geometry`, `core_from_skin`, `place` and `explain`, before the files, are the calculations
  that are not runs (for `geometry`, ENVIRONMENT_CSV may be `-`, or give a column
  `standard_mass_g`; `place` writes the environment table of the animal's usual place from a
  microclimate folder, as `environment_at()` in R and Julia; `explain` writes one decision of
  behaviour, as `explain_behaviour()`: the options in OUTPUT_CSV, the place chosen and the steps
  in OUTPUT_CSV.info; the moment is `now.day_of_year`, `now.hour`, `now.temperature_core_C`, and
  optionally `now.hydration` (1), `now.microhabitat` (surface), `now.shade_percent` (0),
  `now.water_depth_fraction` (0), `now.time_since_contact_s` (3600), `now.orientation` and
  `now.body_state` (the parameters'), `now.recovering` and `now.thirsty` (0); `now.*` is an
  error in any other calculation).
- An environment CSV has a header line of column names and a row per time; a value is a
  number, `NA` or `NaN` (not given), `Inf`, or `TRUE`/`FALSE` (1 and 0, as R's `write.csv`
  writes a logical column); a comma at the end of a line is no field.
- `batch` makes the calls of BATCH_FILE, one per line (its arguments as above; a value with
  spaces in double quotes around the whole word, `"key=a b"`; `#` starts a comment), at once on N threads (a whole number; at most 64
  are used), as `run_models()` in R and Julia; each call writes its own files, a call that fails
  reports its line, and a run that stops early names its output.
- Two routes, the same in R, Julia and the command line: an environment table is one place (the
  table route; `regulation` is an error), a microclimate (a micro output, or a folder) is the
  habitat route, with the places, behaviour and pond (without behaviour the animal stays at its
  usual place, its ground at the soil node `substrate_soil_node`). From a microclimate the soil's
  hydraulic parameters are those of the depth of the place the animal is in.
- ENVIRONMENT is an environment table, a CSV file whose columns are documented in
  `src/environment/conditions.h` (SI units; unknown columns are skipped; a line may have fewer
  fields than the header, the rest NA, not more), or a microclimate folder (below).
- A microclimate folder is the environment of a NicheMapR micro output, with which the animal
  has its places, behaviour, pond and hourly food: `write_model_input(environment, dir)` in R
  (or Julia, from the values of a microclimate) writes it, and any parameters and settings run
  with it, `bin/ectophys PARAMETER_FILE DIR OUTPUT_CSV [SETTINGS_FILE] [key=value ...]`. It holds
  `climate.csv` (a column per hourly value), `site.csv` (elevation, ground reflectivity, diffuse
  fraction), `depths_cm.csv`, a CSV per hours x nodes table (the soil of each side, the pond's
  water temperatures; written again, a table no longer given has its file removed), and
  `environment.txt`, the conditions of the site that differ from their defaults (its latitude
  from the micro output, and those given; `key = value` with every digit, read after the
  parameter file; optional). The
  names are those of `src/environment/microclimate_input.h`, and a name it does not know is an
  error, in a folder as in R's and Julia's values (`depths_cm.csv` also holds the soil's
  hydraulic parameters at each depth; `climate.csv` the calendar, `day_of_year`, `hour` and, with
  real dates, `date_s`). R and Julia take a folder as an environment too, `model_environment(microclimate_folder = dir)`, and
  a table as its CSV file, `model_environment(environment_table = "table.csv")`.
- OUTPUT_CSV gets the same columns as `run_model()` in R and Julia (made by the model for all
  three): first `date` (with real dates: `micro$dates`, or a table's `date_s`; on the clock of
  the site without summer time, as NicheMapR's hours), `day_of_year` and
  `hour`; the place of a run from a microclimate by name (`microhabitat`), the body state, the
  life stage and the period by name. `OUTPUT_CSV.info` records the parameters of the first stage and
  whether the animal reached lethal dehydration.
