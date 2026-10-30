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

## Quick start (from R)

    library(NicheMapR)
    source("ectophys/R/ectophys.R")          # compiles once, then loads from cache
    micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365,
                          runmoist = 1, runshade = 1, minshade = 0, maxshade = 90)
    site <- model_environment(micro)                                            # the environment
    newt <- model_parameters("newt", standard_mass_g = 8, shade_percent = 50)   # the animal
    settings <- model_settings(on_lethal_dehydration = "rehydrate")             # the run
    out <- run_model(site, newt, settings)
    plot(out$time_s / 86400, out$temperature_core_C, type = "l")

The model runs inside R (compiled with `Rcpp::sourceCpp`; needs the Rcpp package and a
C++ compiler) and returns a data frame directly, with no files written. The first
`source()` compiles the C++ code (about 10-30 s); the result is cached in
`.rcpp_cache/` and rebuilt only when a file in `src/` changes. No `setwd()` is needed.

- `run_model(environment, parameters, settings)` runs three objects, each built by its
  constructor (below), and nothing else. Three settings make independent choices, which
  combine freely: `mode`, how the body temperature is found (`"transient"`, integrated
  through time; `"steady_state"`, the steady state of every hour; `"given"`, read from a
  column `temperature_core_C` of the table, e.g. measured); `deb`, the energy budget
  (below); and behaviour (`regulation`, from a `micro` output). The result has one row per
  hour (`doy`, `hour`, temperatures, body mass, hydration, water potential, every heat flux
  in W and water flux in g/min, and the water exchanged since the start in g);
  `attr(out, "info")` says how the run ended and `attr(out, "parameters")` and
  `attr(out, "settings")` hold the values used.
- `run_models(environment, parameters, settings, cores)` makes many independent runs at
  once, in parallel processes: each argument is one object or a list of them, recycled to
  the longest (sites x sizes x settings), and the result is a list of outputs (a run that
  fails gives its error, with a warning). Eight frog sizes for a year take a fifth of the
  time of one run after another on 16 cores.
- The usual place of the animal (where it is without behaviour, and returns to with it) is
  a set of parameters: `microhabitat`, `shade_percent` at the surface, and
  `water_depth_fraction` in water.
- The parameter `shade_percent` is any percent between the micro run's `minshade` and
  `maxshade`: each day the microclimate is interpolated between the minimum- and
  maximum-shade outputs, and solar radiation is multiplied by (1 - shade/100).
- The site's soil hydraulic properties are taken from `micro` unless given in
  `model_environment()`.
- The parameter `microhabitat` places the animal: `"surface"` (default), `"water"` (below), or a retreat (burrow) at a soil
  node, `"retreat_open_10cm"` under open ground or `"retreat_shade_10cm"` under shaded
  ground (any depth of `micro$DEP`): air and substrate at the soil temperature of the node,
  the humidity of the soil air, still air, the thermal radiation of the soil, no sun.
- `environment_at(environment, animal, settings)` gives the table of the conditions at the
  usual place of an animal, the environment of a run without behaviour with those settings
  (`model_settings()` by default), for inspection.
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
  needs behaviour tries it, in the order given. `body_state` is the usual state
  (`"usual"`, no change, or a named one); `"pressed"` (contact x 1.2, of NicheMapR's thermoregulation) is built in
  for the threshold rules.
- Without behaviour an amphibian in the open dies of dehydration within hours on a
  sunny day; the setting `on_lethal_dehydration = "rehydrate"` resets it to full hydration and
  counts the event, so a whole year can be simulated.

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
  the old ones (a name in `core/options.cpp` and a case in its module).
- The unit is the suffix (`_C`, `_s`, `_g`, `_W`, `_g_min`, `_percent`, `_J_kg`, ...);
  fractions and coefficients have none. A rate and its total since the start differ only
  by the unit: `evaporation_g_min` and `evaporation_g`.
- The body surface is the skin (`temperature_skin_C`); "surface" is the surface
  microhabitat.
- A quantity has the same name as a parameter, an environment column, an output column
  and in the C++ code.
- R functions whose names start with a dot are internal.

In the C++ code every equation is written in a comment where it is computed, with its
source (Tracy's equation number, or the paper or book it comes from).

## Parameters, settings and environment

Every value of the model is of one of three kinds (`model_values()`, column `kind`), and a
run takes one object of each:

| kind | what | built by |
|---|---|---|
| parameters | the animal: body, skin, physiology, thermal and water limits, behavioural strategy (rules, refuges, where it forages and spawns, its usual place), how fast it drinks and when it is thirsty, DEB parameters | `model_parameters()`, `model_life_cycle()`, `amp_parameters()` |
| settings | how the model runs: which processes are on and how they are computed (`regulation`, `deb`, `drinking`, `feeding`, `metabolism`, `respiration`, the formulations of the physics), the mode, the starting state, what to do at lethal dehydration or when a pond dries, the solver | `model_settings()` |
| environment | the site: a NicheMapR `micro` output or a table, and what it does not give: soil hydraulics, substrate, a pond, water speed, turbulence (`convection_enhancement`), food (`deb_X`, by place and hourly; `deb_f`), water to drink | `model_environment()` |

A choice that switches a process on or says how to compute it is a setting; what describes
the animal, a formulation measured on or fitted to it among them (Tracy's convection and
conduction, the water-potential curve), is a parameter.

The three constructors are used the same way: the first argument is what to start from,
and every argument after it is a change, `name = value` or a list of them, applied from
left to right. A value not given keeps its built-in default (for the animal, Tracy's 60 g
leopard frog).

| constructor | starts from |
|---|---|
| `model_parameters()` | a preset name, a file of `key = value` lines, or another animal |
| `model_settings()` | a file or other settings |
| `model_environment()` | a NicheMapR `micro` output, an environment data frame, or another environment (nothing: only conditions, for `run_deb()`) |

    model_values()                          # every value: kind, type, group, default, description
    site <- model_environment(micro)
    newt <- model_parameters("newt", standard_mass_g = 8, skin_resistance_s_m = 20)
    pale_newt <- model_parameters(newt, solar_absorptivity = 0.9)    # a variant
    steady <- model_settings(mode = "steady_state")
    out <- run_model(site, model_parameters(pale_newt, shade_percent = 50), steady)
    rocky <- model_environment(site, substrate_conductivity_W_m_K = 2)
    out <- run_model(rocky, newt, steady)
    rules <- list(behaviour_active = "thresholds", behaviour_shelter = "thresholds")
    lizard <- model_parameters("lizard", rules, temperature_preferred_C = 32)  # a reusable list

Unknown names, values of another kind and wrong types are errors; `print()` lists the
values set and where each came from (`[newt]`, `[given]`, ...). `run_model()` takes no
other values, so every run says which site, which animal and which settings it uses.

Every value has a type (column `type`): `number`, `numbers` (a numeric vector), `flag`
(TRUE or FALSE), `text` (one name) or `texts` (a character vector of names, e.g.
`refuges = c("water", "soil")`, whose order matters where it is an order of preference).
An empty vector is none. In a file, list items are separated by commas
(`refuges = water, soil`).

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
`model_parameters("salamander")`.

The defaults, kinds and descriptions come from the C++ code itself, so R and C++ always
agree.

## Behaviour

With the setting `regulation`, the names of what the animal regulates (`"temperature"`
and/or `"water"`), and an environment from a `micro` output of NicheMapR's microclimate
model (from which the microhabitats are built), the animal chooses
every hour where to be:
its posture, the shade at the surface (any value between the micro run's minimum and
maximum shade), or a refuge: a retreat at one of `retreat_depths_cm` (empty, the default:
every soil node of the micro run below the surface, whatever its `DEP`; under open or shaded
ground, `retreat_ground = c("open", "shaded")`) or the water. The refuges it can use are
the parameter `refuges`, in the order it tries them: `"soil"` (the default), `"water"`, e.g.
`c("water", "soil")`.

The choice is split in two rule sets, each chosen by name and both parameters of the
animal (behavioural traits): `behaviour_active`, in the active periods, decides whether the
animal stays at the surface (and how) or shelters; `behaviour_shelter` decides which refuge
it takes when it shelters, outside its active periods or when the surface fails. The
defaults are `"target_range"` and `"first_in_range"`, described below.

    lizard <- run_model(model_environment(micro), model_parameters("lizard", temperature_precision = 1),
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
  temperature of the hour. A year takes about 1.2-1.9 times as long as without behaviour.
- Outputs add `microhabitat`, `shade_percent`, `retreat_depth_cm`, `retreat_shaded`,
  `orientation`, `body_state` (its name), `active` and `in_water`; `attr(out, "info")` adds
  `hours_surface`, `hours_retreat`, `hours_water` and `hours_active`.
- `explain_behaviour(environment, parameters, settings, doy, hour, now = list(temperature_core_C = 30, hydration = 1))`
  explains one decision: every step of the rules in words (the targets, the period, each check
  with its numbers and outcome), every option predicted with its step and predictions, and the
  place chosen.
- The voluntary and preferred temperatures and hydration limits default to those of the
  lizard preset (24, 34, 30 C; 0.85): they must be set for amphibians.
- `active_periods` (default `c("day", "twilight", "night")`) restricts when the animal can
  be at the surface; any combination can be set, e.g. `"night"`, `c("twilight", "night")`.
  With the threshold rules an animal active only at twilight is allowed at the surface at
  every hour.
- Water: conditions of the environment, one value per hour of the microclimate, give the
  site a pond or stream: `temperature_water_surface_C` and `temperature_water_bottom_C`
  and, optionally, `water_depth_cm` (0 = dry). Between the surface and the bottom the
  temperature is linear in the depth (condition `water_profile`;
  `"mixed"` makes it uniform at the mean when the surface water is denser, as a pond
  overturns). An animal in water is at a depth fraction, 0 at the surface to 1 at the
  bottom (usual depth `water_depth_fraction`). At the surface a fraction
  `submerged_fraction` of the area is under water and the rest has the air above; deeper,
  all of it. The submerged part exchanges heat with the water (free and forced convection
  in water, `water_speed_m_s`; the properties of liquid water by the setting
  `water_properties`, `"polynomials"` or `"reference"`) and takes up water. Below the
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
- A pond model: aquaclim (a program of its own, in the repository `~/Documents/GitHub/aquaclim`) simulates the water of a
  pond from the weather (energy balance, layers, sediment, ice, water balance) and returns
  the same conditions plus `temperature_water_profile_C`, the temperature at every tenth of
  the depth (an hour x 11 matrix), from which the temperature at the animal's depth is
  interpolated: `model_environment(micro, run)` with `run <- run_aqua(aqua_weather(micro),
  aqua_parameters(...), aqua_settings())` after `source("~/Documents/GitHub/aquaclim/R/aquaclim.R")`;
  `model_environment()` takes the pond from the run.
- `pond_from_soil(micro, depth_cm = 30, surface_cm = 2.5, ground = "shaded")` approximates
  a pond without a pond model, as conditions for `model_environment(micro, pond_from_soil(micro))`:
  the surface and bottom water are the soil at those depths
  (not below 0 C), the depth `depth_cm`, and with `depth_from_pool = TRUE` the depth is the water pooled by the
  microclimate model (`POOLDEP`), so that the pond can dry; after Enriquez-Urzelai et al.
  (2019). Soil does not mix as water does: measured water temperatures are better.
- Small animals in water have time constants of seconds to a minute; the integrator then
  takes implicit steps (`solver = "automatic"`, below), and a year of a 0.5 g tadpole in
  a pond takes about 0.1 s.
- `refuges = character(0)`: no refuges (an empty `retreat_depths_cm` is every soil node, not none);
  the animal stays at the surface and regulates by posture and shade only.
- `behaviour_active = "thresholds"` and `behaviour_shelter = "thresholds"` use instead the
  thermoregulation of NicheMapR's
  ectotherm model (Kearney and Porter 2020), taken from its source code: thresholds on the
  steady state of each option, with emergence only from a burrow above
  `temperature_emergence_min_C`, basking down to `temperature_basking_min_C` normal
  to the sun and pressed against warmer ground, shade in steps of `shade_step_percent`,
  rules for the night, and the burrow depth from the soil temperature between
  `temperature_critical_min_C` and CT_max - (CT_max - VT_max) / 2 (the threshold shelter
  ignores the water). The rule sets combine freely, e.g. NicheMapR's at the surface with
  the wettest shelter.
- `mode = "steady_state"` with a microclimate solves a steady state every hour at the place
  chosen; with the threshold rules it reproduces NicheMapR's ectotherm model (run at
  steady state) for its default lizard: the same kind of place in all but 3 of 8760 hours,
  body temperatures within 0.13 C (RMSE). `mode = "transient"` integrates in
  time and adds the thermal inertia.
- Transient output rows are recorded at the end of each hour, before the decision for the
  next: the place in a row is that of the hour that ends. Steady-state rows give the place
  of their own hour.
- `silhouette = "normal_parallel"` gives the frog (the allometric shape with Tracy's
  Eq. 11) silhouettes normal and parallel to the sun (Eq. 11 at 0 and 90 deg, their mean
  on average), so that it can change its orientation.

## Drinking

An animal can drink where and when there is free water (`src/physiology/drinking.*`).
Whether and how it drinks is the setting `drinking`:
- `"none"`, the default;
- `"rate"`, a flux into the body in Eq. 1 at `drinking_rate` (a fraction of the standard
  mass per hour) times the water available;
- `"refill"`, the deficit drunk at once at the start of an hour where there is water
  (after NicheMapR's instant refill).

How fast it drinks (`drinking_rate`) and when it is thirsty are parameters of the animal:
it drinks below `drinking_hydration_start`, until full, with its body temperature at or
above CT_min. The water available (0-1) is that of the place: 1 in the
water, 0 in a retreat. At the surface it comes from the environment condition
`drinking_water`; water is there when any of these holds:
- `"always"`, the default;
- `"rain"`: the rain of the last `drinking_rain_hours` is at least `drinking_rain_mm`. The
  rain is the `RAINFALL` of the micro output, or the column `rainfall_mm`.
- `"dew"`: from an hour with dew until `drinking_dew_hours` after it. The dew is the `DEW` of
  the micro output or the column `dew_mm_h`, else the ground at or below the dew point.
- `"hours"`: the hours of the day `drinking_hours`.
- `"given"`: `drinking_water_available`, one value or one per hour, between 0 and 1 for
  less water.

A thirsty animal that regulates its hydration goes where it can drink, because the
predictions of its choice include the water drunk.

    out <- run_model(model_environment(micro, drinking_water = c("rain", "dew")), model_parameters("lizard"),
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
reproduction buffer, with an optional stomach (`feeding = "stomach"`) and the ageing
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
cue is one case of `cue_fires()`. Clutches can come from a batch prepared in the season at
the rate of Pecquerie et al. (2009) (`deb_batch = "pecquerie"`, `deb_batch_size` `clutch`
or `structure`, `deb_lambda`; column `batch_J`), and the animal can be viviparous
(`deb_reproduction_mode = "viviparous"`: a litter ready in the season starts a pregnancy,
the young develop at her body temperature and are born at `deb_young_birth_maturity_J`;
columns `pregnant`, `young_maturity_J`). A run from an egg (`deb_start = "egg"`) follows
the embryo: an egg of an oviparous species stays at its usual place (that of the embryo
stage) whatever the behaviour, until it hatches; an embryo of a viviparous species is
carried by its mother, so until birth the body of the run is hers (the adult's parameters
at her `standard_mass_g`, her allometric metabolism and behaviour) and the embryo develops
at her temperature. All its rates share one temperature correction, so it runs in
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
`amp_parameters("Ichthyosaura alpestris", base = "newt")` puts them on an animal, from the
collection `allStat.Rda` (`amp_entry()` gives the whole entry), or from a DEBtool
estimation of one's own, `amp_parameters("results_Ichthyosaura_alpestris.mat", base = "newt")`
(read with the R package R.matlab; p_Am = z p_M / kappa, as those files have no p_Am). The switches (`deb`,
`feeding`), the metabolic heat (`metabolism = "auto"`, the default: that of the budget when
it runs, otherwise the allometry; or `"none"`), the initial state (`deb_start`, ...) and
the formulations (`deb_c_T`) are settings. `deb` names the model: `"none"` (the default),
`"std"` (the standard model) or `"romoli"`, the standard model with the
metamorphosis of anuran tadpoles of Romoli et al. (2025): from `deb_E_Hc` (Gosner stage
42) to `deb_E_Hj` (stage 46) the tadpole does not feed and recycles structure into
reserve at constant reserve density (efficiency `deb_kap_V`), and from birth to the end of
the climax kappa falls with the body temperature (`deb_b_N`); see
paper/docs/deb_comparison_with_romoli.pdf. The food is a condition of the environment: its
density `deb_X` where the animal forages (infinite, unlimited, by default), with
`deb_X_surface`, `deb_X_retreat` and `deb_X_water` where it differs, each a single value or
one per hour; the animal's half-saturation coefficient `deb_K` (a parameter, in the units
of X) turns it into the scaled functional response f = deb_f X / (X + K), and `deb_f`
(1 by default, above 1 for food better than the reference f = 1 of the parameters) scales
the functional response without changing the food. The temperature
correction factor `deb_c_T` is DEBtool's `tempcorr` (default) or its former function
`tempcorr_old`. The zoom factor `deb_zoom` (1 by default) gives a
bigger or smaller version of the species by DEB's covariation rules ({p_Am} and {p_Xm}
times z, the maturity thresholds times z^3, a given E_0 times z^4). Males are not a zoom:
they share the egg and the maturity at birth, and differ by {p_Am} = z_m [p_M] / kappa,
with z_m the males' zoom factor (`deb_z_m`), when the entry has it (the DEBtool
estimations of both sexes do; allStat does not): `amp_parameters(..., sex = "male")` gives
the male, {p_Am} and {p_Xm} times z_m / z, the males' puberty threshold E_Hpm, and the
buffer released continuously (`deb_reproduction = "continuous"`), only where and when he
can spawn (`spawning_places`, e.g. in a breeding period of a life cycle; see below). The defaults are the lizard Eulamprus quoyii of Add-my-Pet. The egg reserve E_0 is computed unless given. The initial state
and the outputs keep descriptive names (`structure_cm3`, `reserve_J`, `maturity_J`, ...).

    out <- run_model(model_environment(micro, deb_f = 0.8),
                     model_parameters("lizard", behaviour_active = "thresholds",
                                      behaviour_shelter = "thresholds"),
                     model_settings(regulation = "temperature", deb = "std", feeding = "stomach"))
    # the energy budget alone, from an egg, at a body temperature series (hourly)
    egg <- run_deb(rep(25, 24 * 365), model_parameters("lizard"), model_settings(deb_start = "egg"))

A life cycle is an animal and how it differs (a list of changes to it) at each stage of its
life, set by the energy budget from its maturity: embryo (E_H < E_Hb), larva (to
metamorphosis, `deb_E_Hj`, from Add-my-Pet), juvenile (to puberty) and adult; a stage not
given is the animal as it is. Periods (days of the year or any hours, at some stages)
give it other changes, e.g. adults in the pond in the breeding season. Every hour the
animal is the first period that holds, otherwise its stage; the state carries over, and
all share the settings, the environment conditions and the energy budget's parameters.
`spawning_places` says where clutches are laid, or a male releases his buffer (e.g.
`"water"`; `character(0)`: nowhere). The output adds `life_stage` and `period`, and the
information `animal_changes`.

    in_pond <- list(microhabitat = "water", active_places = "water", refuges = character(0))
    life <- model_life_cycle(newt, embryo = in_pond, larva = in_pond,
                             periods = list(breeding = model_period(in_pond, stages = "adult",
                                                                    doy = 80:172)))
    site <- model_environment(micro, pond_from_soil(micro))
    out <- run_model(site, life, model_settings(mode = "steady_state", deb = "std", deb_start = "egg"))
    # a male that releases his buffer only in the pond, in the breeding season
    male <- amp_parameters("results_Ichthyosaura_alpestris.mat", base = "newt", sex = "male")
    male_life <- model_life_cycle(male, adult = list(spawning_places = character(0)),
      periods = list(breeding = model_period(c(in_pond, list(spawning_places = "water")),
                                             stages = "adult", doy = 80:173)))

`run_deb(temperature_C, parameters, settings, model_environment(deb_f = 0.8))` runs the
energy budget alone (`mode = "given"`, the standard model unless the settings name
another): it needs only the body temperature (and whether the animal forages, TRUE or FALSE, in each interval). The DEB columns of a row
are the state at its time and what happened over the interval that ended there, in every
mode. The comparison with NicheMapR's DEB model is in
`paper/docs/deb_comparison_with_nichemapr.tex`.

## Command-line program

    make            # creates bin/ectophys (no dependencies)
    bin/ectophys PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [SETTINGS_FILE] [key=value ...]
    bin/ectophys geometry PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [key=value ...]
    bin/ectophys core_from_skin PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [SETTINGS_FILE] [key=value ...]
    bin/ectophys --defaults

- PARAMETER_FILE holds the parameters of the animal, `key = value` lines (a preset such as
  `presets/newt.txt`, your own file, or `-` for the built-in defaults); the optional
  SETTINGS_FILE holds settings; each file may hold only values of its kind. Any value
  (parameter, setting or environment condition) can be given as `key=value`.
- `mode` says how the body temperature is found: `transient`, `steady_state` or `given`
  (columns `time_s`, `temperature_core_C` and `foraging`; with the weather columns the
  heat and water fluxes at that temperature, with `deb=std` the energy budget);
  `deb=std` (or `deb=romoli`) adds the energy budget in any mode.
- `geometry` and `core_from_skin`, before the files, are the two calculations that are not
  runs (for `geometry`, ENVIRONMENT_CSV may be `-`, or give a column `standard_mass_g`).
- ENVIRONMENT_CSV columns are documented in `src/io/environment.h` (SI units).
- OUTPUT_CSV gets the same columns as `run_model()`; `OUTPUT_CSV.info` records the
  parameters used and whether the animal reached lethal dehydration.

## Tests

    Rscript tests/run_tests.R

runs 125 reference cases (every preset, mode and calculation, every value of every option, a retreat,
body states (postures, a colour change, a cocoon), behaviour transient and at steady state, the energy
budget alone and coupled, ponds with a water column, a drying pond, and life cycles with
stages, a breeding period and daily periods, batch buffers in seasons set by days, solstices and a temperature cue, and viviparous lizards; the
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
| `src/core/animal.*` | the animal as data (`Animal`, `BodyInputs`, `StateLayout`) and the functions over it: core balance Eq. 7, water budget Eq. 1, fluxes, derivatives, steady states |
| `src/core/simulation.*` | the run modes (transient, steady state, core from skin, geometry), the transient run as data (`TransientRun`) and its steps, results in memory |
| `src/core/life_cycle.*` | life cycles: the stages (from the energy budget) and periods of the animal, and the parameters of each hour |
| `src/body/geometry.*` | body shapes: allometric (power functions of the mass; defaults Tracy's frog, Eqs. 8-11; presets for other species), cylinder, ellipsoid; areas, lengths, silhouettes; postures |
| `src/behaviour/behaviour.*` | the hourly choice of place and posture (regulation of temperature and water): `BehaviourRules`, `BehaviourMemory`, `choose_place()` |
| `src/deb/energy_budget.*` | the DEB models (the setting `deb`: the standard model, and `romoli`, with the metamorphosis climax and kappa(T)): reserve, structure, maturity, reproduction, stomach, ageing; temperature correction; egg reserve |
| `src/deb/mass_balance.*` | the mass and heat balance of the energy budget: food, faeces, CO2, H2O, O2, nitrogenous waste, heat |
| `src/microhabitats/microhabitats.*` | the environment of the surface at any shade, the water at any depth (with its profile) and retreats at soil nodes, from a microclimate model output |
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
| `src/physiology/drinking.*` | drinking: the water to drink of every hour (always, rain, dew, hours, given), thirst, the drinking rate |
| `src/numerics/ode_solver.*` | the integrator driven by the caller (`advance_to`, stops at events such as lethal dehydration): Dormand-Prince 5(4), Rosenbrock (Rodas4), or each by the stiffness of the moment |
| `src/numerics/root_finding.h` | Brent's method from a bracket, and the secant method from a guess (used to start each skin-temperature solution from the previous one) |
| `src/numerics/linear_algebra.h` | LU decomposition of the small matrices of the Rosenbrock stages |
| `src/io/parameters.*` | every parameter with its default and description; `key = value` files |
| `src/io/environment.*` | the environment table (from a CSV file or from R), interpolation |
| `src/apps/main.cpp` | command-line program (CSV in, CSV out) |
| `src/apps/r_interface.cpp` | R interface (Rcpp), used by `R/ectophys.R` |

| `src/ectophys.cpp` | the whole model as one translation unit (a unity build): includes every module's `.cpp` |
| `src/core/profiler.h` | the block profiler (`make PROFILER=1`, section Performance) |

Files include each other with paths relative to their own folder
(`#include "../physics/constants.h"`). Both programs are built as one translation unit:
`main.cpp` and `r_interface.cpp` include `src/ectophys.cpp`, which includes every module.
A new module's `.cpp` is added there. `r_interface.cpp` includes it as
`<../ectophys.cpp>`: `Rcpp::sourceCpp` also compiles every local `.cpp` it finds through
`"..."` includes, which would define every function twice.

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

## Data and functions

The model is plain data and functions that work across it. Every type is a struct with
public fields, built by a `make_...` or `read_...` function: the animal (`Animal`), the
rules of its behaviour (`BehaviourRules`), a transient run (`TransientRun`), the energy
budget's constants (`EnergyBudget`) and state (`DebState`), the environment table
(`EnvironmentTable`), the places (`PlaceConditions`), the integrator (`OdeIntegrator`).
The physics, the decisions and the steps of a run are functions that take the data they
need, such as `fluxes(animal, inputs, conditions, ...)`, `choose_place(rules, memory,
animal, ...)`, `advance(budget, state, ...)` and `advance_to(integrator, t)`. Data shared
by several runs is only read: the places are one `PlaceConditions`, and each run keeps
the rows of places it built last in its own `PlaceRows`.
What the parameters fix (the animal, the rules) is kept apart from what a run changes (the
`BodyInputs` of the hour and the `BehaviourMemory`, one per run whichever the stage, the
state of the integration, read through a `StateLayout`). Several animals in one
environment, interacting, would be several runs advanced together from hour to hour (or,
in contact, one integrated system of their layouts); the section "Several animals later"
of `paper/docs/ectophys_codebase.pdf` says how.

## Performance

A year of hourly input takes 0.1-0.4 s (0.12 s for a 60 g frog, 0.17 s for a 2 g
frog, 0.13 s for a 20 g lizard with a shell, 0.10 s for a tadpole in a pond, 0.37 s for
a lizard with behaviour). Almost all the time is spent evaluating the derivatives
(about 0.4 us each, 0.05-0.3 million in a year) and, with behaviour, predicting the
options; most of an evaluation is solving the skin balance (Eq. 6) for T_s.
`Rscript tests/speed.R` times these runs and more (`solvers`: with each solver;
`accuracy`: also their error against runs with much tighter tolerances).

The tolerances of the temperatures are `solver_tolerance = 1e-3` (relative) and
`solver_tolerance_C = 1e-3` (C); that of the water is `solver_tolerance_water = 1e-4` (relative, and absolute as a fraction of the
standard mass), and full hydration is an event: a step that would carry the body past its
standard mass stops there and sets it to full (`full_hydration_events` in the run
information). Over a year without behaviour the core temperature then differs from a much
more accurate solution by at most 0.005 C on average and 0.2 C at any hour; 1e-6 and
1e-5 C bring it within 0.01 C in 1.2-6 times the time.

The integrator (`numerics/ode_solver.*`, the setting `solver`) takes explicit
Dormand-Prince steps while they are limited by accuracy, and implicit Rosenbrock (Rodas4)
steps while they would be limited by stability (`"automatic"`, the default): an explicit
step must stay below about 3.3 times the shortest time constant of the body, which a
small or wet body, a thin shell or a body in water makes short. Every 15 explicit steps
the stiffness h |lambda| is estimated from the Jacobian; the run goes implicit above 3,
and back when explicit steps would cover the time with fewer evaluations. `"dormand_prince"`
and `"rosenbrock"` use one method throughout. The run information reports
`steps_accepted`, `steps_rejected`, `evaluations` and `steps_rosenbrock`.

The code follows a few rules so that it stays fast; keep them when changing it:

- Nothing is computed twice in an evaluation. The text options are resolved once into
  enums (`core/options`); the air properties of the moment are computed once
  (`AirState`, `physics/air_properties.h`) and shared by convection, evaporation,
  radiation and respiration; the parts of Eq. 6 that do not depend on T_s are prepared
  once per solution (`prepare_skin_balance`). Only what depends on T_s goes into
  `evaluate_skin_balance`, which runs 3-4 times per evaluation.
- Every root search starts from the last solution: the skin balance from the previous
  T_s and the slope of the balance there (`find_root_secant`, a first Newton step), a
  steady state from the body temperature of the hour before; the balance at the root is
  not evaluated again.
- Functions called inside the root finder are inlined: the root finder is a template
  (`numerics/root_finding.h`) and `evaporation()` is defined in `physics/evaporation.h`.
- No memory is allocated and no strings are compared in the inner loop.
- The saturation vapour pressure, called about a million times in a year, is a
  polynomial fit of the Goff-Gratch equation (10 C pieces from -60 to 80 C, degree 8;
  `physics/air_properties.cpp`): one `exp` instead of three and two `log10`, with a
  largest relative error of 2.2e-15, below that of the equation itself in double.
  A year runs about 6% faster. Outside that range the equation is used.
  `make vapour_pressure_fit` builds `bin/vapour_pressure_fit` (`tools/vapour_pressure_fit.cpp`),
  which makes the table of coefficients, says whether the code has it, and checks both errors.
- A new state of the integration whose value the rates depend on goes into
  `coupled_states` (`start_transient`), for its column of the Jacobian; a total that only
  accumulates does not.
- Smooth formulations integrate in fewer steps: a rate that jumps (a threshold, a switch)
  shortens the steps around it.
- A life cycle builds its animals (and their behaviour) once, one per distinct parameter
  set; the animal of the hour is a pointer, changed only when the stage or period changes.
  Each run keeps the rows of places it built last (`PlaceRows`).
- The transient run owns its loop: the integrator (`numerics/ode_solver.h`) is advanced to
  each output and environment time (`advance_to(integrator, t)`) and returns at lethal
  dehydration, where the run rehydrates the animal (`set_state`) and continues, without
  restarting.

- The model is compiled as one translation unit (`src/ectophys.cpp`): a build compiles
  each module once (about 13 s instead of 19 s for `make`), and the compiler sees every
  function at once. The runs take the same time as with separate files (measured: 2-3%
  faster for `bin/ectophys`, no difference from R); results are identical.

`Rscript tests/run_tests.R` reports the time of the year runs against the reference
times; measure before and after a change that could affect speed. The section Speed of
`paper/docs/ectophys_codebase.pdf` says how to find where the time goes.

To see where the time goes, `make PROFILER=1` builds `bin/ectophys_profile`, which runs
like `bin/ectophys` and then prints, for each block marked `TimeBlock("name")`, the time
spent in it (without and with the blocks inside it) and how often it ran
(`src/core/profiler.h`, after Casey Muratori's profiler in his course Computer Enhance).
The timer is read twice per block, which adds a few percent to the run; in every other
build the blocks compile to nothing. A frog's year with hourly output:

    skin balance          33%   solving Eq. 6 for T_s, 199062 times
    derivatives           36%   the rest of an evaluation (fluxes outside the skin balance)
    ode solver             6%   the integrator itself (steps, error control, events)
    rosenbrock jacobian    2%   (with the evaluations it makes)
    output row             6%   the fluxes and columns of the 8760 output rows
    read environment       5%   and write output 14% (command-line program only)

To look inside a block, add a `TimeBlock` around a statement, measure, and remove it again.

### Why the code uses what it uses

The code is plain data and functions, with few C++ features. What it keeps, and why:

- `std::vector` for every array: memory that frees itself, and that converts directly to
  and from R vectors. No vector is allocated in the inner loop.
- `std::string` and exceptions only in input, output and validation, never in a run:
  text options are resolved into enums once, and Rcpp turns an exception into an R error
  with its message.
- Pointers, not references, for every argument that is not a number: `const T *` to read
  it, `T *` to change it (`fluxes(&animal, &inputs, &c, ...)`), and `const char *` for text.
  The `&` at the call shows that the function receives the object itself, not a copy, and
  a pointer can say "not given" (`nullptr`, as the skin guess and the body nodes of
  `fluxes()`). The machine code is the same as with references. The callable given to a
  root finder stays a template parameter taken by reference: it is code, not data.
- `namespace ectophys`: R loads the compiled code of every package into one process; the
  namespace keeps ectophys's names from clashing with theirs.
- Templates only for the root finders (`numerics/root_finding.h`), so that the function
  whose root is sought is inlined into the search.
- `std::function` for the derivatives given to the integrator: measured at about 0.2% of a
  run. A template would put the whole integrator in a header, and a function pointer with
  a `void *` would lose the checking of types.
- `enum class` and `std::unique_ptr`: they cost nothing at run time and say what a value
  is and who owns it.
- `std::to_chars` for the CSV output, with 10 significant digits: the fastest exact
  conversion the standard library offers.
- `interpolate_conditions` (`io/environment.cpp`) through a list of members: as fast as
  a loop over the struct as an array of doubles (measured), and it needs no assumption
  about the struct's layout.

## Decisions where Tracy's paper is incomplete or inconsistent

- Eq. 19 prints the constant as 0.0214809; 214.809 is needed to reproduce Fig. 15 and
  the potentials quoted in the text.
- The core area A_c is not given; A_c = 3.1 W^(2/3) cm2 reproduces Table 3.
- The frog's specific heat is not given; the 3073 J/(kg K) of NicheMapR's ectotherm model is used.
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
- Eq. 5 prints alpha sigma (A5 R_g + A6 R_s), but R_g and R_s are fluxes and Tracy's R_s
  (Brunt) already contains sigma T_a^4: no sigma is used. The ground reflects S cos z + s,
  not S + s, and the transmitted term a4 t A4 (S + s) is a factor 1 - c + c t of every
  solar term (cover fraction c, transmissivity t).
- "Other areas" prints the upper half of the body as (A_s + A_v)/0.5, which doubles it;
  (A_s + A_v)/2 is used, and (A_s + A_v)/2 - A_v for the lower half.
- Eq. 2 prints the equilibrium flux as the potential difference times the two
  resistances; Eq. I-13 divides by them, and is used. Eq. I-13 prints exp(s)^2 where Eq. 2
  prints exp(s^2); exp(s^2) is used.

Each of Tracy's equations is written in the code twice, as printed and as evaluated,
with the differences, where it is computed.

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
- Golub, G. H. and Van Loan, C. F. (2013). Matrix Computations. 4th edition. Johns
  Hopkins University Press.
- Hairer, E. and Wanner, G. (1996). Solving Ordinary Differential Equations II: Stiff and
  Differential-Algebraic Problems. 2nd edition. Springer.
- Kooijman, S. A. L. M. (2010). Dynamic Energy Budget Theory for Metabolic Organisation.
  3rd edition. Cambridge University Press.
- Kearney, M. R. and Porter, W. P. (2017). NicheMapR - an R package for biophysical
  modelling: the microclimate model. Ecography 40: 664-674.
- Kearney, M. R. and Porter, W. P. (2020). NicheMapR - an R package for biophysical
  modelling: the ectotherm and Dynamic Energy Budget models. Ecography 43: 85-96.
- Kreith, F. (1965). Principles of Heat Transfer. International Textbook Co.
- Marques, G. M., Augustine, S., Lika, K., Pecquerie, L., Domingos, T. and Kooijman,
  S. A. L. M. (2018). The AmP project: comparing species on the basis of dynamic energy
  budget parameters. PLoS Computational Biology 14: e1006100.
- McAdams, W. H. (1954). Heat Transmission. McGraw-Hill.
- Pecquerie, L., Petitgas, P. and Kooijman, S. A. L. M. (2009). Modeling fish growth and
  reproduction in the context of the Dynamic Energy Budget theory to predict environmental
  impact on anchovy spawning duration. Journal of Sea Research 62: 93-105.
- Petzold, L. (1983). Automatic selection of methods for solving stiff and nonstiff
  systems of ordinary differential equations. SIAM Journal on Scientific and Statistical
  Computing 4: 136-148.
- Porter, W. P., Mitchell, J. W., Beckman, W. A. and DeWitt, C. B. (1973). Behavioral
  implications of mechanistic ecology. Oecologia 13: 1-54.
- Porter, W. P. and Tracy, C. R. (1984). Biophysical analyses of energetics, time-space
  utilization, and distributional limits. In Lizard Ecology, Harvard University Press.
- Press, W. H., Teukolsky, S. A., Vetterling, W. T. and Flannery, B. P. (1992). Numerical
  Recipes in C. 2nd edition. Cambridge University Press.
- Sharpe, P. J. H. and DeMichele, D. W. (1977). Reaction kinetics of poikilotherm
  development. Journal of Theoretical Biology 64: 649-670.
- Sousa, T., Domingos, T. and Kooijman, S. A. L. M. (2008). From empirical patterns to
  theory: a formal metabolic theory of life. Philosophical Transactions of the Royal
  Society B 363: 2453-2464.
- Tracy, C. R. (1976). A model of the dynamic exchanges of water and energy between a
  terrestrial amphibian and its environment. Ecological Monographs 46: 293-326.
- Tracy, C. R., Welch, W. R., Pinshow, B., Kearney, M. R. and Porter, W. P. (2016).
  Properties of air: a manual for use in biophysical ecology. 5th edition.
- Whitaker, S. (1972). Forced convection heat transfer correlations for flow in pipes,
  past flat plates, single cylinders, single spheres, and for flow in packed beds and tube
  bundles. AIChE Journal 18: 361-371.
