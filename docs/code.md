# The code

How the code is organised, how a run goes, how to add to it, how fast it is and how it is tested.
The choices behind the way it is written are in [style.md](style.md); a guide to every function
is `paper/docs/ectophys_codebase.pdf`.

## Source layout

The folders follow the model from the outside in: what the animal experiences
(`environment/`), what it is (`animal/`), how it exchanges heat and water with its
surroundings (`physics/`), how those exchanges add up to its state (`balance/`), the
properties of its body (`physiology/`), its energy budget (`deb/`) and its behaviour
(`behaviour/`); then how a run goes (`run/`), what a run is given (`parameters/`), and the
code under everything (`numerics/`, `base/`). Each file holds every formulation of its topic
(for example all body shapes in `animal/geometry.cpp`, both convection formulations in
`physics/convection.cpp`); `physics/` has one file per exchange of heat or water between the
animal and its surroundings.

| file | contents |
|---|---|
| `src/environment/conditions.*` | the conditions of a moment (`Conditions`), the environment table (from named columns: a CSV file, or given to the library), interpolation |
| `src/environment/microhabitats.*` | the environment of the surface at any shade, the water at any depth (with its profile) and retreats at soil depths, from a microclimate model output; the usual place named once (`parse_place_name`) and found in the microclimate (`place_microhabitat`, `usual_place`); a table's row as the place sees it (`table_place`); the food of each kind of place; the hour of a day and hour of the day (`hour_at`), and its light (`period_of_hour`: day, twilight, night) |
| `src/environment/microclimate_input.*` | the microclimate as named values (from the C library, or from a folder), made into a `Microclimate` and checked by one function; the folder: read (`read_microclimate_folder`, `is_microclimate_folder`) and written with its `environment.txt` (`write_microclimate_folder`, for `write_model_input()` in R and Julia) |
| `src/animal/geometry.*` | body shapes: allometric (power functions of the mass; defaults Tracy's frog, Eqs. 8-11; presets for other species), cylinder, ellipsoid; areas, lengths, silhouettes, for an orientation and a body state |
| `src/animal/animal.*` | the animal as data (`Animal`): its parameters, its body states, usual place and metabolism (`auto` resolved), the parameters and geometry of each state, recomputed when the standard mass changes, and at a table row's mass (`take_row_mass`); postures (`Posture`: an orientation and one of its body states) |
| `src/animal/body_states.*` | body states (`BodyState`, the parameter `body_states`): what a body state changes, its text read, and the animal's list (usual, those given, pressed) with the usual one (`body_state`) |
| `src/animal/life_cycle.*` | life cycles: the stages (from the energy budget) and periods of the animal; the life cycle file, read once for every front end (`read_life_cycle_file`, `life_cycle_of_file`) and the periods' selections (`set_period_selection`); each set checked (`check_life_cycle`) and the periods' hours (`resolve_periods`); the parameters of each hour, and the animals of a cycle (`LifeAnimals`); whether any set drinks; values given to every set (`read_everywhere`, `set_everywhere`) |
| `src/physics/radiation.*` | absorbed radiation Eq. 5, sky radiation; light under water (`radiation_under_water`, Beer-Lambert) and the skin's share in water |
| `src/physics/conduction.*` | core to skin and substrate to core: Tracy's hemispheres (Eqs. 6, 7) and uniform heat generation |
| `src/physics/convection.*` | convection Eqs. 14-15 (Tracy) and mixed free and forced convection by shape; convection in water |
| `src/physics/evaporation.*` | skin and eye evaporation Eq. 3, skin humidity, skin vapour below 0 C |
| `src/physics/soil_water_uptake.*` | soil water uptake Eq. 2 / Appendix I, soil hydraulics, contact radius |
| `src/physics/air_properties.*` | properties of dry and moist air, saturation vapour pressure and the vapour pressure at a humidity |
| `src/physics/water_properties.*` | properties of liquid water (the setting `water_properties`: polynomials, or reference equations), and the range of the reference ones |
| `src/physics/constants.h` | physical constants |
| `src/physics/powers.h` | small powers as multiplications and roots (`cube`, `fourth_power`, `three_halves_power`, `power_of_ten`) |
| `src/balance/skin_balance.*` | energy balance of the exposed skin Eq. 6: puts the terms together and solves for the skin temperature |
| `src/balance/heat_water_balance.*` | Tracy's model: the core balance Eq. 7, the water budget Eq. 1, the shell and limb nodes (`Fluxes`, `BodyInputs`, `StateLayout`), the drinking of the coming hour (`set_drinking_inputs`), the derivatives, steady states, the core from the skin |
| `src/physiology/metabolism_respiration.*` | metabolism (allometric, or none, where the energy budget does not give it) and respiratory heat and water loss (Tracy's M and L V (rho_l - rho_a)) |
| `src/physiology/water_potential.*` | body water potential against hydration: Tracy's Eq. 19 or specific hydration |
| `src/physiology/drinking.*` | drinking: the water to drink of every hour (always, rain, dew, hours, given; a table made with it, `table_with_drinking_water`, or a microclimate), thirst, the drinking rate |
| `src/deb/energy_budget.*` | the DEB models (the setting `deb`: the standard model, and `romoli`, with the metamorphosis climax and kappa(T)): reserve, structure, maturity, reproduction, stomach, ageing; temperature correction; egg reserve; the budget of a run (`set_up_budget`), the body's mass from it, the flows of an interval summed (`add_deb_flows`) |
| `src/deb/mass_balance.*` | the mass and heat balance of the energy budget: food, faeces, CO2, H2O, O2, nitrogenous waste, heat; in the body's units (`mass_amounts`: ml of gas, g) |
| `src/deb/reproduction.*` | breeding seasons and their cues, batches, clutches and litters |
| `src/behaviour/behaviour.*` | what the runs use of behaviour: `BehaviourRules` (made once, `make_behaviour_rules`), `BehaviourMemory`, `choose_place()` (a `Choice`: a place and a posture) and `settle_choice()`; the energy budget's plan of an hour at each kind of place (`plan_interval`); activity, foraging and spawning (`is_active`, `forages`, `can_spawn`); the choice at the start and the hours counted (`start_choice`, `count_hour`, `count_place_change`) |
| `src/behaviour/decision.*` | the decision of an hour, shared by the rule sets: the hour's state and targets (`decide_choice`, which hands it to a rule set), options as choices, their prediction (`predict_option`) and comparison, the words of an explanation |
| `src/behaviour/target_range.cpp` | the target-range rules (`behaviour_active = target_range`): the usual place, the surface (staying, postures, the shade to the edge of the range) and the water (its depths) |
| `src/behaviour/shelter.cpp` | the shelters of both rule sets (`behaviour_shelter`: first_in_range, wettest, and thresholds through `retreat_by_soil_temperature`), and a body state for dry in a retreat |
| `src/behaviour/thresholds.cpp` | the threshold rules of NicheMapR's ectotherm (`behaviour_active = thresholds`, `behaviour_shelter = thresholds`), with their steady-state prediction and soil temperatures |
| `src/run/simulation.*` | the entry points, the same for every front end: `run_simulation` (a life cycle, one animal being `single_set_cycle()`; from a table's named columns, or a microclimate) resolves the periods and picks the mode; the geometry, core-from-skin, energy budget alone (`run_energy_budget`: R's and Julia's `run_deb`, the command line's `deb`), place (`run_place_environment`) and explained-decision (`explain_decision`) calculations, each computing what output.cpp writes, and what each takes (`given_what_it_takes`) |
| `src/run/transient.*` | mode transient: the run as data (`TransientRun`) and its steps, hour by hour |
| `src/run/steady_state.*` | mode steady_state |
| `src/run/given.*` | mode given |
| `src/run/output.*` | the results in memory (`SimulationResult`: numbers, texts and dates by column, and the run information) and every column of every calculation, their names and their values (one writer per group: the place and posture, the energy budget, the geometry, ...); the result as the command line's files (`write_result_files`: the CSV and its `.info`) |
| `src/parameters/parameter_list.h` | every parameter once: its type, name, group (animal parameters, run settings, environment conditions), topic, description, default and, for a number, its range (checked where it is read) |
| `src/parameters/parameters.*` | the struct, the defaults and the table of the parameters, made from the list; `key = value` files and the parameters written as them (`describe_parameters`, `exact_value_text`) |
| `src/parameters/allowed.h` | the values a parameter may take: a number's range (`NumberRange`: `ANY`, `POSITIVE`, ...) and the keyword families (shape, convection, the energy budget's, ...), each an enum and its names |
| `src/parameters/checks.*` | whether a parameter set can run, checked once before the run, where every route starts (`check_parameters`, for each set of a life cycle by `check_life_cycle`): each value alone beyond its range (`check_each_value`, whatever the keywords: the microclimate's values, the compositions, whole numbers and lists of their own shape; also the conditions of a microclimate folder), then the values that must go together (the body's, the metabolism's, the energy budget's, the behaviour's) and the body states and usual place read |
| `src/numerics/ode_solver.*` | the integrator driven by the caller (`advance_to`, stops at events such as lethal dehydration): Dormand-Prince 5(4), Rosenbrock (Rodas4), or each by the stiffness of the moment |
| `src/numerics/root_finding.h` | Brent's method from a bracket, and the secant method from a guess (used to start each skin-temperature solution from the previous one) |
| `src/numerics/linear_algebra.h` | LU decomposition of small matrices (`lu_factorise`, `lu_solve`): the Rosenbrock stages and the minerals of the mass balance |
| `src/base/types.h` | the sized types, with short names (`f64`, `u64`, `s32`, ...), `array_count`, `F64Array`, `TextArray`, and `minimum`, `maximum`, `swap`, `first_not_below`, `sort_increasing` |
| `src/base/errors.h` | errors as values: `fail()`, `failed()`, `add_to_error()`, `take_error()` |
| `src/base/arena.h` | arenas: blocks from `malloc` given out in pieces and freed together, temporary memory, `F64List`, `copy_numbers` |
| `src/base/text.h` | text in arenas and by value: copies (`copy_text`, `copy_part`, `trimmed`, `copy_name`), comparison (`same_text`, `name_in_list`, `is_missing_text`), items and words (`split_text`, `line_words`), `TextBuilder`, `LongText` (`append_long_text`), the lists of names in messages (`names_text`) |
| `src/base/numbers.h` | reading a number from text (`parse_decimal`, on `strtod`: a decimal number that fills the text) and writing one as a `ShortText` (`number_text`, `exact_number_text`, `integer_text`, `count_text`, `decimal_text`, `degrees_text`) |
| `src/base/files.h` | files: reading one whole into memory (`read_entire_file`: at its size, or in blocks where it has none, as a pipe; a directory is an error), the lines of a text file that say something (`read_content_lines`: comments and blank lines left out); paths (`path_in_folder`, `path_beside`, `can_open_file`); writing one through a buffer (`FileWriter`) or whole (`write_entire_file`) |
| `src/base/csv.h` | CSV files: reading one into columns of numbers by name (`read_csv_columns`, `NamedColumns`; `read_csv_numbers` when every column must be numbers): the environment table, the files of a microclimate folder, the hours of a period; writing their numbers (`write_csv_number`): the output, the microclimate folder |
| `src/base/profiler.h` | the block profiler (`./build.sh profiler`, section Performance) |
| `src/base/threads.h` | work shared between threads (`run_workers`; items each done once, their failures counted, `run_items`): the command line's batch and `ectophys_run_calls`; a thread that cannot start has its work done on the calling thread, and the profiler's build works on one |
| `src/apps/main.cpp` | command-line program (CSV in, CSV out): its arguments (the calculation: a run, geometry, core_from_skin, deb, place, explain; the parameter or life cycle file, an environment table or a microclimate folder, a settings file, `key=value`), which calculation to make, and a batch of calls on threads |
| `src/apps/ectophys.h`, `src/apps/ectophys.cpp` | the model as a C library, for any language that calls C: a call takes its inputs by name (parameters, environment columns, microclimate values), runs a calculation and gives its result back by column (`./build.sh library`: `bin/libectophys.so`) |
| `src/apps/r_glue.c` | R interface on R's C API (`.Call`, no package), compiled with `ectophys.cpp` by `r/R/ectophys.R` |
| `r/` | the R package (loaded in development mode, `devtools::load_all("ectophys/r")`): `R/ectophys.R`, the R interface; `man/`, its help pages, and `NAMESPACE`, written from the comments of `R/ectophys.R` by `roxygen2::roxygenise("r")`; `DESCRIPTION`. `./build.sh rpackage` makes it self-contained, `bin/ectophys_<version>.tar.gz` (the sources of `src/` in its `src/`, compiled when it is installed, and `presets/` in `inst/presets`) |
| `julia/` | the Julia package (`] dev ectophys/julia`): `src/Ectophys.jl`, the Julia interface, the counterpart of `r/R/ectophys.R`: the same constructors and `run_model()`, on the C library through `ccall` (compiled into `.julia_cache/` when `src/` changes) |
| `src/model.h` | every declaration of the model, in order: the system headers, then every module's header, each after those it uses |
| `src/model.cpp` | the whole model as one translation unit (a unity build): `model.h`, then every module's `.cpp` |
| `tools/vapour_pressure_fit.cpp` | not part of the model: makes and checks the table of `saturation_vapour_pressure()` (`./build.sh fit`) |
| `tools/repetition_test.cpp` | not part of the model: repetition tests of reading and parsing an input file, each way run until no faster run comes, with its time, throughput and page faults (`./build.sh repetition`) |
| `tools/stress_test.cpp` | not part of the model: long runs and many runs at once of `bin/ectophys`, with their time and peak memory (`./build.sh stress`) |

A module includes nothing. `src/model.h` includes every system header and then every module's
header (its types and declarations), each after the headers it uses; `src/model.cpp` includes
`model.h` and then every module's `.cpp`. Every declaration comes before any code, so the modules
call each other in any order. The command-line program and the C library are each built as one
translation unit: `main.cpp` and `apps/ectophys.cpp` include `src/model.cpp`. A new module adds its
header to `model.h` (after those it uses) and its `.cpp` to `model.cpp`. Headers keep their include
guards, and `.clangd` reads `model.h` before each module, so that the editor sees what the build
sees. Only a platform's own system header stays in the file that chooses it (`base/profiler.h`,
`base/arena.h`). The tools of `tools/` include `model.h` and the modules they use. R
compiles `apps/ectophys.cpp` with `r_glue.c` (plain C, which sees only `ectophys.h`) into one shared
object; Julia compiles `apps/ectophys.cpp` into its own copy (`.julia_cache/`), and other languages
call `bin/libectophys.so` (`.dylib`, `.dll`) through `ectophys.h`.

### Adding a formulation

1. Add a value to its keyword family in `src/parameters/allowed.h` (`X(Shape, name)`): it makes
   the enum's value and its name, and the error message lists it. What it needs from other values
   is checked in `src/parameters/checks.cpp`.
2. Add its branch where the keyword is used, in the file of its topic (for example a new
   shape in `src/animal/geometry.cpp`, a new convection correlation in
   `src/physics/convection.cpp`, a new skin humidity in `src/physics/evaporation.cpp`). The
   compiler names every `switch` that has no case for it; a test of one value
   (`if (pars->conduction == Conduction_tracy_hemisphere)`) is found by searching for the enum.
3. Add the new name to the keyword's description in `src/parameters/parameter_list.h`. If the
   formulation needs new parameters, add each one there, one line with its type, name,
   group, topic, description, default and, for a number, its range: the struct, its defaults and the table are made from
   it, and R picks them up automatically.
4. Run `Rscript tests/run_tests.R`: the existing cases must still pass.

A new keyword family follows the same steps: a family in `allowed.h` and its value in
`parameter_list.h` (`KEYWORD(name, Type, ...)`). A new kind of place (`MicrohabitatKind`) also needs its food density: a line
`NUMBER(deb_X_<kind>, ...)` in `parameter_list.h` and a column `X(deb_X_<kind>, NAN, false)` in
`conditions.h` (its food of the hour). The compiler asks for both, and the microclimate's hourly
food and R take their names from the kinds.

## Data and functions

The model is plain data and functions that work across it. Every type is a struct with
public fields, built by a `make_...` or `read_...` function: the animal (`Animal`), the
rules of its behaviour (`BehaviourRules`), a transient run (`TransientRun`), the energy
budget's constants (`EnergyBudget`) and state (`DebState`), the environment table
(`EnvironmentTable`), the habitat (`Habitat`), the integrator (`OdeIntegrator`).
The physics, the decisions and the steps of a run are functions that take the data they
need, such as `fluxes(animal, inputs, conditions, ...)`, `choose_place(rules, memory,
animal, ...)`, `advance_energy_budget(budget, state, ...)` and `advance_to(integrator, t)`. Data shared
by several runs is only read: the habitat is one `Habitat`, and each run keeps the
conditions of the place-hours it computed last in its own `ConditionsCache`.
What the parameters fix (the animal, the rules) is kept apart from what a run changes (the
`BodyInputs` of the hour and the `BehaviourMemory`, one per run whichever the stage, the
state of the integration, read through a `StateLayout`). Several animals in one
environment, interacting, would be several runs advanced together from hour to hour (or,
in contact, one integrated system of their layouts); the section "Several animals later"
of `paper/docs/ectophys_codebase.pdf` says how.

## Performance

A year of hourly input takes 0.1-0.4 s (0.10 s for a 60 g frog, 0.14 s for a 2 g
frog, 0.11 s for a 20 g lizard with a shell, 0.38 s for a tadpole in a pond, 0.36 s for
a lizard with behaviour). Almost all the time is spent evaluating the derivatives
(about 0.4 us each, 0.05-0.6 million in a year) and, with behaviour, predicting the
options; most of an evaluation is solving the skin balance (Eq. 6) for T_s.
`Rscript tests/speed.R` times these runs and more (`solvers`: with each solver;
`accuracy`: also their error against runs with much tighter tolerances).

The tolerances of the temperatures are `solver_tolerance = 1e-3` (relative) and
`solver_tolerance_C = 1e-3` (C); that of the water is `solver_tolerance_water = 1e-4` (relative, and absolute as a fraction of the
standard mass), and full hydration is an event: a step that would carry the body past its
standard mass stops there and sets it to full (`full_hydration_events` in the run
information). Over a year without behaviour the core temperature then differs from a much
more accurate solution by about 0.005 C on average and 0.1 C at any hour; 1e-6 and
1e-5 C bring it within 0.01 C in 1.2-6 times the time.

The integrator (`numerics/ode_solver.*`, the setting `solver`) takes explicit
Dormand-Prince steps while they are limited by accuracy, and implicit Rosenbrock (Rodas4)
steps while they would be limited by stability (`"automatic"`, the default): an explicit
step must stay below about 3.3 times the shortest time constant of the body, which a
small or wet body, a thin shell or a body in water makes short. Every 15 explicit steps
the stiffness h |lambda| is estimated from the Jacobian; the run goes implicit above 3,
and back when explicit steps would cover the time with fewer evaluations. `"dormand_prince"`
and `"rosenbrock"` use one method throughout. An event (full hydration, lethal dehydration)
is located inside the step by the Illinois method, with trial steps of shorter length from
the start of the step; each trial is under the error control of the step, and a trial that
fails it (an explicit step through a stiff stretch, as drinking near full hydration) rejects
the whole step, which is retried shorter. The run information reports
`steps_accepted`, `steps_rejected`, `evaluations` and `steps_rosenbrock`.

The code follows a few rules so that it stays fast; keep them when changing it:

- Nothing is computed twice in an evaluation. The keywords are read once into enums, when
  they are set (`parameters/allowed.h`); the air properties of the moment are computed once
  (`AirState`, `physics/air_properties.h`) and shared by convection, evaporation,
  radiation and respiration; the parts of Eq. 6 that do not depend on T_s are prepared
  once per solution (`skin_balance_terms`).
- What the conditions and the posture alone set (the air, the radiation absorbed, the
  convection inputs: `ConditionsTerms`, `conditions_terms()`) is built once for conditions
  that come back, and passed to `fluxes()`: once per steady-state search, once for the two
  balances of a prediction, and in a transient run once per time (the last stages of a step
  and the columns of a Jacobian fall at the same time). A decision of behaviour reuses an
  option it already predicted (`OptionSearch`), and the time search starts from the
  interval found last (`find_time_interval`). Only what depends on T_s goes into
  `evaluate_skin_balance`, which runs 3-4 times per evaluation.
- Every root search starts from the last solution: the skin balance from the previous
  T_s and the slope of the balance there (`find_root_secant`, a first Newton step), a
  steady state from the body temperature of the hour before; the balance at the root is
  not evaluated again.
- The root finder calls the balance through a pointer, one indirect call per evaluation
  (`numerics/root_finding.h`); what the balance calls is inlined into it
  (`evaluate_skin_balance` is forced inline, `evaporation()` is in `physics/evaporation.h`).
- No memory is allocated and no strings are compared in the inner loop.
- The saturation vapour pressure, called about a million times in a year, is a
  polynomial fit of the Goff-Gratch equation (10 C pieces from -60 to 80 C, degree 8;
  `physics/air_properties.cpp`): one `exp` instead of three and two `log10`, with a
  largest relative error of 2.2e-15, below that of the equation itself in double.
  A year runs about 6% faster. Outside that range the equation is used.
- Small powers are multiplications and roots (`physics/powers.h`): T^4 as two squarings,
  T^3 and L^3 as products, x^1.5 as `x * sqrt(x)`, Ra^(1/4) as `sqrt(sqrt(Ra))`,
  Re^(2/3) as `cbrt(Re * Re)`, 10^x as `exp(x ln 10)`. A year runs about 5% faster. The
  results move within the solver's tolerance (up to 1e-4 C in the open, a few hundredths of
  a degree where behaviour is on a threshold); in every comparison with Tracy, NicheMapR
  and the field data the biases moved by at most 0.0015 C and the RMSEs by 0.0001 C.
  `./build.sh fit` builds `bin/vapour_pressure_fit` (`tools/vapour_pressure_fit.cpp`),
  which makes the table of coefficients, says whether the code has it, and checks both errors.
- A new state of the integration whose value the rates depend on goes into
  `coupled_states` (`set_up_transient_run`), for its column of the Jacobian; a total that only
  accumulates does not.
- Smooth formulations integrate in fewer steps: a rate that jumps (a threshold, a switch)
  shortens the steps around it.
- A life cycle builds its animals (and their behaviour) once, one per distinct parameter
  set; the animal of the hour is a pointer, changed only when the stage or period changes.
  Each run keeps the conditions of the place-hours it computed last (`ConditionsCache`); the
  air pressure at the elevation is computed once per microclimate.
- The transient run owns its loop: the integrator (`numerics/ode_solver.h`) is advanced to
  each output and environment time (`advance_to(integrator, t)`) and returns at lethal
  dehydration, where the run rehydrates the animal (`set_state`) and continues, without
  restarting.

- The model is compiled as one translation unit (`src/model.cpp`): a build compiles
  each module once (when measured, about 13 s instead of 19 s), and the compiler sees every
  function at once. The runs take the same time as with separate files (measured: 2-3%
  faster for `bin/ectophys`, no difference from R); results are identical.

`Rscript tests/run_tests.R` reports the time of the year runs against the reference
times; measure before and after a change that could affect speed. The section Speed of
`paper/docs/ectophys_codebase.pdf` says how to find where the time goes.

To see where the time goes, `./build.sh profiler` builds `bin/ectophys_profile`, which runs
like `bin/ectophys` and then prints, for each block marked `TimeBlock("name")`, the time
spent in it (without and with the blocks inside it) and how often it ran
(`src/base/profiler.h`).
The timer is read twice per block, which adds a few percent to the run; in every other
build the blocks compile to nothing. A frog's year with hourly output
(`on_lethal_dehydration=rehydrate`, 120 ms):

    skin balance          31%   solving Eq. 6 for T_s, 178911 times
    derivatives           34%   the rest of an evaluation (fluxes outside the skin balance),
                                170151 evaluations
    ode solver             6%   the integrator itself (steps, error control, events)
    rosenbrock jacobian    2%   (with the evaluations it makes)
    output row             6%   the fluxes and columns of the 8760 output rows
    read environment       6%   and write output 18% (command-line program only; nearly all
                                of it the reading and writing of the numbers, std::from_chars
                                and std::to_chars)

To look inside a block, add a `TimeBlock` around a statement, measure, and remove it again.

The C math functions (measured 2026-11-04 by calling each twice, which leaves the results and
the steps unchanged, on a year in the open with daily output): together 18% of a frog's year
(17.7 ms of 96 ms) and 24% of a lizard's (24.4 of 102 ms); `pow` 7.5% and 6.4%, `exp` 4%,
`cbrt` 3.8% and 9.4% (the lizard's mixed convection, `cbrt(Nu_free^3 + Nu_forced^3)`), `cos`
1%. A frog's year calls `exp` 2.1 million times, `pow` 1.2 million and `cbrt` 0.4 million,
most of them once per skin balance; glibc takes 2-9 ns for `exp`, 8-23 ns for `pow` and
`cbrt` (independent and chained calls). `-fno-math-errno` gives identical results and no gain.

Where a year goes, sampled at -O3 (2026-11-04, every 20-50 us, with the source line of each
sample; the R runs of `tests/speed.R`):
- without behaviour (frog, lizard): the derivatives 80-84%, in them the skin balance 39-51%
  (four evaluations of Eq. 6 per solve; the lizard's mixed convection and Kelvin humidity call
  `cbrt`, `pow` and `exp` at each), libm 22-40%, `interpolate_conditions` 4%;
- 24% of the integrator's steps were rejected, nearly all (94-97% for the frog and the
  lizard) the first step after an hour, which started with the step of the hour before; that
  step is now halved (docs/style.md, Speed decisions);
- with behaviour (R): choosing the place 27-53% (its predictions), and the conditions of the
  places 11-17% (`conditions_at`: a linear search of the 64 kept rows, `cached_conditions` 6-9%; rows
  built through named values and a `std::map` of the column names, `conditions_of_place` 3-6%; the
  interpolation 4-5%), work that does not change the results; now 8-9%, with the rows found by
  their hours and built without names (docs/style.md);
- the newt (stiff): Rosenbrock steps 33%, its finite-difference Jacobian 9%;
- R's own compiler flags (-O2 and its hardening) cost 1% at most; the conversion of the
  results to R 0.3%.

## Tests

    Rscript tests/run_tests.R

runs 134 reference cases (every preset, mode and calculation, every value of every keyword, a retreat,
body states (postures, a colour change, a cocoon), behaviour transient and at steady state, the energy
budget alone and coupled, ponds with a water column (the pond of a run of aquaclim,
`tests/data/madison_pond.csv`, made by `tests/make_pond.R`), a drying pond, and life cycles with
stages, a breeding period and daily periods, batch buffers in seasons set by days, solstices and a temperature cue, and viviparous lizards; the
environments are stored in `tests/data/`, so NicheMapR is not needed). It compares them
with `tests/reference/` to a relative tolerance of 1e-12, checks the parameter table, and
reports the run time of year-long runs. `tests/make_reference.R` rewrites the references;
run it only when a change of results is intended.

    ./build.sh stress && bin/stress_test [YEARS] [MICROCLIMATE_FOLDER]

runs long runs (1, 10 and YEARS years, 30 by default, of a table and of a microclimate folder,
made from a year of Madison and deleted after) and 16 runs at once on 1, 4 and every thread, and
reports the time and peak memory of each, with the memory added per year: it should grow with
the years and the workers only as the data held (about 10 MB a year with behaviour, 8 without).
`./build.sh repetition` builds the repetition test of reading and parsing an input file
(`bin/repetition_test FILE`). Leaks: the sanitizer build (`./build.sh debug`) run on every mode,
calculation and error path, and `./build.sh library_test` for the library.
