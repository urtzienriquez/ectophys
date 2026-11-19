# How the code is written

ectophys is plain data and functions, in C++17 that uses few C++ features. Each choice below was
made for a reason, most often measured, and the measurements are given where they decided. Keep
them when changing the code; [code.md](code.md) says where everything is, and its section
Performance gives the rules that keep the model fast.

## Writing code

- Write the calls first: the code that will use a function or struct, written as it should read,
  before the function itself. What the function needs, and what it should return, follows from
  them.
- Make code usable before reusable. A case is written out where it happens; a function or a
  struct is made from it when the same code appears a second time, not before, from what the
  two have in common. A struct gathers what several pieces of code need at once (the locals of a
  calculation that are passed around together), not a thing designed ahead of its uses.
- A function made of others stays replaceable by them: a higher-level call is a few lower-level
  calls (`advance_budget_step` is `update_breeding_season`, `advance_energy_budget` and `spawn`),
  and those stay available for the case it does not fit.
- Judge a choice by its whole cost, the writing, reading, changing and running of the code, not
  by how it looks: a little ugliness is accepted when the alternatives are worse.
- Know what each choice asks of the machine. A program is slow by the instructions it wastes,
  by work that waits on the result before it (a chain of dependent operations), by doing one
  value at a time where several could be done at once, by data that does not fit the caches, and
  by cores left idle. Data that is used together lies together, in plain arrays of plain structs;
  a table indexed by a kind replaces a branch per kind where it can; lookups of one list in
  another are made once (ids turned into pointers or indices first), not inside a loop.
- Understand a problem before fixing it: a change that makes a symptom go away is not a fix until
  the cause is known. Leave the code at least as sound as it was found.
- Check the limits of how code will be used rather than assume them: what is fine for one year
  or one run multiplies with the years of a run and with the runs at once (memory per year, per
  worker), and a debug build or another front end may go further than the usual case.

## Data and functions

- Every type is a struct with public fields, built by a function named `make_...`, `read_...` or
  `default_...` (`make_animal()`, `read_csv_columns()`, `default_parameters()`). The work
  is done by functions that take the data they need, `fluxes(&animal, &inputs, &conditions, ...)`;
  no struct has a member function.
- What the parameters fix (the animal, its behaviour rules, the energy budget's constants) is
  kept apart from what a run changes (its state, the inputs of the hour, the memory of
  behaviour). Data shared by several runs is only read.
- A run is one struct (`TransientRun`) in the frame of the function that runs it, with the
  energy budget as a value in it and its animals (with their behaviour rules) in the run's
  arena. Nothing is allocated on its own or owned through a pointer (no `new`, `delete` or
  `std::unique_ptr`), and the end of the run frees its arena whole.
- A name says what the thing holds, and a field does not repeat the name of what holds it: no
  `found->values.values[i]` or `value->value`. The items of an array are named for what they are
  (`F64Array::numbers`, `TextArray::texts`, `KeywordArray::keywords`). A list inside a struct is
  named for its role (`NamedColumn::list`, `SimulationResult::cells`), a pointer to a member of `Conditions` is a
  `conditions_member`, and a pointer to a container is named for what it is (`given`, `cache`,
  `list`, `compound`), not after the container's own field (`columns->columns`, `rows->rows`).
- Parameters and locals are named for what they are, the same in the declaration and the
  definition, not by one letter: `budget`, `decision`, `hour_state`, and `pars` for
  the parameters (a struct field keeps `parameters`). A symmetric
  pair stays `a` and `b`, and the state of an integration `y`. A symbol of a cited equation or
  algorithm keeps its letter, so that the code can be read against the source: Brent's `a` to
  `e`, the step `h` of an integrator, DEB's `e` and `g`, Tracy's `k` and `J`, the indices `c`,
  `h`, `o`, `n` of a chemical composition.
- The names the user writes and reads (parameters, settings, environment conditions, the columns
  of tables and outputs) carry their unit like any other quantity (`standard_mass_g`,
  `drinking_rate_per_h`, `uptake_conductance_warm_kg_s_per_m4`). The exception is the
  parameters of the energy budget, `deb_` plus their symbol in Add-my-Pet, in its units, so
  that an entry maps one to one.
- A quantity is named as the columns are, quantity then place then unit (`temperature_air_C`,
  `humidity_skin_percent`, `vapour_density_air_kg_m3`), and a field with a unit carries it
  (`total_area_m2`, `characteristic_length_m`, `core_to_skin_conductance_W_K`).
- A unit is the unit above the line, then those below it: `W_m2` is W/m2, `J_kg_K` J/(kg K),
  `g_kg_s` g/(kg s). When there is not exactly one unit above the line, `per` marks the line:
  `hazard_per_d` (1/d), `expansion_per_K`, `soil_conductivity_kg_s_per_m3` (kg s/m3). Names are
  written in full, the columns too (`day_of_year`, not `doy`).
- A count is `..._count` (`depth_count`, `refill_count`), a bound `max_...` (`max_ode_states`).
- A function that answers yes or no reads as a question: `is_`, `has_`, `can_`, or a verb in
  the third person (`is_better`, `meets_targets`, `forages`, `cycle_changes`).
- A name at file scope is seen by the whole program (the unity build), so it names its topic
  (`DebVariable`, `OptionSearch`, `advance_energy_budget`, `deb_masses`), and one name does not
  serve two meanings: `run_core_from_skin` is the calculation, `core_from_skin` the equation; a
  `Microhabitat` is called `microhabitat`, a `Place` `place`.
- A field keeps the name of the input it holds even where another word would be clearer
  (`water_depth_cm` of the microclimate, `body_state`, the fields of `BodyState`), so that it
  can be traced to what the user wrote.

## Types and the C library

- The sized types have short names (`base/types.h`, on `<stdint.h>`): `f64` for every quantity,
  `u64` for indices and counts, `s32` and `s64` for signed integers, `u8` for bytes; `main`
  keeps `int`. The size of a value is part of what it means and of what it costs.
- `bool` for truth values. 32-bit truth values were tried: a year ran 0.6% slower, because the
  structs read at every evaluation grow.
- Casts are written as in C, `(f64)count`.
- The C library through its C headers (`<math.h>`, `<stdio.h>`, `<string.h>`), its functions
  without `std::` (`sqrt`, `isnan`, `fprintf`), and `NAN` and `INFINITY` for the special values.
  The machine code is the same as with `<cmath>`. Of the C++ library the model keeps only
  `<charconv>`, for the numbers of the CSV files, and `<thread>`, for many runs at once
  (section The C++ that stays).
- The small functions that replace `<algorithm>` are in `base/types.h`: `minimum` and `maximum`
  (for f64, s32 and u64; they compare as `std::min` and `std::max` do, so a NaN gives the same
  result), `swap`, `first_not_below` (a bisection, as `std::lower_bound`) and `sort_increasing`
  (a heap sort: the times of a run are two sorted lists one after the other, which an insertion
  sort would take in n^2). Copies are `memcpy`, fills are loops.
- No `std::pair`: two values that go together are a struct with named fields (`NamedColumn`,
  `InfoItem`).
- Text is written with `snprintf` (`number_text`, `%.10g`, and `integer_text` in
  `base/numbers.h`, returned as a `ShortText`; `append_format` into a `TextBuilder`) and split
  into arena lists by `split_text` (`base/text.h`, with the rules of `std::getline`); no
  streams. The profiler reads the system's monotonic clock (`clock_gettime`), not `<chrono>`.

## Functions, files and the build

- The command-line program and the C library are one translation unit each: `src/apps/main.cpp`
  and `src/apps/ectophys.cpp` include `src/model.cpp`, which includes every module (a unity
  build): `src/model.h`, every declaration in order, then every module's code. A build compiles
  each module once (13 s instead of 19 s when measured) and the compiler sees every function at
  once; the runs take the same time or less.
- Each file holds one topic, its row in `docs/code.md` (Source layout), in the folder of its
  topic and in the order of that table, from the environment to the behaviour: everything of the
  topic is in that file, and nothing of another topic. A process's logic stays in its own file:
  the run modes in `run/` only put the topics together, hour by hour, and `run/output.cpp` writes
  the columns (the calculations compute their values, output.cpp names and writes them). A rule
  used in two places is one function, in the file of its topic (`within_voluntary_limits` for
  `is_active` and `forages`; `set_drinking_inputs` for every run mode; `read_life_cycle_file` for
  the command line and the library); where two places only seem to share a rule, the difference
  is an argument that says why (`water_integrated`: steady state and mode given never refill).
- Every function is `static`, in the file of its topic, whoever uses it: the front ends
  (`apps/main.cpp`, `apps/ectophys.cpp`) hold only what is theirs (reading the arguments, the
  calls of the library). A function of a topic that only one front end uses is `inline`, since
  an unused `static` function draws the compiler's warning: `write_microclimate_folder` and
  `exact_value_text` and `copy_numbers` (the library's), `is_microclimate_folder` and
  `life_cycle_of_file` (the command line's),
  `print_profile` (the profiler's), and the small helpers of `base/types.h` (`minimum`,
  `maximum`, ...), which not every file uses. No namespaces: the shared library is built with
  `-fvisibility=hidden` and shows only the functions of `ectophys.h` (`ECTOPHYS_API`), so no
  name can clash with another library loaded beside it.
- A header declares what other files use (the module's interface), in the order of its `.cpp`;
  a function used only in its own file has no declaration, and its comment is at its definition.
- The code reads in one direction: every name is defined before the first file that uses it, in
  the order of `src/model.h` (and, in a file, before its first use), so that a reader never has to
  look ahead or elsewhere to know what a name is. A name an X-macro list uses is defined in an
  earlier file (the ranges and keyword families of `parameter_list.h`, in `parameters/allowed.h`);
  only the list's own macros (`NUMBER`, ...) are defined by the files that include it.
- Includes: a module includes nothing. Every system header and every module's header is in
  `src/model.h`, a header after those it uses; every module's code is in `src/model.cpp`, after
  `model.h`. Only a platform's own system header stays in the file that chooses it, inside its
  `#if`, and an X-macro list is included where it is expanded (`parameter_list.h`). Headers keep
  their include guards; `.clangd` reads `model.h` before each module and hides only the warnings
  the unity build makes when a file is read alone.
- `build.sh` builds the command line (`./build.sh`), the C library (`library`), the profiler
  build (`profiler`), the debug build (`debug`: unoptimised, asserts, the address and
  undefined-behaviour sanitizers), the test of the library (`library_test`) and the tool of
  `tools/` (`fit`, `repetition`, `stress`); R builds its own with `R CMD SHLIB`. Code that serves the model
  without being part of it (a tool with its own `main`, the tests) stays out of `src/`, which R
  watches to know when to recompile.

## One interface for every language

- Every language reaches the model through one C interface, `src/apps/ectophys.h`: plain C
  types (`double`, `uint64_t`, `const char *`), an opaque `EctophysCall` that owns the arena of
  the call, and functions named `ectophys_...`. R's interface (`src/apps/r_glue.c`) is plain C
  on R's own API and sees nothing but `ectophys.h`, as Julia's `ccall` does: what R can do, any
  language can.
- Inputs are given by name (`ectophys_parameter(call, "standard_mass_g", "8")`,
  `ectophys_environment_column`, `ectophys_microclimate`), so that no struct of the model is part
  of the interface and a new parameter, column or value of the microclimate changes no function
  and no caller. Unknown names of columns are skipped, as in the CSV files; an unknown name of
  the microclimate or an unknown parameter is an error.
- What is given is copied into the call, and what is checked against something else (the hours
  of a microclimate, the columns a mode needs) is checked when a calculation uses it, with the
  messages the command line gives.
- Every function returns 0, or 1 on an error; the first error stays in the call
  (`ectophys_error`). Results are read by column (`ectophys_result_numbers` copies a column into
  the caller's array), texts stay until `ectophys_end`.
- The glue of a language translates and does nothing else: it turns the language's objects into
  the library's inputs (a NicheMapR micro output, the pond's tables and a data frame into the
  values and columns of a call; a list of animals into calls) and the results back. What the model
  decides is the library's, so that every language gets the same: reading files (parameter, life
  cycle and microclimate files), the defaults, which calculation runs and how (`run_deb` is
  `ectophys_run_deb`), the checks and their messages. A check stays in the glue only where it is
  about the language's own objects (the kind of an environment object, an argument converted to
  a C type).

## Zero is the default

- A struct set to `{}` is valid; locals of struct type are written `T x = {}` (or `T x = {...}`).
  Where another value is the default, the code that makes the struct gives it
  (`default_parameters()`, `default_solver_options()`, `no_skin_guess`); structs have no default
  member initialisers. The parameters' defaults are in their one list (`parameters/parameter_list.h`).
- Six locals of the inner loop are not zeroed, each with a comment saying so: `Fluxes result` and
  `limb_inputs` and `water_inputs` in `fluxes()` (`balance/heat_water_balance.cpp`), and `balance`,
  `recent[3]` and `result` in the skin balance (`balance/skin_balance.cpp`). Zeroing them cost
  about 6% of a lizard's year (measured, by file). Every field they hold is set before it is
  read.

## Arrays and tables

- An array is a pointer and a count. Its memory is an arena (section Memory) when its size is
  known only when the program runs (`F64Array` and `TextArray` in `base/types.h`: the columns of
  a microclimate, the rows and times of an environment table, a list parameter), or the
  struct that holds it when it has a natural bound: then it is a fixed array and its count
  (`Parameters stages[Stage_count]`, `BodyState states[max_body_states]`, the states of the
  integrator, `max_ode_states = 16`). A bound is checked where the array is filled, with an
  error that names it (`body_states: at most 14 states`). No `std::vector`, no `std::array`.
- An array that grows while it is filled is an `F64List` (values, count, capacity): when full,
  its values move to an array twice as long in the same arena (the rows of a result, a column
  read from a CSV file, the times of the events). No temporary memory may be taken in that arena
  while it grows.
- A table of values by depth and hour is one array (`DepthTable`, depth after depth, as R
  stores a matrix); the geometries of an animal are one array, one per body state.
- Constant tables are plain `const` arrays at file scope, made before `main` (the environment's
  `column_definitions`, the keyword names), not `static const` or function-local statics; a table of
  names is searched by its names (`same_text`), not kept in a map. The length of an array is
  `array_count(a)` (`base/types.h`), never `sizeof a / sizeof a[0]` written out.
- What is known about a parameter is written once, on its line of `parameters/parameter_list.h`:
  type (the macro), name, group (`"animal_parameters"`, `"run_settings"` or
  `"environment_conditions"`), topic, description, default and, for a number, its range (`POSITIVE`,
  `FRACTION`, `RANGE(...)`, ..., checked where the value is read). The struct, the setters and getters,
  the table (`entry_table`, which `parameter_group()` reads) and the defaults are made from it; no
  other list of names keeps a fact about the parameters. A group is whose parameter it is; "kind"
  names kinds of things in the model (`MicrohabitatKind`, `CueKind`).
- Arrays that go together by position (values and their names) are made from one X list, never
  written side by side by hand (`parameter_ranges` in `parameters/checks.cpp`: each member
  and the name its error gives, from one macro, `POSITIVE(name)`).
- A struct and a table with a line for each of its members are made from one X list
  (`CONDITIONS_COLUMNS(X)` in `environment/conditions.h`: the members of `Conditions` and
  `column_definitions`, with each column's default and whether it is required), so that a member
  cannot be added without its column. Every column is named as its member, so the list says
  each name once.

## Keywords

- Every choice of formulation or rule is a value of type keyword (or keywords, several of them):
  a word of a fixed list, `X(Shape, cylinder)`, from which `KEYWORD_FAMILY` makes the enum
  (`Shape_cylinder`, ..., `Shape_count`) and its names (`Shape_names[]`), so that a value and its
  name cannot get out of step. The families are in `parameters/allowed.h`, the energy budget's
  too; the stages of a life cycle and the calculations of the command line are families as well.
- A value of type keyword holds its enum in `Parameters` from the moment it is read
  (`KEYWORD(shape, Shape, ...)` in `parameters/parameter_list.h`): a word not in the list fails
  there, with the words allowed and, from a file, its line. One of type keywords holds a
  `KeywordArray` (`base/types.h`, `has_keyword`), like `F64Array` and `TextArray`. The model reads `pars->shape`, never text, and switches on enums.
  A family is named after its parameter (`soil_hydraulics`: `SoilHydraulics`; a list in the
  singular, `refuges`: `Refuge`); where that name is taken, a comment says why it differs
  (`IntegrationMethod`, the integrator's word for the setting `solver`).
- Whether a parameter set can run is checked once, before the run, by `check_parameters()`
  (`parameters/checks.cpp`): each value alone first (`check_each_value()`), then the values that
  must go together and the texts read with the whole set (the body states, the usual place, which
  `make_animal()` keeps). Only what needs the environment (the microclimate's depths, the pond,
  the hours) is checked where the environment is. A new keyword is a value in its family and a
  case.
- A `switch` on an enum lists every value and has no `default`, so that `-Wall` names a value
  that has no case. A case that cannot happen (`MicrohabitatKind_count`, a value the callers
  exclude) is listed too, with `assert(false && "...")` and the same result as before, so that
  the debug build stops there and the release builds carry on.
- A kind and its data are one struct: a tag beside the fields of every kind (`Microhabitat`,
  `Cue`, `Place`), dispatched with a `switch` on the tag. The fields are few and small, so there
  is no `union`: a read of its wrong member would go unnoticed.
- What a value carries as data (a name, a parameter, a column) is a table made from its family's
  list and indexed by the value (`deb_X_of_kind`, `hours_names`): a new value needs no code there.
  What it does differently is a `switch` once the family has three values; a test of one value
  (`appendages == Appendages_limbs`) stays an `if`, until a new value must be told apart there.

## Arguments

- Pointers, not references, for every argument that is not a number: `const T *` to read it,
  `T *` to change it, `const char *` for text. The `&` at the call shows that the function gets
  the object itself, not a copy, and a pointer can say "not given" (`0`, as in C; no
  `nullptr`). The machine code is the same as with references.
- No references anywhere else either: a name for a part of something is a pointer to it
  (`const Parameters *pars = parameters_in(animal, posture);`, `f64 *h = &integrator->step;`),
  so that `->` and `*` show at every use that the value lives elsewhere.
- Loops count: `for (u64 i = 0; i < count; ++i)`, with the element named at the top of the body
  where it helps (`const BodyState *state = &states[i];`), never `for (x : xs)`. A list written
  in place is a local array (`const s64 nodes[] = {...}`) counted with `array_count()`
  (`base/types.h`).
- A function that another calls back (the function of a root finder, the derivatives and the
  stop condition of the integrator) is a pointer to a named function and a `void *` to a
  struct of what it needs (`RootFunction`, `DerivativeFunction`). The compiler keeps one copy
  of each root finder, which calls its function through the pointer (checked with `nm` at
  `-O3`): an indirect call of about a nanosecond per evaluation, nothing measurable against the
  work of an evaluation. A template would make a copy per function, at the price of the
  template.
- No templates, lambdas, `auto` or `std::function`. The parameters' setters and getters are
  named functions generated from their list; the output columns go through a `ColumnSink`
  (names for the header, values for a row), one `add_column` per column.

## Errors

- Errors are values, not exceptions (`base/errors.h`). A function that finds one records it with
  `fail()` and returns a zero value, which the code after it can use; only the first error is
  kept. `fail()` and `add_to_error()` write their message as `printf` does
  (`fail("%s: %s is not field=value", name, word)`), into one buffer of 2048 characters (the
  longest message is about 250); the compiler checks each format against its values. The code checks `failed()` once at the end of each phase (the inputs, the start
  of a run, each hour, the run) and where a zero value could not be used (an index, the start of
  an integration), not after every call.
- Setup validates what the runs read every hour, so that the hours cannot fail on their inputs:
  every value read from text is a finite decimal number (`inf` only where the default is
  infinite), every hourly vector and soil table from R has one value per hour (and per depth),
  each environment column is given once, no line of an environment CSV has more fields than its
  header (a decimal comma would shift the columns after it), and a value that divides (a mass, a depth, a specific
  heat) is positive. The inner loop has no checks: the integrator looks once after each trial
  step, and takes an error there as a reason to shorten the step.
- A NaN is never taken as an answer: the root finders fail when the function is not a number
  (a bracket with a NaN is no bracket), and range checks are written `!(x >= a && x <= b)`, so
  that a NaN fails them.
- `fail()` is marked cold, so the paths to it stay out of the way of the code that runs; the
  state of the errors is one per thread, so that runs on two threads keep their errors apart.
- Errors reach `main`, which prints them, and the C library, which keeps them in the call:
  each of its functions clears the state of the thread at its start (`enter_call()`), and at
  its end takes an error out with `take_error()` into the call, whose later functions then do
  nothing and return 1. `main` takes the error out with `take_error()` and prints it (a batch,
  for each call that failed, with its line); the R interface raises the call's
  error as an R error, after it has ended the call. Nothing throws or catches.
- Asserts check the code's own invariants (sizes, brackets, interpolation weights); the
  release builds compile them out (the command line's with `-DNDEBUG`, and R's, whose compiler
  flags define it), the debug build keeps them. An assert must stay cheap: no search, no
  allocation.

## Memory

- Memory comes from arenas (`base/arena.h`): blocks of at least 1 MiB taken from `malloc` as
  they are needed, given out in pieces and given back together by `free_arena()`. Nothing is
  freed piece by piece, and no other code calls `malloc` or `free`.
- Three lifetimes, each an arena: the call (`main`, or one call of the C library: the parameters' texts and
  lists, the environment, the microclimate, the result, which outlives the run), the run
  (made by `run_in_mode` for `run_transient` and `run_steady_state`: its animals, its targets and times; the integrator and
  behaviour hold a pointer to it), and temporary memory inside the run (a decision of
  behaviour), taken with `begin_temporary_memory()` and given back at its end. What has a
  fixed largest size needs no arena: the integrator's matrix and stages are arrays of
  `max_ode_states`. The texts and lists of the defaults are in a permanent arena, read once
  when the program starts.
- Whoever makes an arena frees it at its one exit: a function that owns one is a wrapper around
  an inner function that takes it (`run_in_mode` and the run of each mode, `main` and `run_call`), so
  that no early return leaks. A call of the C library is in its own arena, freed whole by
  `ectophys_end()`; the R interface holds each call in an external pointer whose finalizer ends
  it, so that an R error while the results are made (out of memory) cannot leak it. The
  sanitizer build reports any block not given back (`./build.sh library_test` for the library).
- In the sanitizer build an arena poisons what it has not given out: a gap after each piece, the
  rest of a block, the memory a temporary region gave back and the old array of a list that grew.
  A read past a piece or into memory given back is reported, as with `malloc`; the release
  builds have no gap and the same layout as before.
- Memory is reused where it can be rather than taken anew: the first touch of new memory costs
  the system a page fault per page, so data needed only for a moment (the text of a file being
  read, a buffer for writing) is in temporary memory or a buffer used again, and only what is
  kept is taken from the arena of its lifetime.
- Memory that outlives a temporary region is not taken inside it from the same arena: the steps
  of an explanation of behaviour are in the call's arena (`ectophys_explain_behaviour`), the
  decision's temporary memory in an arena of its own.
- The rows of a result are one array (`SimulationResult::cells`), written into directly; the
  command line writes its CSV through one buffer of 256 KiB, written out when full (the texts of
  a row's cells in temporary memory). A file is read whole into an arena (`base/files.h`), ended
  by a 0, and then gone through with pointers; a CSV file's text is in an arena of its own, given
  back once its numbers are read, and its columns are one block, column after column, so that a
  file of the microclimate's soil is its table without a copy (`base/csv.h`). Measured on 30-year
  runs, this took a run with behaviour from 1050 to 325 MB and one from a table from 413 to 241
  MB, at the same speed.
- Text is `const char *`: a text of the code (column names, keyword names, the stop reason), or a
  copy in an arena (`copy_text`, `copy_part`, `split_text`). A text built piece by piece is a
  `TextBuilder` in an arena; a short text needed for a moment is a struct returned by value,
  `ShortText` (a number, 32 characters) or `LongText` (1024: a list of names, a place described),
  passed on as `number_text(x).chars`. Names given in the parameters that structs keep (a body
  state, a period) are `char name[64]`. Texts are compared with `same_text`, never with `==`.

## Speed decisions that were measured

- The saturation vapour pressure is a polynomial fit of the Goff-Gratch equation (relative
  error 2.2e-15, below the equation's own in double), about 6% of a year.
- Small powers are multiplications and roots (`physics/powers.h`), about 5% of a year.
- `evaporation()` is defined in its header (`physics/evaporation.h`): it is evaluated at every
  step of the skin-temperature solver, where a call into another file cost about 2% of a run
  (before the unity build).
- `evaluate_skin_balance` is forced inline: after the files changed, the compiler stopped
  inlining it, which cost 8% of the skin balance.
- The numbers of the CSV files are read with `std::from_chars` and written with `std::to_chars`,
  the fastest exact conversions there are: with `strtod` and `snprintf` a frog's year on the
  command line took 31.4 ms instead of 20.5 ms and a lizard's 80.7 ms instead of 61.3 ms (about
  half for reading the environment, half for writing the output). Messages and the run
  information, written once, use `snprintf`.
- `interpolate_conditions` goes through a list of pointers to the members of `Conditions`, and
  assumes nothing about the layout; as an array of doubles it was 1-2.5% faster (measured
  2026-11-04), not taken for now.
- The conditions of a place (`environment/microhabitats.cpp`) are written into a `Conditions`
  directly, member by member, from the defaults of the table made once (a list of named values,
  and before that a map of strings, were built first and then read: 1-2.5% of a year with
  behaviour, 2026-11-12). The 64 place-hours kept by a run are found by their hours, kept in an
  array of their own, and then their places, never by reading the conditions. Together: years
  with behaviour 7-13% faster, identical results.
- The first step after a target (an hour) of an explicit step (Dormand-Prince) is half the
  step of the hour before, when that would not reach the target anyway: the inputs change
  their slope at the hour, and 64% of those first steps were rejected (94-97% of all the
  rejections of a frog's and a lizard's year). Years 3-12% faster, the error against
  tolerances a million times tighter the same or smaller (`tests/speed.R accuracy`).

## Formatting and comments

- Every file is formatted with clang-format: Microsoft style, Allman braces, 120 columns, `SortIncludes: Never` (the include order above
  is kept by hand), `IndentCaseLabels: true`, `InsertBraces: true`.
  A table laid out to be read is kept between `// clang-format off` and `// clang-format on`.
- Every body is in braces, even of one line: of `if`, `else`, `for` and `while` (clang-format
  adds them), and of each `case` of a switch, from its labels to its `break` or `return`
  (clang-format does not add these: write them).
- Comments say why, and where a number comes from. Each published equation is written in the
  code as printed and as evaluated, with the differences; sources are cited where they are used.
  British spelling.
- The help of a public function is the comment above it: roxygen (`#'`, with `@param`,
  `@return` and `@export`) in `r/R/ectophys.R`, a docstring in `julia/src/Ectophys.jl`. The R
  package's `man/` and `NAMESPACE` are written from those comments by
  `roxygen2::roxygenise("r")`, run again after a comment changes; they are never edited by
  hand. Internal functions (names starting with a dot in R) keep plain `#` comments.

## Changing the code

- A change that reorganises the code must give identical results: the regression tests
  (`tests/run_tests.R`) to a relative 1e-12 with identical solver counts, the command line's
  outputs byte for byte, and the same error messages.
- A change that moves results (a faster formulation, a fix) is judged by the comparisons of the
  paper with Tracy, NicheMapR and the field data: it is taken if they hold, and the references
  are written again (`tests/make_reference.R`).
- Measure before and after any change that could affect speed: the tests report the time of
  the year runs, `tests/speed.R` times more, and `./build.sh profiler` says where the time goes.
  The debug build, with the sanitizers, is the first place to look when a run crashes.
- Measure what the code should cost, not only where its time goes: how much data a step goes
  through and how fast (bytes per second against what the machine can do), and how much memory
  it holds at most and why.
- A small piece of code is timed by repetition: run many times, keeping the fastest run (with
  the slowest and the mean), until no faster run has come for some seconds; each run is checked
  to have done the same work. Its time, its throughput and its page faults are reported, and
  variants are timed side by side in the same program (`./build.sh repetition`: reading and
  parsing the input files).
- A whole program is tested for leaks under the sanitizers (every mode, calculation and error
  path), and under stress: long runs (decades) and many runs at once, for their time and their
  peak memory, which must grow with the years and the workers only as the data they hold.

## The C++ that stays, and what goes

- The rule for libraries: the C library, and our own code where a measurement shows it faster
  (the vapour pressure's polynomial, `physics/powers.h`). Of the C++ library only `<charconv>`
  stays, for the numbers of the CSV files, because it is measurably faster than `strtod` and
  `snprintf` (section Speed decisions), and `<thread>`, which runs many calls at once
  (`base/threads.h`, for `ectophys_run_calls` and the command line's batch); the model has no
  state but the error of each thread, so the threads share nothing. A thread that cannot start
  throws (`std::system_error`): the one `catch` of the code does its work on the calling thread.
- Not used: containers (`std::vector`, `std::map`, `std::array`, `std::pair`), `std::string`,
  streams, `<algorithm>` (`base/types.h`), `<chrono>` (`clock_gettime`). They were replaced
  step by step with identical results; new code does not bring them back.
- No default arguments: every call gives every argument, so what a call does is visible at the
  call.
- `fail()`, `add_to_error()` and behaviour's `note()` take a format and its values, as `printf`.
- The entry points of the R interface have no default arguments either: R passes every
  argument (`NULL` for one not given).
- Kept: overloaded functions where the arguments say which (two `spawn`, two
  `run_simulation`), and the profiler's block (`TimeBlock`),
  timed by a struct's constructor and destructor, so that a block cannot forget its end; it
  compiles to nothing outside the profiler build.
