// Runs the model and returns the results in memory (for the command line and the C library, which
// R and Julia use).
// A run is three independent choices:
//   mode: how the body temperature is found
//     transient     integrated through time with the body water
//     steady_state  the steady state of every row
//     given         read from the environment (temperature_core_C)
//   deb: the energy budget (src/deb/), in any mode
//   behaviour: in transient and steady_state runs from a microclimate

#ifndef ECTOPHYS_RUN_SIMULATION_H
#define ECTOPHYS_RUN_SIMULATION_H

#include "../base/types.h"

#include <assert.h>
#include <math.h>

#include "../animal/life_cycle.h"
#include "../base/arena.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "../deb/energy_budget.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"

// What a run reports besides its rows, as name and text.
struct InfoItem
{
    const char *name;
    const char *value;
};

// How the cells of a column are read: numbers; texts (a cell is the index of its text in the
// result's texts); dates (a cell is the seconds since 1970-01-01 on the clock of the site,
// written as "2015-07-01 13:00").
enum ColumnKind : u32
{
    ColumnKind_number,
    ColumnKind_text,
    ColumnKind_date,
};

// A run's rows and reports, in the arena given to the call.
struct SimulationResult
{
    Arena *arena;
    const char *columns[256]; // texts of the code
    ColumnKind column_kinds[256];
    u64 column_count;
    F64List cells;          // row i column j at [i * column_count + j] (NaN = missing)
    const char *texts[256]; // the texts of the text columns, each once
    u64 text_count;
    const char *const *steps; // of an explained decision, in words
    u64 step_count;
    InfoItem info[64]; // how the run ended, solver steps
    u64 info_count;
    bool stopped_early;
    f64 stop_time_s;
    const char *stop_reason; // a text of the code
};

// copies value into the arena of the result
static void add_info(SimulationResult *result, const char *name, const char *value)
{
    assert(result->info_count < array_count(result->info));
    InfoItem item = {name, copy_text(result->arena, value)};
    result->info[result->info_count++] = item;
}

static u64 result_rows(const SimulationResult *result)
{
    return result->column_count == 0 ? 0 : result->cells.count / result->column_count;
}
// the code of a text in the result's texts (added, copied into its arena, the first time)
static f64 text_code(SimulationResult *result, const char *text);
// named columns of numbers (a place's table) as a result, in the arena
static SimulationResult columns_result(const EnvironmentColumns *columns, Arena *arena);
// the text of a text or date cell, in the arena; 0 when missing or a number
static const char *cell_text(const SimulationResult *result, u64 row, u64 column, Arena *arena);
// "2015-07-01 13:00" of seconds since 1970-01-01 (the proleptic Gregorian calendar, no time zones)
static ShortText date_text(f64 seconds);

// The environment of a run: one place given as a table, or a habitat whose places behaviour chooses
// (one of them is set).
struct RunEnvironment
{
    const EnvironmentTable *table;
    const Habitat *habitat;
};

// For the run modes (run/transient.cpp, run/given.cpp, run/steady_state.cpp):
// the names of the hours in each kind of place in the run information, hours_<kind>
#define HOURS_NAME(type, kind) "hours_" #kind,
const char *const hours_names[] = {MICROHABITAT_KIND_VALUES(HOURS_NAME)};
#undef HOURS_NAME
// The budget of a run, in *energy_budget, from the shared parameters: its address, or 0 without
// the DEB model (or when its parameters fail). The state starts as the budget's (or as the
// default one, without it).
static EnergyBudget *set_up_budget(const Parameters *pars, EnergyBudget *energy_budget, DebState *state);
// the value of the row, or the default when the row does not give it (NaN)
static f64 row_or_default(f64 row_value, f64 default_value);
// whether any parameter set drinks (at a rate: the water drunk is then a state)
static bool drinks(const LifeCycle *cycle, bool at_rate_only);

// A run of a life cycle (animal/life_cycle.h; one animal: single_set_cycle()): in one place,
// from the named columns of a table (the table route), or among the places of a microclimate,
// with or without behaviour (the habitat route).
static SimulationResult run_simulation(const LifeCycle *given_cycle, const EnvironmentColumns *columns, Arena *arena);
static SimulationResult run_simulation(const LifeCycle *given_cycle, const Microclimate *microclimate, Arena *arena);

// The moment of a decision to explain: its hour (by the day of the year and the hour of the day
// of the microclimate) and the animal's body and place then.
// Its numbers, X(member, default), in the order of the struct (NaN: must be given): the hour,
// the body temperature, the hydration (m / W), the shade at the surface, the depth in water,
// and the time on its soil; and where it is, a text ("surface").
#define DECISION_MOMENT_NUMBERS(X)                                                                                     \
    X(day_of_year, NAN)                                                                                                \
    X(hour, NAN)                                                                                                       \
    X(temperature_core_C, NAN)                                                                                         \
    X(hydration, 1.0)                                                                                                  \
    X(shade_percent, 0.0)                                                                                              \
    X(water_depth_fraction, 0.0)                                                                                       \
    X(time_since_contact_s, 3600.0)
#define DECISION_MOMENT_MEMBER(member, default_value) f64 member;
struct DecisionMoment
{
    DECISION_MOMENT_NUMBERS(DECISION_MOMENT_MEMBER)
    const char *microhabitat;
};
#undef DECISION_MOMENT_MEMBER
#define DECISION_MOMENT_NAME(member, default_value) #member,
const char *const decision_moment_number_names[] = {DECISION_MOMENT_NUMBERS(DECISION_MOMENT_NAME)};
#undef DECISION_MOMENT_NAME
#define DECISION_MOMENT_POINTER(member, default_value) &DecisionMoment::member,
f64 DecisionMoment::*const decision_moment_numbers[] = {DECISION_MOMENT_NUMBERS(DECISION_MOMENT_POINTER)};
#undef DECISION_MOMENT_POINTER
static DecisionMoment default_decision_moment();
// One decision of behaviour explained: every option predicted, a row each (chosen 1 for the one
// chosen), the steps of the rules in words (steps) and the place chosen (info "chosen").
static SimulationResult explain_decision(const Parameters *pars, const Microclimate *climate, const DecisionMoment *now,
                                         Arena *arena);

// The environment table of the animal's usual place (microhabitat, shade_percent,
// water_depth_fraction): what a run without behaviour takes from the microclimate.
static SimulationResult run_place_environment(const Parameters *pars, const Microclimate *climate, Arena *arena);
// The body geometry (areas, lengths, volume, internal conductances) for each standard mass.
static SimulationResult run_body_geometry(const Parameters *pars, const Numbers *standard_masses_g, Arena *arena);
// T_c from Eq. 7 at steady state with the measured temperature_skin_C, as Tracy's Table 3.
static SimulationResult run_core_from_skin(const Parameters *pars, const EnvironmentTable *environment, Arena *arena);

#endif
