// The results of a run in memory (SimulationResult: columns of numbers, texts and dates, and the
// run information), and their columns for every mode and the other calculations (geometry,
// core_from_skin, explain's options): their names (the header) and their
// values, a row at a time. flux_columns writes each column's name and value in one call, so
// the header and the rows stay in step.

#ifndef ECTOPHYS_RUN_OUTPUT_H
#define ECTOPHYS_RUN_OUTPUT_H

#include "../base/types.h"

#include <assert.h>
#include <math.h>

#include "../animal/animal.h"
#include "../animal/life_cycle.h"
#include "../balance/heat_water_balance.h"
#include "../base/arena.h"
#include "../base/csv.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "../behaviour/behaviour.h"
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
    // a column of an interval (foraging, the energy budget's flows): a run writes at each row the
    // interval that ended there; hour_rows() moves it up a row, to the hour that starts at the
    // row, and gives the last row column_last_value (no hour follows it)
    bool column_is_interval[256];
    f64 column_last_value[256];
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
// the value of an item of the run information, or 0
static const char *info_value(const SimulationResult *result, const char *name)
{
    for (u64 i = 0; i < result->info_count; ++i)
    {
        if (same_text(result->info[i].name, name))
        {
            return result->info[i].value;
        }
    }
    return 0;
}
// named columns of numbers (a place's table) as a result, in the arena
static SimulationResult columns_result(const NamedColumns *columns, Arena *arena);
// the text of a text or date cell, in the arena; 0 when missing or a number
static const char *cell_text(const SimulationResult *result, u64 row, u64 column, Arena *arena);

// the names of the hours in each kind of place in the run information, hours_<kind>
#define HOURS_NAME(type, kind) "hours_" #kind,
const char *const hours_names[] = {MICROHABITAT_KIND_VALUES(HOURS_NAME)};
#undef HOURS_NAME

// For the outputs of runs with places (from a microclimate).
struct BehaviourOutput
{
    const Choice *choice;
    f64 retreat_depth_cm; // of the soil, in a retreat (NaN elsewhere)
    bool active;
    ShortText microhabitat; // its name: surface, water, retreat_open_10cm, ...
    const char *body_state; // the name of its body state
};

// The energy budget for the outputs: the state at a row, and the totals of the interval
// that ended there (`interval_s` long, 0 at the start), which hour_rows() moves to where it starts.
struct DebOutput
{
    const EnergyBudget *budget;
    const DebState *state;
    const DebFlows *step;
    f64 interval_s;
    f64 foraging; // the fraction of the interval spent foraging (0 or 1 over an environment step)
};

// Where columns go: their names (the header) or their values (a row). Each column's name
// and value are written in one add_column call, so they stay in step.
struct ColumnSink
{
    SimulationResult *header_into; // or 0
    SimulationResult *row_into;    // or 0
};
// the place and posture of an hour, for the output
static BehaviourOutput behaviour_output(const Choice *choice, const Microclimate *climate, const Animal *animal,
                                        bool active);

// the water drunk since the start (g; NaN at steady state)
struct DrinkingOutput
{
    f64 total_g;
};

// the stage and the period of the hour, by name ("" outside every period)
struct LifeOutput
{
    bool has_stage_column, has_period_column; // which columns there are
    const char *stage, *period;
};

// The columns of the other body nodes (Tracy 1982), when any stage has them.
struct NodeColumns
{
    bool shell, blood, limbs;
};

// Every row of the hour that starts at its time (its `hour`): the interval columns moved up a row,
// once, where the run of every mode ends (simulation.cpp).
static void hour_rows(SimulationResult *result);
// the other body nodes of the parameters, added to `columns`
static void add_node_columns(const Parameters *pars, const ModelOptions *opts, NodeColumns *columns);
// the other body nodes of any stage of the cycle
static NodeColumns node_columns(const LifeCycle *cycle);
// room for row_count rows of the result's columns (its header made), in one request
static void reserve_rows(SimulationResult *result, u64 row_count);

// The names of the columns of a run's rows: the fluxes, and the columns of behaviour, the
// budget, the life cycle, drinking and the other nodes where given.
static void result_column_names(SimulationResult *result, bool with_behaviour, const DebOutput *deb,
                                const LifeOutput *life, bool with_drinking, const NodeColumns *nodes);
// A row of the same columns. state: the integrated state, for the totals (0 at steady state).
static void append_result_row(SimulationResult *result, f64 time_s, f64 standard_mass_g, const Fluxes *fluxes,
                              const Conditions *conditions, const f64 *state, f64 rehydration_events, f64 rehydration_g,
                              const BehaviourOutput *behaviour, const DebOutput *deb, const LifeOutput *life,
                              const DrinkingOutput *drinking, const NodeColumns *nodes);
// the stage and period of the hour
static LifeOutput life_output(const LifeAnimals *life, const EnergyBudget *budget, const DebState *state);
// An option of an explained decision (behaviour/behaviour.h): its place, posture and predictions,
// and whether it was chosen (option 0: the names only).
static void option_columns(const BehaviourExplanation::Predicted *option, const Microclimate *climate,
                           const Animal *animal, bool chosen, ColumnSink *out);
// the columns of mode given without the weather (rates: the budget's at the row, of the hour that starts there)
static void budget_columns(const DebOutput *deb, const Conditions *conditions, const DebFlows *rates, ColumnSink *out);
// The run information of behaviour: the hours in each kind of place, active, the place changes
// and the predictions made, and where the climate has them, the hours on a dry pond's bed and
// waiting at the ice.
static void add_behaviour_info(SimulationResult *result, const BehaviourCounts *counts, s64 predictions,
                               const Microclimate *climate);
// how the run ended (stopped_early, stop_time_s, stop_reason, and when stopped the stop_notice the
// front ends show), from the result's fields
static void add_stop_info(SimulationResult *result);
// The run information of the budget, if any: the egg's reserve, the eggs and clutches laid, and
// with continuous reproduction the energy released.
static void add_budget_info(SimulationResult *result, const EnergyBudget *budget, const DebState *state);

// The body geometry of a standard mass (run_body_geometry): areas, the convection length, the
// silhouettes, the volume and the internal conductances.
static void geometry_columns(f64 standard_mass_g, const BodyGeometry *geometry, f64 silhouette_zenith0_m2,
                             f64 substrate_to_core_W_K, ColumnSink *out);
// T_c from the measured skin temperature of a row (run_core_from_skin).
static void core_from_skin_columns(const Conditions *conditions, f64 standard_mass_g, f64 temperature_core_C,
                                   ColumnSink *out);

// The result as the command line writes it: OUTPUT_CSV (numbers with 10 significant digits, NA for
// a missing value) and OUTPUT_CSV.info (the run information, the steps, the parameters used).
inline void write_result_files(const char *path, const Parameters *pars, const SimulationResult *result, Arena *arena);

#endif
