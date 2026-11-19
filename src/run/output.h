// A run's results in memory, and the columns of every mode and calculation. One call writes a
// column's name and value, so header and rows stay in step.

#ifndef ECTOPHYS_RUN_OUTPUT_H
#define ECTOPHYS_RUN_OUTPUT_H

struct InfoItem
{
    const char *name;
    const char *value;
};

// A text cell is the index of its text in the result's texts; a date cell is seconds since
// 1970-01-01 on the site's clock, written as "2015-07-01 13:00".
enum ColumnKind : u32
{
    ColumnKind_number,
    ColumnKind_text,
    ColumnKind_date,
};

// In the arena given to the call.
struct SimulationResult
{
    Arena *arena;
    const char *columns[256]; // texts of the code
    ColumnKind column_kinds[256];
    // an interval column holds the interval ending at the row until hour_rows() moves it up a row
    bool column_is_interval[256];
    f64 column_last_value[256];
    u64 column_count;
    F64List cells;          // row i column j at [i * column_count + j] (NaN = missing)
    const char *texts[256]; // of the text columns, each once
    u64 text_count;
    const char *const *steps; // of an explained decision
    u64 step_count;
    InfoItem info[64]; // how the run ended, solver steps
    u64 info_count;
    bool stopped_early;
    f64 stop_time_s;
    const char *stop_reason; // a text of the code
};

// copies value into the result's arena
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
// or 0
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
static SimulationResult columns_result(const NamedColumns *columns, Arena *arena);
// the text of a text or date cell, in the arena; 0 when missing or a number
static const char *cell_text(const SimulationResult *result, u64 row, u64 column, Arena *arena);

#define HOURS_NAME(type, kind) "hours_" #kind,
const char *const hours_names[] = {MICROHABITAT_KIND_VALUES(HOURS_NAME)};
#undef HOURS_NAME

struct BehaviourOutput
{
    const Choice *choice;
    f64 retreat_depth_cm; // of the soil, in a retreat (NaN elsewhere)
    bool active;
    ShortText microhabitat; // surface, water, retreat_open_10cm, ...
    const char *body_state;
};

// The state at a row, and the totals of the interval that ended there (interval_s, 0 at the start),
// which hour_rows() moves to where it starts.
struct DebOutput
{
    const EnergyBudget *budget;
    const DebState *state;
    const DebFlows *step;
    f64 interval_s;
    f64 foraging; // fraction of the interval (0 or 1 over an environment step)
};

// Where columns go: their names (header) or their values (a row).
struct ColumnSink
{
    SimulationResult *header_into; // or 0
    SimulationResult *row_into;    // or 0
};
static BehaviourOutput behaviour_output(const Choice *choice, const Microclimate *climate, const Animal *animal,
                                        bool active);

// since the start; NaN at steady state
struct DrinkingOutput
{
    f64 total_g;
};

// "" outside every period
struct LifeOutput
{
    bool has_stage_column, has_period_column;
    const char *stage, *period;
};

// The other body nodes (Tracy 1982), when any stage has them.
struct NodeColumns
{
    bool shell, blood, limbs;
};

// Moves the interval columns up a row, so each row is of the hour starting at it. Called once.
static void hour_rows(SimulationResult *result);
static void add_node_columns(const Parameters *pars, NodeColumns *columns);
static NodeColumns node_columns(const LifeCycle *cycle);
// after the header is made
static void reserve_rows(SimulationResult *result, u64 row_count);

// The fluxes, and behaviour, budget, life cycle, drinking and node columns where given.
static void result_column_names(SimulationResult *result, bool with_behaviour, const DebOutput *deb,
                                const LifeOutput *life, bool with_drinking, const NodeColumns *nodes);
// state: the integrated state, for the totals (0 at steady state).
static void append_result_row(SimulationResult *result, f64 time_s, f64 standard_mass_g, const Fluxes *fluxes,
                              const Conditions *conditions, const f64 *state, f64 rehydration_events, f64 rehydration_g,
                              const BehaviourOutput *behaviour, const DebOutput *deb, const LifeOutput *life,
                              const DrinkingOutput *drinking, const NodeColumns *nodes);
static LifeOutput life_output(const LifeAnimals *life, const EnergyBudget *budget, const DebState *state);
// An option of an explained decision: its place, posture, predictions and whether chosen.
static void option_columns(const BehaviourExplanation::Predicted *option, const Microclimate *climate,
                           const Animal *animal, bool chosen, ColumnSink *out);
// mode given without the weather; rates: the budget's at the row, of the hour that starts there
static void budget_columns(const DebOutput *deb, const Conditions *conditions, const DebFlows *rates, ColumnSink *out);
// Hours per kind of place and active, place changes, predictions, dry pond and ice hours.
static void add_behaviour_info(SimulationResult *result, const BehaviourCounts *counts, s64 predictions,
                               const Microclimate *climate);
// stopped_early, stop_time_s, stop_reason and, when stopped, the stop_notice the front ends show
static void add_stop_info(SimulationResult *result);
// With a budget: the egg's reserve, eggs and clutches laid, energy released.
static void add_budget_info(SimulationResult *result, const EnergyBudget *budget, const DebState *state);

static void geometry_columns(f64 standard_mass_g, const BodyGeometry *geometry, f64 silhouette_zenith0_m2,
                             f64 substrate_to_core_W_K, ColumnSink *out);
static void core_from_skin_columns(const Conditions *conditions, f64 standard_mass_g, f64 temperature_core_C,
                                   ColumnSink *out);

// OUTPUT_CSV (10 significant digits, NA missing) and OUTPUT_CSV.info (run information, parameters).
inline void write_result_files(const char *path, const Parameters *pars, const SimulationResult *result, Arena *arena);

#endif
