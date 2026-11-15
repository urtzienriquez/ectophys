// The columns of the results of a run, for every mode: their names (the header) and their
// values, a row at a time. flux_columns writes each column's name and value in one call, so
// the header and the rows stay in step.

#ifndef ECTOPHYS_RUN_OUTPUT_H
#define ECTOPHYS_RUN_OUTPUT_H

#include "../base/types.h"

#include <math.h>

#include "../animal/animal.h"
#include "../animal/life_cycle.h"
#include "../balance/heat_water_balance.h"
#include "../base/numbers.h"
#include "../behaviour/behaviour.h"
#include "../deb/energy_budget.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"
#include "../parameters/parameters.h"
#include "simulation.h"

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
// that ended there (`seconds` long, 0 at the start).
struct DebOutput
{
    const EnergyBudget *budget;
    const DebState *state;
    const DebFlows *step;
    f64 seconds;
    bool foraging;
};

// Where columns go: their names (the header) or their values (a row). Each column's name
// and value are written in one add_column call, so they stay in step.
struct ColumnSink
{
    SimulationResult *header_into; // or 0
    SimulationResult *row_into;    // or 0
};
// a column of numbers: its name in the header, or its value in the row
static void add_column(ColumnSink *out, const char *name, f64 value);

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

// the place and posture of an hour, for the output
static BehaviourOutput behaviour_output(const Choice *choice, const Microclimate *climate, const Animal *animal,
                                        bool active);
// room for row_count rows of the result's columns (its header made), in one request
static void reserve_rows(SimulationResult *result, u64 row_count);
// the other body nodes of the parameters, added to `columns`
static void add_node_columns(const Parameters *pars, NodeColumns *columns);
// the other body nodes of any stage of the cycle
static NodeColumns node_columns(const LifeCycle *cycle);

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
// The run information of behaviour: the hours in each kind of place, active, the place changes
// and the predictions made, and where the climate has them, the hours on a dry pond's bed and
// waiting at the ice.
static void add_behaviour_info(SimulationResult *result, const BehaviourCounts *counts, s64 predictions,
                               const Microclimate *climate);
// The run information of the budget, if any: the egg's reserve, the eggs and clutches laid, and
// with continuous reproduction the energy released.
static void add_budget_info(SimulationResult *result, const EnergyBudget *budget, const DebState *state);
// the columns of mode given without the weather
static void budget_columns(const DebOutput *deb, const Conditions *conditions, f64 food_f, ColumnSink *out);

#endif
