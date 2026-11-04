// A life cycle: parameters per stage of life and, optionally, per period of the year.
//
// Stages are set by the energy budget, from its maturity E_H:
//   embryo    E_H < E_Hb
//   larva     E_Hb <= E_H < E_Hj (with deb_E_Hj > 0; amphibians: the aquatic larva)
//   juvenile  E_Hj (or E_Hb) <= E_H < E_Hp
//   adult     E_H >= E_Hp
// Periods are hours of the microclimate with other parameters, optionally limited to some
// stages. Every hour the animal is the first period that holds, otherwise its stage; the
// state carries over. All sets share the settings, the environment conditions and deb_*
// but deb_K: one budget runs through the life.

#ifndef ECTOPHYS_CORE_LIFE_CYCLE_H
#define ECTOPHYS_CORE_LIFE_CYCLE_H

#include "types.h"

#include "options.h"
#include "../deb/energy_budget.h"
#include "../io/parameters.h"

// in the order of the energy budget (an option family, core/options.h)
#define STAGE_VALUES(X) X(Stage, embryo) X(Stage, larva) X(Stage, juvenile) X(Stage, adult)
enum Stage : u32
{
    STAGE_VALUES(OPTION_VALUE) Stage_count
};
const char *const stage_names[] = {STAGE_VALUES(OPTION_NAME)};
inline Stage parse_stage(const char *name_text); // fails on another name
// for first_difference(): every value counts
static bool every(const char *name);

struct Period
{
    char name[name_size];
    Parameters parameters;
    const u8 *hours; // per hour of the microclimate: 1 in the period
    u64 hour_count;
    Stage stages[Stage_count]; // the stages it applies to; none = all
    u64 stage_count;
};

struct LifeCycle
{
    Parameters stages[Stage_count]; // indexed by Stage
    Period periods[16];             // in order of priority
    u64 period_count;
};

// the parameter sets: the stages 0-3, then the periods
static u64 parameter_set_count(const LifeCycle *cycle)
{
    return Stage_count + cycle->period_count;
}
static const Parameters *parameter_set(const LifeCycle *cycle, u64 index)
{
    return &(index < Stage_count ? cycle->stages[index] : cycle->periods[index - Stage_count].parameters);
}

// The same parameters at every stage, no periods.
static LifeCycle single_animal(const Parameters *parameters);

// Whether stages differ or there are periods.
static bool changes(const LifeCycle *cycle);

static Stage life_stage(const EnergyBudget *budget, const DebState *state);

// Fails when stages differ or periods name stages without the energy budget, when period
// hours are not `hours` long, or when shared values differ.
static void check_life_cycle(const LifeCycle *cycle, u64 hours);

// The first period that holds, otherwise the stage (adult when budget and state are null).
static u64 select_set(const LifeCycle *cycle, u64 hour, const EnergyBudget *budget, const DebState *state);

#endif
