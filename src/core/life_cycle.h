// A life cycle: the animal has its own parameters (body, skin, physiology, thermal limits,
// behaviour) at each stage of its life and, optionally, in periods of the year.
//
// Stages are set by the energy budget, from its maturity E_H:
//   embryo    E_H < E_Hb
//   larva     E_Hb <= E_H < E_Hj (with deb_E_Hj > 0; amphibians: the aquatic larva)
//   juvenile  E_Hj (or E_Hb) <= E_H < E_Hp
//   adult     E_H >= E_Hp
// Periods are hours of the microclimate (a season, days of the year, any schedule) in
// which the animal has other parameters, for example adults in the pond in the breeding
// season; a period may be limited to some stages. Every hour the animal is the first
// period that holds, otherwise its stage. The state (body temperature, hydration, energy
// budget) carries over. Everything shares the settings, the environment conditions and the
// parameters of the energy budget (deb_*, but deb_K, the half-saturation of the animal's
// functional response): one budget runs through the life.

#ifndef ECTOPHYS_CORE_LIFE_CYCLE_H
#define ECTOPHYS_CORE_LIFE_CYCLE_H

#include "types.h"

#include <string>
#include <vector>

#include "options.h"
#include "../deb/energy_budget.h"
#include "../io/parameters.h"

// the stages, in the order of the energy budget (as an option family, core/options.h)
#define STAGE_VALUES(X) X(Stage, embryo) X(Stage, larva) X(Stage, juvenile) X(Stage, adult)
enum Stage : u32
{
    STAGE_VALUES(OPTION_VALUE) Stage_count
};
const char *const stage_names[] = {STAGE_VALUES(OPTION_NAME)};
inline Stage parse_stage(const char *name_text); // fails (core/errors.h) on another name
// every value counts as a difference (first_difference(), io/parameters.h)
static bool every(const char *name);

struct Period
{
    std::string name;
    Parameters parameters;
    std::vector<char> hours;   // per hour of the microclimate: 1 in the period
    std::vector<Stage> stages; // the stages it applies to; empty = all
};

struct LifeCycle
{
    Parameters stages[Stage_count]; // indexed by Stage
    std::vector<Period> periods;    // in order of priority
};

// the parameter sets of a life cycle, numbered: the stages 0-3, then the periods
static u64 parameter_set_count(const LifeCycle *cycle)
{
    return Stage_count + cycle->periods.size();
}
static const Parameters *parameter_set(const LifeCycle *cycle, u64 index)
{
    return &(index < Stage_count ? cycle->stages[index] : cycle->periods[index - Stage_count].parameters);
}

// A life cycle of one animal: the same parameters at every stage, no periods.
static LifeCycle single_animal(const Parameters *parameters);

// Whether the parameters change through the life (stages differ, or periods).
static bool changes(const LifeCycle *cycle);

// The stage of an energy budget state.
static Stage life_stage(const EnergyBudget *budget, const DebState *state);

// Fails (core/errors.h) when the life cycle is not valid: stages that differ, or periods limited to
// stages, without the energy budget; period hours of another length than the
// microclimate (hours); settings, environment conditions or budget parameters that differ.
static void check_life_cycle(const LifeCycle *cycle, u64 hours);

// The parameter set of an hour: the first period that holds, otherwise the stage (the
// stage is adult without the energy budget: budget and state null).
static u64 select_set(const LifeCycle *cycle, u64 hour, const EnergyBudget *budget, const DebState *state);

#endif
