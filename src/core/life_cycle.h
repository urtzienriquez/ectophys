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

#include <array>
#include <string>
#include <vector>

#include "../deb/energy_budget.h"
#include "../io/parameters.h"

namespace ectophys
{

enum class Stage
{
    embryo = 0,
    larva = 1,
    juvenile = 2,
    adult = 3
};
constexpr size_t stage_count = 4;
const char *stage_name(Stage stage);
Stage parse_stage(const char *name_text); // throws on another name

struct Period
{
    std::string name;
    Parameters parameters;
    std::vector<char> hours;   // per hour of the microclimate: 1 in the period
    std::vector<Stage> stages; // the stages it applies to; empty = all
};

struct LifeCycle
{
    std::array<Parameters, stage_count> stages; // indexed by Stage
    std::vector<Period> periods;                // in order of priority
    // the parameter sets, numbered: the stages 0-3, then the periods
    size_t sets() const
    {
        return stage_count + periods.size();
    }
    const Parameters *set(size_t index) const
    {
        return &(index < stage_count ? stages[index] : periods[index - stage_count].parameters);
    }
};

// A life cycle of one animal: the same parameters at every stage, no periods.
LifeCycle single_animal(const Parameters *parameters);

// Whether the parameters change through the life (stages differ, or periods).
bool changes(const LifeCycle *cycle);

// The stage of an energy budget state.
Stage life_stage(const EnergyBudget *budget, const DebState *state);

// Throws when the life cycle is not valid: stages that differ, or periods limited to
// stages, without the energy budget; period hours of another length than the
// microclimate (hours); settings, environment conditions or budget parameters that differ.
void check_life_cycle(const LifeCycle *cycle, size_t hours);

// The parameter set of an hour: the first period that holds, otherwise the stage (the
// stage is adult without the energy budget: budget and state null).
size_t select_set(const LifeCycle *cycle, size_t hour, const EnergyBudget *budget, const DebState *state);

} // namespace ectophys

#endif
