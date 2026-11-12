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

#ifndef ECTOPHYS_ANIMAL_LIFE_CYCLE_H
#define ECTOPHYS_ANIMAL_LIFE_CYCLE_H

#include "../base/types.h"

#include "../behaviour/behaviour.h"
#include "animal.h"
#include "../base/arena.h"
#include "../parameters/options.h"
#include "../deb/energy_budget.h"
#include "../parameters/parameters.h"
#include "../environment/microhabitats.h"

// in the order of the energy budget (an option family, parameters/options.h)
#define STAGE_VALUES(X) X(Stage, embryo) X(Stage, larva) X(Stage, juvenile) X(Stage, adult)
enum Stage : u32
{
    STAGE_VALUES(OPTION_VALUE) Stage_count
};
const char *const stage_names[] = {STAGE_VALUES(OPTION_NAME)};
inline Stage parse_stage(const char *name); // fails on another name
// for first_difference(): every value counts
static bool compare_every_value(const char *name);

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
static LifeCycle single_set_cycle(const Parameters *pars);

// Whether stages differ or there are periods.
static bool cycle_changes(const LifeCycle *cycle);

static Stage life_stage(const EnergyBudget *budget, const DebState *state);

// Fails when stages differ or periods name stages without the energy budget, when period
// hours are not `hours` long, or when shared values differ.
static void check_life_cycle(const LifeCycle *cycle, u64 hours);

// The first period that holds, otherwise the stage (adult when budget and state are null).
static u64 parameter_set_of_hour(const LifeCycle *cycle, u64 hour, const EnergyBudget *budget, const DebState *state);

// The animals of a life cycle, built once: one per distinct parameter set. BodyInputs and
// BehaviourMemory belong to the run, not to an animal, so a new stage carries them on.
struct LifeAnimal
{
    Animal animal;
    BehaviourRules rules; // if has_behaviour
    bool has_behaviour;
};
struct LifeAnimals
{
    const LifeCycle *cycle;
    bool cycle_changes;
    u64 animal_of_set[Stage_count + 16]; // per parameter set
    LifeAnimal *animals;                 // never added to after the start: the run points into it
    u64 animal_count;
    const Parameters *parameters[Stage_count + 16]; // per animal
    u64 current_animal, current_set;                // the animal and the parameter set of the hour
};

// (g) the budget's wet mass, or for a carried embryo the mother's (p->standard_mass_g)
static f64 body_standard_mass_g(const Parameters *pars, const EnergyBudget *budget, const DebState *state);
// an egg (oviparous embryo) stays at its usual place
static bool egg_stays_put(const EnergyBudget *budget, const DebState *state);
// or null without a microclimate
static const BehaviourRules *behaviour_of(const LifeAnimal *animal);
// The animal of the parameter set of the hour; true when the animal changed.
static bool select_animal(LifeAnimals *life, u64 hour, const EnergyBudget *budget, const DebState *state);
// The animals of the life cycle (with their behaviour rules when places is given), and the
// animal of hour 0.
static LifeAnimals make_life_animals(const LifeCycle *cycle, const PlaceConditions *places, const EnergyBudget *budget,
                                     const DebState *state, Arena *arena);

#endif
