// A life cycle: parameters per stage of life and, optionally, per period of the year.
//
// Stages are set by the energy budget, from its maturity E_H:
//   embryo    E_H < E_Hb
//   larva     E_Hb <= E_H < E_Hj (with deb_E_Hj > 0; amphibians: the aquatic larva)
//   juvenile  E_Hj (or E_Hb) <= E_H < E_Hp
//   adult     E_H >= E_Hp
// Periods are hours of the environment with other parameters, optionally limited to some
// stages: days of the year, hours of the day, or a 0/1 per hour of the environment. Every hour the animal is the first
// period that holds, otherwise its stage; the state carries over. All sets share the settings, the environment
// conditions and deb_* but deb_K: one budget runs through the life.

#ifndef ECTOPHYS_ANIMAL_LIFE_CYCLE_H
#define ECTOPHYS_ANIMAL_LIFE_CYCLE_H

#include "../base/types.h"

#include "animal.h"
#include "../base/arena.h"
#include "../base/text.h"
#include "../behaviour/behaviour.h"
#include "../deb/energy_budget.h"
#include "../environment/microhabitats.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"

// in the order of the energy budget (an option family, parameters/options.h)
#define STAGE_VALUES(X) X(Stage, embryo) X(Stage, larva) X(Stage, juvenile) X(Stage, adult)
enum Stage : u32
{
    STAGE_VALUES(OPTION_VALUE) Stage_count
};
const char *const stage_names[] = {STAGE_VALUES(OPTION_NAME)};
static Stage parse_stage(const char *name); // fails on another name
// for first_difference(): every value counts
static bool compare_every_value(const char *name);

struct Period
{
    char name[max_name_size];
    Parameters parameters;
    // when it holds (every one given must): its days of the year, its hours of the day, and
    // per hour of the environment not 0 in it
    Numbers days, hours_of_day, given_hours;
    const u8 *hours; // per hour of the environment: 1 in the period (resolve_periods)
    u64 hour_count;
    Stage stages[Stage_count]; // the stages it applies to; none = all
    u64 stage_count;
    ModelOptions options; // of its parameters (prepare_life_cycle)
};

const u64 max_periods = 16;
struct LifeCycle
{
    Parameters stages[Stage_count];          // indexed by Stage
    ModelOptions stage_options[Stage_count]; // of each stage's parameters (prepare_life_cycle)
    Period periods[max_periods];             // in order of priority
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
static const ModelOptions *parameter_set_options(const LifeCycle *cycle, u64 index)
{
    return &(index < Stage_count ? cycle->stage_options[index] : cycle->periods[index - Stage_count].options);
}

// Every parameter set of the cycle prepared, once (prepare_parameters): where every run starts.
// Fails when a set changes a value the sets share.
static void prepare_life_cycle(LifeCycle *cycle);

// The same parameters at every stage, no periods.
static LifeCycle single_set_cycle(const Parameters *pars);

// A period's selection of when it holds, as text (a life cycle file, R, Julia): "80-150, 200",
// the whole numbers of its ranges and lists, from lowest to highest (days 1-366, hours of the day
// 0-23), in the arena (none for NULL or ""); `what` names the value in an error.
static Numbers read_number_ranges(const char *text, const char *what, f64 lowest, f64 highest, Arena *arena);
// The keys of a period that say when it holds, not parameters: stages, days, hours_of_day,
// hours (a file of a 0 or 1 per hour of the environment).
static bool is_period_selection(const char *key);

// A new period of the cycle, named name, with the parameters base (its days and hours none yet); 0
// (an error) when one has that name, the cycle holds all it can, or the name is too long.
static Period *add_period(LifeCycle *cycle, const char *name, const Parameters *base);
// A stage, by name, at which the period holds (at most every stage once)
static void add_period_stage(Period *period, const char *stage);

// Whether stages differ or there are periods.
static bool cycle_changes(const LifeCycle *cycle);

static Stage life_stage(const EnergyBudget *budget, const DebState *state);

// A period's hours file: a CSV file whose first column is a 0 or 1 per hour of the environment
// (checked with the periods: resolve_periods), in the arena; the same for every front end.
static Numbers read_period_hours(const char *path, Arena *arena);
// The path of a period's hours file (its key hours) of a life cycle file: as given when absolute,
// else beside the life cycle file. The same for every front end (ectophys_value_file gives it).
static const char *period_hours_path(const char *life_cycle_path, const char *hours, Arena *arena);
// A section of a life cycle file, from its header: [stage <stage>] or [period <name>] (a name in
// double quotes may hold spaces); path and line_number name the line in an error.
struct LifeCycleSection
{
    bool is_period;
    Stage stage;              // of a stage
    char name[max_name_size]; // of a period
};
static LifeCycleSection read_section_header(const char *header, const char *path, s32 line_number, Arena *arena);

// The hours of every period, from the calendar of the environment (day_of_year and hour of the
// day of each of its hours, empty when not given), in the arena. A period's given hours are 0 or
// 1 (another value, NaN too, is an error).
static void resolve_periods(LifeCycle *cycle, const Numbers *day_of_year, const Numbers *hour,
                            u64 environment_hour_count, Arena *arena);
// Fails when stages differ or periods name stages without the energy budget, or when a period's
// name would break the output (after prepare_life_cycle).
static void check_life_cycle(const LifeCycle *cycle);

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
    u64 animal_of_set[Stage_count + max_periods]; // per parameter set
    LifeAnimal *animals;                          // never added to after the start: the run points into it
    u64 animal_count;
    u64 current_animal, current_set; // the animal and the parameter set of the hour
};
// the parameters of the animal of the hour
static const Parameters *current_parameters(const LifeAnimals *life)
{
    return &life->animals[life->current_animal].animal.parameters;
}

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
static LifeAnimals make_life_animals(const LifeCycle *cycle, const Habitat *habitat, const EnergyBudget *budget,
                                     const DebState *state, Arena *arena);

#endif
