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
// Also the life cycle file, each set prepared, and the animals of a cycle (one per distinct set).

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
static Stage parse_stage(const char *name);
struct Period
{
    char name[max_name_size];
    Parameters parameters;
    // when it holds (every one given must): its days of the year, its hours of the day, and
    // per hour of the environment not 0 in it
    F64Array days, hours_of_day, given_hours;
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

// The same parameters at every stage, no periods.
static LifeCycle single_set_cycle(const Parameters *pars);

// Whether stages differ or there are periods.
static bool cycle_changes(const LifeCycle *cycle);

// Every parameter set of the cycle prepared, once (prepare_parameters): where every run starts.
// Fails when a set changes a value the sets share, when stages differ or periods name stages
// without the energy budget, when a period's name would break the output or it says not when it
// holds, or when mode given has stages or periods.
static void prepare_life_cycle(LifeCycle *cycle);

// A new period of the cycle, named name, with the parameters base (its days and hours none yet); 0
// (an error) when one has that name, the cycle holds all it can, or the name is too long.
static Period *add_period(LifeCycle *cycle, const char *name, const Parameters *base);
// A stage, by name, at which the period holds (at most every stage once)
static void add_period_stage(Period *period, const char *stage);

// A period's hours file: a CSV file whose first column is a 0 or 1 per hour of the environment
// (checked with the periods: resolve_periods), in the arena; the same for every front end.
static F64Array read_period_hours(const char *path, Arena *arena);
// A section of a life cycle file, from its header: [stage <stage>] or [period <name>] (a name in
// double quotes may hold spaces); path and line_number name the line in an error.
struct LifeCycleSection
{
    bool is_period;
    Stage stage;              // of a stage
    char name[max_name_size]; // of a period
    s32 line_number;          // of its header
};
// When a period holds, from one of its keys of selection (is_period_selection) as text: its stages
// ("adult, juvenile"), days ("80-150, 200"), hours of the day, or hours (the path of a file,
// read_period_hours); `where` names the file and line, or the caller, in an error.
static void set_period_selection(Period *period, const char *key, const char *value, const char *where, Arena *arena);

// A parameter or life cycle file, read once for every front end: its lines, each in its section
// (-1: the animal's, before the first), the sections each once (a section without lines is still
// one). A period's hours file is found beside the life cycle file unless its path is absolute.
struct LifeCycleLine
{
    ValueLine line;
    s32 section;       // index into LifeCycleFile::sections, -1: none
    bool is_selection; // a key of a period that says when it holds (is_period_selection)
};
struct LifeCycleFile
{
    LifeCycleLine *lines;
    u64 count;
    LifeCycleSection sections[Stage_count + max_periods];
    u64 section_count;
};
static LifeCycleFile read_life_cycle_file(const char *path, Arena *arena);
// The life cycle of a file: the animal of its first lines, changed by each section; path names
// the file in an error.
inline LifeCycle life_cycle_of_file(const LifeCycleFile *file, const char *path, Arena *arena);

static Stage life_stage(const EnergyBudget *budget, const DebState *state);

// The hours of every period, from the calendar of the environment (day_of_year and hour of the
// day of each of its hours, empty when not given), in the arena. A period's given hours are 0 or
// 1 (another value, NaN too, is an error).
static void resolve_periods(LifeCycle *cycle, const F64Array *day_of_year, const F64Array *hour,
                            u64 environment_hour_count, Arena *arena);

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

// or null without a microclimate
static const BehaviourRules *behaviour_of(const LifeAnimal *animal);
// The animal of the hour, when it is another than the last (select_animal): at the budget's mass,
// in the posture carried over (posture_after, with *posture_forced when it has no such body state).
// Returns the last animal, or 0 when it stays.
static const Animal *change_animal_for_hour(LifeAnimals *life, u64 hour, const EnergyBudget *budget,
                                            const DebState *state, Posture *posture, bool *posture_forced);
// The animals of the life cycle (with their behaviour rules when a habitat is given), and the
// animal of hour 0.
static LifeAnimals make_life_animals(const LifeCycle *cycle, const Habitat *habitat, const EnergyBudget *budget,
                                     const DebState *state, Arena *arena);

// Whether any parameter set drinks as `how` (at a rate: the water drunk is a state of the
// integration), or at all.
static bool drinks_as(const LifeCycle *cycle, Drinking how);
static bool drinks_at_all(const LifeCycle *cycle);

// The "key = value" lines of a file, of a kind (settings, environment), and one value (key=value),
// given to every parameter set: the settings and conditions they share.
inline void read_everywhere(LifeCycle *cycle, const char *path, const char *kind, Arena *arena);
inline void set_everywhere(LifeCycle *cycle, const char *key, const char *value, Arena *arena);
#endif
