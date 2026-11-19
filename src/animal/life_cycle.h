// A life cycle: parameters per stage of life (from DEB maturity E_H) and, optionally, per period of
// the year. One energy budget runs through: every set shares the settings, conditions and deb_*
// except deb_K. File format: docs/reference.md.

#ifndef ECTOPHYS_ANIMAL_LIFE_CYCLE_H
#define ECTOPHYS_ANIMAL_LIFE_CYCLE_H

// in the order of the energy budget
#define STAGE_VALUES(X) X(Stage, embryo) X(Stage, larva) X(Stage, juvenile) X(Stage, adult)
KEYWORD_FAMILY(Stage, STAGE_VALUES)
static Stage parse_stage(const char *name);
struct Period
{
    char name[max_name_size];
    Parameters parameters;
    // when it holds (all those given must hold); given_hours: per hour of the environment, nonzero in it
    F64Array days, hours_of_day, given_hours;
    const u8 *hours; // per hour of the environment, 1 in the period (resolve_periods)
    u64 hour_count;
    Stage stages[Stage_count]; // none: all
    u64 stage_count;
};

const u64 max_periods = 16;
struct LifeCycle
{
    Parameters stages[Stage_count];
    Period periods[max_periods]; // in order of priority
    u64 period_count;
};

// parameter sets: the stages, then the periods
static u64 parameter_set_count(const LifeCycle *cycle)
{
    return Stage_count + cycle->period_count;
}
static const Parameters *parameter_set(const LifeCycle *cycle, u64 index)
{
    return &(index < Stage_count ? cycle->stages[index] : cycle->periods[index - Stage_count].parameters);
}

static LifeCycle single_set_cycle(const Parameters *pars);

// whether stages differ or there are periods
static bool cycle_changes(const LifeCycle *cycle);

// Checks every parameter set, and that sets keep shared values and stages and periods are allowed.
static void check_life_cycle(const LifeCycle *cycle);

// Fails and returns 0 when the name is taken or too long, or the cycle is full.
static Period *add_period(LifeCycle *cycle, const char *name, const Parameters *base);
// each stage at most once
static void add_period_stage(Period *period, const char *stage);

// A period's hours file: CSV whose first column is a 0 or 1 per hour of the environment (checked
// in resolve_periods).
static F64Array read_period_hours(const char *path, Arena *arena);
// A life cycle file section header: [stage <stage>] or [period <name>] (a quoted name may hold spaces).
struct LifeCycleSection
{
    bool is_period;
    Stage stage;              // of a stage
    char name[max_name_size]; // of a period
    s32 line_number;          // of the header
};
// Sets one selection key of a period from text: stages ("adult, juvenile"), days ("80-150, 200"),
// hours_of_day, or hours (path of a file, read_period_hours). `where` names the source in an error.
static void set_period_selection(Period *period, const char *key, const char *value, const char *where, Arena *arena);

// Each line in its section (-1: before the first); each section once, even empty. A relative hours
// file path is beside the life cycle file.
struct LifeCycleLine
{
    ValueLine line;
    s32 section;       // index into LifeCycleFile::sections, -1: none
    bool is_selection; // a period's selection key, not a parameter
};
struct LifeCycleFile
{
    LifeCycleLine *lines;
    u64 count;
    LifeCycleSection sections[Stage_count + max_periods];
    u64 section_count;
};
static LifeCycleFile read_life_cycle_file(const char *path, Arena *arena);
// The animal of the first lines, changed by each section.
inline LifeCycle life_cycle_of_file(const LifeCycleFile *file, const char *path, Arena *arena);

// From maturity E_H: embryo < E_Hb <= larva < E_Hj (if deb_E_Hj > 0) <= juvenile < E_Hp <= adult.
static Stage life_stage(const EnergyBudget *budget, const DebState *state);

// Sets each period's hours from the environment's calendar (day_of_year and hour per hour, empty
// if not given). Fails on given hours other than 0 or 1 (NaN too).
static void resolve_periods(LifeCycle *cycle, const F64Array *day_of_year, const F64Array *hour,
                            u64 environment_hour_count, Arena *arena);

// One animal per distinct parameter set. BodyInputs and BehaviourMemory belong to the run, not to
// an animal, so they carry over to a new stage.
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
    LifeAnimal *animals;                          // fixed after the start: the run points into it
    u64 animal_count;
    u64 current_animal, current_set; // of the current hour
};
static const Parameters *current_parameters(const LifeAnimals *life)
{
    return &life->animals[life->current_animal].animal.parameters;
}

// or null without a microclimate
static const BehaviourRules *behaviour_of(const LifeAnimal *animal);
// Switches to the hour's animal if it differs: at the budget's mass, posture carried over
// (posture_after). Returns the previous animal, or 0 if unchanged.
static const Animal *change_animal_for_hour(LifeAnimals *life, u64 hour, const EnergyBudget *budget,
                                            const DebState *state, Posture *posture, bool *posture_forced);
// Behaviour rules only when a habitat is given; current animal: that of hour 0.
static LifeAnimals make_life_animals(const LifeCycle *cycle, const Habitat *habitat, const EnergyBudget *budget,
                                     const DebState *state, Arena *arena);

// whether any parameter set drinks as `how`, or at all
static bool drinks_as(const LifeCycle *cycle, Drinking how);
static bool drinks_at_all(const LifeCycle *cycle);

// Give the "key = value" lines of a file's group (run_settings, environment_conditions), or one
// value, to every parameter set.
inline void read_everywhere(LifeCycle *cycle, const char *path, const char *group, Arena *arena);
inline void set_everywhere(LifeCycle *cycle, const char *key, const char *value, Arena *arena);
#endif
