#include "life_cycle.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <string.h>

#include "../base/csv.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "../parameters/prepare.h"

// the values every set must share; deb_K only shapes the functional response of the animal of the hour
static bool must_be_shared(const char *name)
{
    return !same_text(parameter_kind(name), "parameters") ||
           (strncmp(name, "deb_", 4) == 0 && !same_text(name, "deb_K"));
}

// for first_difference(): every value counts
static bool compare_every_value(const char *)
{
    return true;
}

// A period's selection of when it holds, as text (a life cycle file, R, Julia): "80-150, 200",
// the whole numbers of its ranges and lists, from lowest to highest (days 1-366, hours of the day
// 0-23), in the arena (none for NULL or ""); `what` names the value in an error.
static F64Array parse_number_ranges(const char *text, const char *what, f64 lowest, f64 highest, Arena *arena)
{
    F64List numbers = {};
    if (!text || !text[0])
    {
        return {};
    }
    const char *whole = trimmed(arena, text);
    const TextArray parts = split_text(arena, whole, ',');
    // every part a number or a range (spaces around the dash allowed); none empty, nor a comma at the end
    if (whole[0] && whole[strlen(whole) - 1] == ',')
    {
        fail("%s must be whole numbers and ranges from %g to %g (80-150, 200), without a comma at the end: %s", what,
             lowest, highest, whole);
        return {};
    }
    for (u64 i = 0; i < parts.count; ++i)
    {
        const char *part = trimmed(arena, parts.texts[i]);
        f64 first = 0.0, last = 0.0;
        u64 used = 0;
        bool ok = part[0] && parse_number(part, &first, &used);
        last = first;
        const char *after = part + (ok ? used : 0);
        while (is_space(*after))
        {
            ++after;
        }
        if (ok && *after == '-')
        {
            const char *rest = after + 1;
            while (is_space(*rest))
            {
                ++rest;
            }
            ok = parse_number(rest, &last, &used) && rest[used] == 0;
        }
        else
        {
            ok = ok && *after == 0;
        }
        if (!ok || !(first >= lowest && last <= highest) || last < first || first != floor(first) ||
            last != floor(last))
        {
            fail("%s must be whole numbers and ranges from %g to %g (80-150, 200): %s", what, lowest, highest, part);
            return {};
        }
        for (f64 value = first; value <= last; value += 1.0)
        {
            append(arena, &numbers, value);
        }
    }
    return F64Array{numbers.values, numbers.count};
}

static Stage parse_stage(const char *name)
{
    return (Stage)option_of_text("stage", name, stage_names, Stage_count, "");
}

static LifeCycle single_set_cycle(const Parameters *pars)
{
    LifeCycle cycle = {};
    for (u64 stage_index = 0; stage_index < array_count(cycle.stages); ++stage_index)
    {
        Parameters *stage = &cycle.stages[stage_index];
        *stage = *pars;
    }
    return cycle;
}

// whether some stage's parameters differ from the first's
static bool stages_differ(const LifeCycle *cycle)
{
    for (u64 i = 1; i < Stage_count; ++i)
    {
        if (first_difference(&cycle->stages[0], &cycle->stages[i], compare_every_value))
        {
            return true;
        }
    }
    return false;
}

static bool cycle_changes(const LifeCycle *cycle)
{
    return cycle->period_count > 0 || stages_differ(cycle);
}

static void prepare_life_cycle(LifeCycle *cycle)
{
    // the shared values first: a set that changes one is told so, not what its value would need
    const Parameters *first = &cycle->stages[0];
    for (u64 i = 1; i < parameter_set_count(cycle); ++i)
    {
        const char *different = first_difference(first, parameter_set(cycle, i), must_be_shared);
        if (different)
        {
            fail("%s %s: %s differs; the stages and periods share the settings, the environment conditions and the "
                 "parameters of the energy budget",
                 i < Stage_count ? "stage" : "period",
                 i < Stage_count ? stage_names[i] : cycle->periods[i - Stage_count].name, different);
            return;
        }
    }
    for (u64 i = 0; i < Stage_count && !failed(); ++i)
    {
        cycle->stage_options[i] = prepare_parameters(&cycle->stages[i]);
    }
    for (u64 i = 0; i < cycle->period_count && !failed(); ++i)
    {
        cycle->periods[i].options = prepare_parameters(&cycle->periods[i].parameters);
        if (failed())
        {
            add_to_error(" (period %s)", cycle->periods[i].name);
        }
    }
    if (failed())
    {
        return;
    }
    // what stages and periods need
    const bool deb = cycle->stage_options[0].deb != DebModel_none;
    if (stages_differ(cycle) && !deb)
    {
        fail("stages with different parameters need the energy budget (deb = std or romoli), which sets the stage");
        return;
    }
    if (cycle->stage_options[0].mode == RunMode_given && cycle_changes(cycle))
    {
        fail("mode given runs one animal: no stages or periods");
        return;
    }
    for (u64 period_index = 0; period_index < cycle->period_count; ++period_index)
    {
        const Period *period = &cycle->periods[period_index];
        // the name is a value of the output's period column (CSV): no commas or quotes
        if (!period->name[0] || strpbrk(period->name, ",\""))
        {
            fail("period \"%s\": a period's name must not be empty or hold commas or quotes", period->name);
            return;
        }
        if (period->stage_count > 0 && !deb)
        {
            fail("period %s: stages need the energy budget (deb = std or romoli)", period->name);
            return;
        }
        if (period->days.count == 0 && period->hours_of_day.count == 0 && period->given_hours.count == 0)
        {
            fail("period %s: give its days of the year, its hours of the day or its hours", period->name);
            return;
        }
    }
}

static Period *add_period(LifeCycle *cycle, const char *name, const Parameters *base)
{
    for (u64 i = 0; i < cycle->period_count; ++i)
    {
        if (same_text(cycle->periods[i].name, name))
        {
            fail("life cycle: the period %s is given twice", name);
            return 0;
        }
    }
    if (cycle->period_count == array_count(cycle->periods))
    {
        fail("life cycle: at most %d periods", (s32)array_count(cycle->periods));
        return 0;
    }
    Period *period = &cycle->periods[cycle->period_count];
    if (!copy_name(period->name, max_name_size, name))
    {
        fail("life cycle: the name of a period is longer than %d characters", (s32)max_name_size - 1);
        return 0;
    }
    ++cycle->period_count;
    period->parameters = *base;
    return period;
}

static void add_period_stage(Period *period, const char *stage)
{
    if (period->stage_count == Stage_count)
    {
        fail("period %s: at most %d stages", period->name, (s32)Stage_count);
        return;
    }
    period->stages[period->stage_count++] = parse_stage(stage);
}

// The keys of a period that say when it holds, not parameters: stages, days, hours_of_day,
// hours (a file of a 0 or 1 per hour of the environment).
static bool is_period_selection(const char *key)
{
    return same_text(key, "stages") || same_text(key, "days") || same_text(key, "hours_of_day") ||
           same_text(key, "hours");
}

static F64Array read_period_hours(const char *path, Arena *arena)
{
    const NamedColumns columns = read_csv_numbers(path, "period hours", arena);
    if (failed())
    {
        return {};
    }
    if (columns.count == 0)
    {
        fail("period hours %s: no column", path);
        return {};
    }
    return F64Array{columns.columns[0].list.values, columns.columns[0].list.count};
}

static LifeCycleSection parse_section_header(const char *header, const char *path, s32 line_number, Arena *arena)
{
    const TextArray words = line_words(header, arena);
    LifeCycleSection section = {};
    section.line_number = line_number;
    if (words.count == 2 && same_text(words.texts[0], "stage"))
    {
        section.stage = parse_stage(words.texts[1]);
        return section;
    }
    if (words.count == 2 && same_text(words.texts[0], "period"))
    {
        section.is_period = true;
        if (!copy_name(section.name, max_name_size, words.texts[1]))
        {
            fail("%s:%d: the name of a period is longer than %d characters", path, line_number, (s32)max_name_size - 1);
        }
        return section;
    }
    fail("%s:%d: a section is [stage <stage>] or [period <name>]: [%s]", path, line_number, header);
    return {};
}

static void set_period_selection(Period *period, const char *key, const char *value, const char *where, Arena *arena)
{
    TextBuilder what = make_text_builder(arena);
    append_format(&what, "%s: %s", where, key);
    if (same_text(key, "stages"))
    {
        const TextArray stages = split_text(arena, value, ',');
        for (u64 i = 0; i < stages.count && !failed(); ++i)
        {
            add_period_stage(period, trimmed(arena, stages.texts[i]));
        }
        if (failed())
        {
            add_to_error(" (%s)", where);
        }
    }
    else if (same_text(key, "days"))
    {
        period->days = parse_number_ranges(value, what.chars, 1.0, 366.0, arena);
    }
    else if (same_text(key, "hours_of_day"))
    {
        period->hours_of_day = parse_number_ranges(value, what.chars, 0.0, 23.0, arena);
    }
    else
    {
        assert(same_text(key, "hours") && "not a key of selection");
        period->given_hours = read_period_hours(value, arena);
    }
}

static LifeCycleFile read_life_cycle_file(const char *path, Arena *arena)
{
    const ValueLines lines = read_value_lines(path, arena);
    LifeCycleFile file = {};
    file.lines = push_array(arena, LifeCycleLine, lines.count);
    s32 section = -1;
    for (u64 i = 0; i < lines.count && !failed(); ++i)
    {
        const ValueLine *line = &lines.lines[i];
        if (!line->key) // a section's header
        {
            const LifeCycleSection header = parse_section_header(line->value, path, line->number, arena);
            for (u64 s = 0; s < file.section_count && !failed(); ++s)
            {
                const LifeCycleSection *other = &file.sections[s];
                if (other->is_period == header.is_period &&
                    (header.is_period ? same_text(other->name, header.name) : other->stage == header.stage))
                {
                    fail("%s:%d: [%s] is given twice", path, line->number, line->value);
                }
            }
            if (!failed() && file.section_count == array_count(file.sections))
            {
                fail("%s:%d: at most %d periods", path, line->number, (s32)max_periods);
            }
            if (!failed())
            {
                section = (s32)file.section_count;
                file.sections[file.section_count++] = header;
            }
            continue;
        }
        LifeCycleLine *read = &file.lines[file.count++];
        read->line = *line;
        read->section = section;
        read->is_selection = section >= 0 && file.sections[section].is_period && is_period_selection(line->key);
        if (read->is_selection && same_text(line->key, "hours"))
        {
            read->line.value = path_beside(path, line->value, arena);
        }
    }
    return failed() ? LifeCycleFile{} : file;
}

inline LifeCycle life_cycle_of_file(const LifeCycleFile *file, const char *path, Arena *arena)
{
    Parameters animal = default_parameters();
    for (u64 i = 0; i < file->count && file->lines[i].section < 0 && !failed(); ++i)
    {
        set_parameter_line(&animal, path, &file->lines[i].line, "parameters", arena);
    }
    LifeCycle cycle = single_set_cycle(&animal);
    Parameters *changed[array_count(file->sections)] = {};
    Period *periods[array_count(file->sections)] = {};
    for (u64 s = 0; s < file->section_count && !failed(); ++s)
    {
        const LifeCycleSection *section = &file->sections[s];
        if (!section->is_period)
        {
            changed[s] = &cycle.stages[section->stage];
            continue;
        }
        periods[s] = add_period(&cycle, section->name, &animal);
        if (!periods[s])
        {
            add_to_error(" (%s:%d)", path, section->line_number);
            break;
        }
        changed[s] = &periods[s]->parameters;
    }
    for (u64 i = 0; i < file->count && !failed(); ++i)
    {
        const LifeCycleLine *line = &file->lines[i];
        if (line->section < 0)
        {
            continue;
        }
        if (!line->is_selection)
        {
            set_parameter_line(changed[line->section], path, &line->line, "parameters", arena);
            continue;
        }
        TextBuilder where = make_text_builder(arena);
        append_format(&where, "%s:%d", path, line->line.number);
        set_period_selection(periods[line->section], line->line.key, line->line.value, where.chars, arena);
    }
    return cycle;
}

static Stage life_stage(const EnergyBudget *budget, const DebState *state)
{
    const BudgetPhase stage = budget_phase(budget, state);
    if (stage == BudgetPhase_embryo)
    {
        return Stage_embryo;
    }
    if (stage == BudgetPhase_adult)
    {
        return Stage_adult;
    }
    const f64 metamorphosis = budget->parameters.deb_E_Hj;
    return metamorphosis > 0.0 && stage_maturity(state) < metamorphosis ? Stage_larva : Stage_juvenile;
}

static bool contains_number(const F64Array *values, f64 value)
{
    for (u64 i = 0; i < values->count; ++i)
    {
        if (values->values[i] == value)
        {
            return true;
        }
    }
    return false;
}

static void resolve_periods(LifeCycle *cycle, const F64Array *day_of_year, const F64Array *hour,
                            u64 environment_hour_count, Arena *arena)
{
    for (u64 period_index = 0; period_index < cycle->period_count; ++period_index)
    {
        Period *period = &cycle->periods[period_index];
        if ((period->days.count > 0 && day_of_year->count != environment_hour_count) ||
            (period->hours_of_day.count > 0 && hour->count != environment_hour_count))
        {
            fail("period %s: its days and hours of the day need an environment with day_of_year and hour",
                 period->name);
            return;
        }
        if (period->given_hours.count > 0 && period->given_hours.count != environment_hour_count)
        {
            fail("period %s: its hours must be one per hour of the environment (%s)", period->name,
                 count_text(environment_hour_count).chars);
            return;
        }
        for (u64 hour_index = 0; hour_index < period->given_hours.count; ++hour_index)
        {
            const f64 given = period->given_hours.values[hour_index];
            if (!(given == 0.0 || given == 1.0))
            {
                fail("period %s: its hours must be 0 or 1, not %g (hour %s)", period->name, given,
                     count_text(hour_index + 1).chars);
                return;
            }
        }
        u8 *in_period = push_array(arena, u8, environment_hour_count);
        for (u64 hour_index = 0; hour_index < environment_hour_count; ++hour_index)
        {
            in_period[hour_index] =
                (period->days.count == 0 || contains_number(&period->days, day_of_year->values[hour_index])) &&
                (period->hours_of_day.count == 0 ||
                 contains_number(&period->hours_of_day, floor(hour->values[hour_index]))) && // the hour it is in
                (period->given_hours.count == 0 || period->given_hours.values[hour_index] != 0.0);
        }
        period->hours = in_period;
        period->hour_count = environment_hour_count;
    }
}

// The first period that holds, otherwise the stage (adult when budget and state are null).
static u64 parameter_set_of_hour(const LifeCycle *cycle, u64 hour, const EnergyBudget *budget, const DebState *state)
{
    // a carried embryo (viviparous) takes the adult's set
    const Stage stage = budget && state && !carried_by_mother(budget, state) ? life_stage(budget, state) : Stage_adult;
    for (u64 i = 0; i < cycle->period_count; ++i)
    {
        const Period *period = &cycle->periods[i];
        assert(hour < period->hour_count); // resolve_periods: one per hour of the environment
        if (!period->hours[hour])
        {
            continue;
        }
        bool applies = period->stage_count == 0;
        for (u64 stage_index = 0; stage_index < period->stage_count; ++stage_index)
        {
            const Stage period_stage = period->stages[stage_index];
            applies = applies || period_stage == stage;
        }
        if (applies)
        {
            return Stage_count + i;
        }
    }
    return (u64)stage;
}

static const BehaviourRules *behaviour_of(const LifeAnimal *animal)
{
    return animal->has_behaviour ? &animal->rules : 0;
}

// The animal of the parameter set of the hour; true when the animal changed.
static bool select_animal(LifeAnimals *life, u64 hour, const EnergyBudget *budget, const DebState *state)
{
    life->current_set = parameter_set_of_hour(life->cycle, hour, budget, state);
    const u64 next = life->animal_of_set[life->current_set];
    if (next == life->current_animal)
    {
        return false;
    }
    life->current_animal = next;
    return true;
}

static const Animal *change_animal_for_hour(LifeAnimals *life, u64 hour, const EnergyBudget *budget,
                                            const DebState *state, Posture *posture, bool *posture_forced)
{
    const Animal *previous = &life->animals[life->current_animal].animal;
    if (!life->cycle_changes || !select_animal(life, hour, budget, state))
    {
        return 0;
    }
    LifeAnimal *next = &life->animals[life->current_animal];
    if (budget)
    {
        set_standard_mass(&next->animal, body_standard_mass_g(current_parameters(life), budget, state));
    }
    *posture = posture_after(&next->animal, previous, posture, next->has_behaviour, posture_forced);
    return previous;
}

static LifeAnimals make_life_animals(const LifeCycle *cycle, const Habitat *habitat, const EnergyBudget *budget,
                                     const DebState *state, Arena *arena)
{
    LifeAnimals life = {};
    life.cycle = cycle;
    life.cycle_changes = cycle_changes(cycle);
    life.animals = push_array(arena, LifeAnimal, parameter_set_count(cycle));
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        u64 same = life.animal_count;
        for (u64 j = 0; j < i; ++j)
        {
            if (!first_difference(parameter_set(cycle, i), parameter_set(cycle, j), compare_every_value))
            {
                same = life.animal_of_set[j];
                break;
            }
        }
        life.animal_of_set[i] = same;
        if (same < life.animal_count)
        {
            continue;
        }
        const Parameters *pars = parameter_set(cycle, i);
        LifeAnimal *one = &life.animals[life.animal_count];
        *one = {};
        ++life.animal_count;
        one->animal = make_animal(pars, parameter_set_options(cycle, i),
                                  budget ? body_standard_mass_g(pars, budget, state) : pars->standard_mass_g);
        if (failed())
        {
            return {};
        }
        one->has_behaviour = habitat != 0;
        if (habitat)
        {
            one->rules = make_behaviour_rules(pars, &one->animal, habitat);
        }
    }
    select_animal(&life, 0, budget, state);
    return life;
}

static bool drinks_as(const LifeCycle *cycle, Drinking how)
{
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        const Drinking drinking = parameter_set_options(cycle, i)->drinking;
        if (how == Drinking_count ? drinking != Drinking_none : drinking == how)
        {
            return true;
        }
    }
    return false;
}

static bool drinks_at_all(const LifeCycle *cycle)
{
    return drinks_as(cycle, Drinking_count);
}

// ---- values for every parameter set (the command line) ----

inline void read_everywhere(LifeCycle *cycle, const char *path, const char *kind, Arena *arena)
{
    const ValueLines lines = read_plain_value_lines(path, arena);
    for (u64 i = 0; i < lines.count && !failed(); ++i)
    {
        for (u64 s = 0; s < parameter_set_count(cycle) && !failed(); ++s)
        {
            set_parameter_line((Parameters *)parameter_set(cycle, s), path, &lines.lines[i], kind, arena);
        }
    }
}

inline void set_everywhere(LifeCycle *cycle, const char *key, const char *value, Arena *arena)
{
    for (u64 s = 0; s < parameter_set_count(cycle) && !failed(); ++s)
    {
        set_parameter((Parameters *)parameter_set(cycle, s), key, value, arena);
    }
}
