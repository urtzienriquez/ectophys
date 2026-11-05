#include "life_cycle.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <string.h>

#include "../environment/microhabitats.h"

// the values every set must share; deb_K only shapes the functional response of the animal of the hour
static bool shared(const char *name)
{
    return strcmp(parameter_kind(name), "parameters") != 0 ||
           (strncmp(name, "deb_", 4) == 0 && strcmp(name, "deb_K") != 0);
}

static bool every(const char *)
{
    return true;
}

inline Stage parse_stage(const char *name_text)
{
    return (Stage)choose("stage", name_text, stage_names, Stage_count, "");
}

static LifeCycle single_animal(const Parameters *parameters)
{
    LifeCycle cycle = {};
    for (u64 stage_index = 0; stage_index < array_count(cycle.stages); ++stage_index)
    {
        Parameters *stage = &cycle.stages[stage_index];
        *stage = *parameters;
    }
    return cycle;
}

static bool changes(const LifeCycle *cycle)
{
    if (cycle->period_count > 0)
        return true;
    for (u64 i = 1; i < Stage_count; ++i)
    {
        if (first_difference(&cycle->stages[0], &cycle->stages[i], every))
            return true;
    }
    return false;
}

static Stage life_stage(const EnergyBudget *budget, const DebState *state)
{
    const s32 stage = life_stage_index(budget, state); // 0 embryo, 1 juvenile, 2 adult
    if (stage == 0)
        return Stage_embryo;
    if (stage == 2)
        return Stage_adult;
    const f64 metamorphosis = budget->parameters.deb_E_Hj;
    return metamorphosis > 0.0 && state->maturity_J < metamorphosis ? Stage_larva : Stage_juvenile;
}

static void check_life_cycle(const LifeCycle *cycle, u64 hours)
{
    const Parameters *first = &cycle->stages[0];
    bool staged = false;
    for (u64 i = 1; i < Stage_count; ++i)
    {
        staged = staged || first_difference(first, &cycle->stages[i], every) != 0;
    }
    if (staged && !first->deb)
    {
        fail("stages with different parameters need the energy budget (deb = std or romoli), which sets the stage");
        return;
    }
    for (u64 period_index = 0; period_index < cycle->period_count; ++period_index)
    {
        const Period *period = &cycle->periods[period_index];
        if (period->hour_count != hours)
        {
            fail("period %s: its hours must be one per hour of the microclimate", period->name);
            return;
        }
        if (period->stage_count > 0 && !first->deb)
        {
            fail("period %s: stages need the energy budget (deb = std or romoli)", period->name);
            return;
        }
    }
    // every set's microhabitat must be known
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        microhabitat_kind(parameter_set(cycle, i)->microhabitat);
    }
    if (failed())
        return;
    for (u64 i = 1; i < parameter_set_count(cycle); ++i)
    {
        const char *different = first_difference(first, parameter_set(cycle, i), shared);
        if (different)
        {
            fail("%s %s: %s differs; the stages and periods share the settings, the environment conditions and the "
                 "parameters of the energy budget",
                 i < Stage_count ? "stage" : "period",
                 i < Stage_count ? stage_names[i] : cycle->periods[i - Stage_count].name, different);
            return;
        }
    }
    if (first->deb && first->deb_E_Hj > 0.0 &&
        !(first->deb_E_Hb < first->deb_E_Hj && first->deb_E_Hj < first->deb_E_Hp))
    {
        fail("deb_E_Hj must be between deb_E_Hb and deb_E_Hp");
        return;
    }
}

static u64 select_set(const LifeCycle *cycle, u64 hour, const EnergyBudget *budget, const DebState *state)
{
    // a carried embryo (viviparous) takes the adult's set
    const Stage stage = budget && state && !carried_by_mother(budget, state) ? life_stage(budget, state) : Stage_adult;
    for (u64 i = 0; i < cycle->period_count; ++i)
    {
        const Period *period = &cycle->periods[i];
        if (hour >= period->hour_count || !period->hours[hour])
            continue;
        bool applies = period->stage_count == 0;
        for (u64 s_index = 0; s_index < period->stage_count; ++s_index)
        {
            Stage s = period->stages[s_index];
            applies = applies || s == stage;
        }
        if (applies)
            return Stage_count + i;
    }
    return (u64)stage;
}

static f64 body_standard_mass_g(const Parameters *p, const EnergyBudget *budget, const DebState *s)
{
    return carried_by_mother(budget, s) ? p->standard_mass_g : masses(budget, s).total_g;
}

static bool egg_stays_put(const EnergyBudget *budget, const DebState *s)
{
    return budget && life_stage_index(budget, s) == 0 && !viviparous(budget);
}

static const BehaviourRules *behaviour_of(const LifeAnimal *animal)
{
    return animal->has_behaviour ? &animal->rules : 0;
}

static bool select_animal(LifeAnimals *life, u64 hour, const EnergyBudget *budget, const DebState *state)
{
    life->set = select_set(life->cycle, hour, budget, state);
    const u64 next = life->animal_of_set[life->set];
    if (next == life->current)
        return false;
    life->current = next;
    return true;
}

static LifeAnimals make_life_animals(const LifeCycle *cycle, const PlaceConditions *places, const EnergyBudget *budget,
                                     const DebState *state, Arena *arena)
{
    LifeAnimals life = {};
    life.cycle = cycle;
    life.changes = changes(cycle);
    life.animals = push_array(arena, LifeAnimal, parameter_set_count(cycle));
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        u64 same = life.animal_count;
        for (u64 j = 0; j < i && life.changes; ++j)
        {
            if (!first_difference(parameter_set(cycle, i), parameter_set(cycle, j), every))
            {
                same = life.animal_of_set[j];
                break;
            }
        }
        if (!life.changes && i > 0)
            same = 0;
        life.animal_of_set[i] = same;
        if (same < life.animal_count)
            continue;
        const Parameters *p = parameter_set(cycle, i);
        LifeAnimal *one = &life.animals[life.animal_count];
        *one = {};
        life.parameters[life.animal_count++] = p;
        one->animal = make_animal(p, budget ? body_standard_mass_g(p, budget, state) : p->standard_mass_g);
        if (failed())
            return {};
        one->has_behaviour = places != 0;
        if (places)
            one->rules = make_behaviour_rules(p, &one->animal, places);
    }
    select_animal(&life, 0, budget, state);
    return life;
}
