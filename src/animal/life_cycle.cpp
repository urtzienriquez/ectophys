#include "life_cycle.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <string.h>

#include "../environment/microhabitats.h"

// the values every set must share; deb_K only shapes the functional response of the animal of the hour
static bool must_be_shared(const char *name)
{
    return strcmp(parameter_kind(name), "parameters") != 0 ||
           (strncmp(name, "deb_", 4) == 0 && strcmp(name, "deb_K") != 0);
}

static bool compare_every_value(const char *)
{
    return true;
}

inline Stage parse_stage(const char *name)
{
    return (Stage)choose_option("stage", name, stage_names, Stage_count, "");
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

static bool cycle_changes(const LifeCycle *cycle)
{
    if (cycle->period_count > 0)
        return true;
    for (u64 i = 1; i < Stage_count; ++i)
    {
        if (first_difference(&cycle->stages[0], &cycle->stages[i], compare_every_value))
            return true;
    }
    return false;
}

static Stage life_stage(const EnergyBudget *budget, const DebState *state)
{
    const DebStage stage = deb_stage(budget, state);
    if (stage == DebStage_embryo)
        return Stage_embryo;
    if (stage == DebStage_adult)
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
        staged = staged || first_difference(first, &cycle->stages[i], compare_every_value) != 0;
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
    if (first->deb && first->deb_E_Hj > 0.0 &&
        !(first->deb_E_Hb < first->deb_E_Hj && first->deb_E_Hj < first->deb_E_Hp))
    {
        fail("deb_E_Hj must be between deb_E_Hb and deb_E_Hp");
        return;
    }
}

static u64 parameter_set_of_hour(const LifeCycle *cycle, u64 hour, const EnergyBudget *budget, const DebState *state)
{
    // a carried embryo (viviparous) takes the adult's set
    const Stage stage = budget && state && !carried_by_mother(budget, state) ? life_stage(budget, state) : Stage_adult;
    for (u64 i = 0; i < cycle->period_count; ++i)
    {
        const Period *period = &cycle->periods[i];
        if (hour >= period->hour_count || !period->hours[hour])
            continue;
        bool applies = period->stage_count == 0;
        for (u64 stage_index = 0; stage_index < period->stage_count; ++stage_index)
        {
            const Stage period_stage = period->stages[stage_index];
            applies = applies || period_stage == stage;
        }
        if (applies)
            return Stage_count + i;
    }
    return (u64)stage;
}

static f64 body_standard_mass_g(const Parameters *pars, const EnergyBudget *budget, const DebState *state)
{
    return carried_by_mother(budget, state) ? pars->standard_mass_g : deb_masses(budget, state).total_g;
}

static bool egg_stays_put(const EnergyBudget *budget, const DebState *state)
{
    return budget && deb_stage(budget, state) == DebStage_embryo && !is_viviparous(budget);
}

static const BehaviourRules *behaviour_of(const LifeAnimal *animal)
{
    return animal->has_behaviour ? &animal->rules : 0;
}

static bool select_animal(LifeAnimals *life, u64 hour, const EnergyBudget *budget, const DebState *state)
{
    life->current_set = parameter_set_of_hour(life->cycle, hour, budget, state);
    const u64 next = life->animal_of_set[life->current_set];
    if (next == life->current_animal)
        return false;
    life->current_animal = next;
    return true;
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
        for (u64 j = 0; j < i && life.cycle_changes; ++j)
        {
            if (!first_difference(parameter_set(cycle, i), parameter_set(cycle, j), compare_every_value))
            {
                same = life.animal_of_set[j];
                break;
            }
        }
        if (!life.cycle_changes && i > 0)
            same = 0;
        life.animal_of_set[i] = same;
        if (same < life.animal_count)
            continue;
        const Parameters *pars = parameter_set(cycle, i);
        LifeAnimal *one = &life.animals[life.animal_count];
        *one = {};
        life.parameters[life.animal_count++] = pars;
        one->animal = make_animal(pars, budget ? body_standard_mass_g(pars, budget, state) : pars->standard_mass_g);
        if (failed())
            return {};
        one->has_behaviour = habitat != 0;
        if (habitat)
            one->rules = make_behaviour_rules(pars, &one->animal, habitat);
    }
    select_animal(&life, 0, budget, state);
    return life;
}
