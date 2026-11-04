#include "life_cycle.h"
#include "types.h"
#include "errors.h"

#include <string>
#include <string.h>

#include "../microhabitats/microhabitats.h"

// the values every set must share: the settings, the environment conditions, and the
// parameters of the energy budget (not the half-saturation coefficient deb_K, which only
// turns the food density into the functional response of the animal of the hour)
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
    for (Parameters &stage : cycle.stages)
        stage = *parameters;
    return cycle;
}

static bool changes(const LifeCycle *cycle)
{
    if (!cycle->periods.empty())
        return true;
    for (u64 i = 1; i < Stage_count; ++i)
    {
        if (!first_difference(&cycle->stages[0], &cycle->stages[i], every).empty())
            return true;
    }
    return false;
}

static Stage life_stage(const EnergyBudget *budget, const DebState *state)
{
    const s32 stage = life_stage_index(budget, state); // 0 embryo (E_H < E_Hb), 1 juvenile, 2 adult (E_H >= E_Hp)
    if (stage == 0)
        return Stage_embryo;
    if (stage == 2)
        return Stage_adult;
    const f64 metamorphosis = budget->parameters.deb_E_Hj;
    return metamorphosis > 0.0 && state->maturity_J < metamorphosis ? Stage_larva : Stage_juvenile;
}

static void check_life_cycle(const LifeCycle *cycle, u64 hours)
{
    const Parameters &first = cycle->stages[0];
    bool staged = false;
    for (u64 i = 1; i < Stage_count; ++i)
    {
        staged = staged || !first_difference(&first, &cycle->stages[i], every).empty();
    }
    if (staged && !first.deb)
    {
        fail("stages with different parameters need the energy budget (deb = std or romoli), which sets the stage");
        return;
    }
    for (const Period &period : cycle->periods)
    {
        if (period.hours.size() != hours)
        {
            fail("period %s: its hours must be one per hour of the microclimate", period.name.c_str());
            return;
        }
        if (!period.stages.empty() && !first.deb)
        {
            fail("period %s: stages need the energy budget (deb = std or romoli)", period.name.c_str());
            return;
        }
    }
    // the usual place of every parameter set is a kind of microhabitat (the runs ask its kind
    // every hour)
    for (u64 i = 0; i < parameter_set_count(cycle); ++i)
    {
        microhabitat_kind(parameter_set(cycle, i)->microhabitat.c_str());
    }
    if (failed()) // the first unknown microhabitat
        return;
    for (u64 i = 1; i < parameter_set_count(cycle); ++i)
    {
        const std::string different = first_difference(&first, parameter_set(cycle, i), shared);
        if (!different.empty())
        {
            const std::string which = i < Stage_count ? std::string("stage ") + stage_names[i]
                                                      : "period " + cycle->periods[i - Stage_count].name;
            fail("%s: %s differs; the stages and periods share the settings, the environment conditions and the "
                 "parameters of the energy budget",
                 which.c_str(), different.c_str());
            return;
        }
    }
    if (first.deb && first.deb_E_Hj > 0.0 && !(first.deb_E_Hb < first.deb_E_Hj && first.deb_E_Hj < first.deb_E_Hp))
    {
        fail("deb_E_Hj must be between deb_E_Hb and deb_E_Hp");
        return;
    }
}

static u64 select_set(const LifeCycle *cycle, u64 hour, const EnergyBudget *budget, const DebState *state)
{
    // an embryo carried by its mother (viviparous) is in the body of an adult: the adult's set
    const Stage stage = budget && state && !carried_by_mother(budget, state) ? life_stage(budget, state) : Stage_adult;
    for (u64 i = 0; i < cycle->periods.size(); ++i)
    {
        const Period &period = cycle->periods[i];
        if (hour >= period.hours.size() || !period.hours[hour])
            continue;
        bool applies = period.stages.empty();
        for (Stage s : period.stages)
            applies = applies || s == stage;
        if (applies)
            return Stage_count + i;
    }
    return (u64)stage;
}
