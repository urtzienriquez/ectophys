#include "life_cycle.h"

#include <stdexcept>

namespace ectophys
{

namespace
{

// the values every set must share: the settings, the environment conditions, and the
// parameters of the energy budget (not the half-saturation coefficient deb_K, which only
// turns the food density into the functional response of the animal of the hour)
bool shared(const char *name_text)
{
    const std::string name = name_text;
    return std::string(parameter_kind(name.c_str())) != "parameters" ||
           (name.compare(0, 4, "deb_") == 0 && name != "deb_K");
}

bool every(const char *)
{
    return true;
}

} // namespace

const char *stage_name(Stage stage)
{
    switch (stage)
    {
    case Stage::embryo:
        return "embryo";
    case Stage::larva:
        return "larva";
    case Stage::juvenile:
        return "juvenile";
    case Stage::adult:
        return "adult";
    }
    return "";
}

Stage parse_stage(const char *name_text)
{
    const std::string name = name_text;
    if (name == "embryo")
        return Stage::embryo;
    if (name == "larva")
        return Stage::larva;
    if (name == "juvenile")
        return Stage::juvenile;
    if (name == "adult")
        return Stage::adult;
    throw std::invalid_argument("stage must be embryo, larva, juvenile or adult, not " + name);
}

LifeCycle single_animal(const Parameters *parameters)
{
    LifeCycle cycle = {};
    cycle.stages.fill(*parameters);
    return cycle;
}

bool changes(const LifeCycle *cycle)
{
    if (!cycle->periods.empty())
        return true;
    for (size_t i = 1; i < stage_count; ++i)
    {
        if (!first_difference(&cycle->stages[0], &cycle->stages[i], every).empty())
            return true;
    }
    return false;
}

Stage life_stage(const EnergyBudget *budget, const DebState *state)
{
    const int stage = life_stage_index(budget, state); // 0 embryo (E_H < E_Hb), 1 juvenile, 2 adult (E_H >= E_Hp)
    if (stage == 0)
        return Stage::embryo;
    if (stage == 2)
        return Stage::adult;
    const double metamorphosis = budget->parameters.deb_E_Hj;
    return metamorphosis > 0.0 && state->maturity_J < metamorphosis ? Stage::larva : Stage::juvenile;
}

void check_life_cycle(const LifeCycle *cycle, size_t hours)
{
    const Parameters &first = cycle->stages[0];
    bool staged = false;
    for (size_t i = 1; i < stage_count; ++i)
    {
        staged = staged || !first_difference(&first, &cycle->stages[i], every).empty();
    }
    if (staged && !first.deb)
    {
        throw std::invalid_argument(
            "stages with different parameters need the energy budget (deb = std or romoli), which sets the stage");
    }
    for (const Period &period : cycle->periods)
    {
        if (period.hours.size() != hours)
        {
            throw std::invalid_argument("period " + period.name +
                                        ": its hours must be one per hour of the microclimate");
        }
        if (!period.stages.empty() && !first.deb)
        {
            throw std::invalid_argument("period " + period.name +
                                        ": stages need the energy budget (deb = std or romoli)");
        }
    }
    for (size_t i = 1; i < cycle->sets(); ++i)
    {
        const std::string different = first_difference(&first, cycle->set(i), shared);
        if (!different.empty())
        {
            const std::string which = i < stage_count ? std::string("stage ") + stage_name(static_cast<Stage>(i))
                                                      : "period " + cycle->periods[i - stage_count].name;
            throw std::invalid_argument(
                which + ": " + different +
                " differs; the stages and periods share the settings, the environment conditions "
                "and the parameters of the energy budget");
        }
    }
    if (first.deb && first.deb_E_Hj > 0.0 && !(first.deb_E_Hb < first.deb_E_Hj && first.deb_E_Hj < first.deb_E_Hp))
    {
        throw std::invalid_argument("deb_E_Hj must be between deb_E_Hb and deb_E_Hp");
    }
}

size_t select_set(const LifeCycle *cycle, size_t hour, const EnergyBudget *budget, const DebState *state)
{
    // an embryo carried by its mother (viviparous) is in the body of an adult: the adult's set
    const Stage stage = budget && state && !carried_by_mother(budget, state) ? life_stage(budget, state) : Stage::adult;
    for (size_t i = 0; i < cycle->periods.size(); ++i)
    {
        const Period &period = cycle->periods[i];
        if (hour >= period.hours.size() || !period.hours[hour])
            continue;
        bool applies = period.stages.empty();
        for (Stage s : period.stages)
            applies = applies || s == stage;
        if (applies)
            return stage_count + i;
    }
    return static_cast<size_t>(stage);
}

} // namespace ectophys
