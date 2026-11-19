#include "behaviour.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <string.h>

#include "../base/profiler.h"
#include "decision.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"
#include "../parameters/keywords.h"
#include "../parameters/parameters.h"

static LongText describe_choice(const Choice *choice, const Microclimate *climate, const Animal *animal)
{
    LongText text = {};
    const Microhabitat *microhabitat = &choice->place.microhabitat;
    switch (microhabitat->kind)
    {
        case MicrohabitatKind_surface:
        {
            append_long_text(&text, "the surface at %.1f%% shade", choice->place.shade_percent);
            break;
        }
        case MicrohabitatKind_retreat:
        {
            append_long_text(&text, "a retreat %g cm deep under %s ground",
                             climate->depths_cm.numbers[microhabitat->soil_depth_index],
                             microhabitat->shaded_ground ? "shaded" : "open");
            break;
        }
        case MicrohabitatKind_water:
        {
            append_long_text(&text, "the water at depth fraction %.3f", choice->place.water_depth_fraction);
            break;
        }
        case MicrohabitatKind_count:
        {
            assert(false && "not a microhabitat");
            break;
        }
    }
    const char *orientation = "";
    switch (choice->posture.orientation)
    {
        case Orientation_average:
        {
            break;
        }
        case Orientation_normal_to_sun:
        {
            orientation = ", normal to the sun";
            break;
        }
        case Orientation_parallel_to_sun:
        {
            orientation = ", parallel to the sun";
            break;
        }
        case Orientation_count:
        {
            assert(false && "not an orientation");
            break;
        }
    }
    const char *state = "";
    if (choice->posture.body_state != 0)
    {
        assert(choice->posture.body_state < animal->body_states.count);
        state = animal->body_states.states[choice->posture.body_state].name;
    }
    append_long_text(&text, "%s%s%s", orientation, state[0] ? ", " : "", state);
    return text;
}

static bool same_choice(const Choice *a, const Choice *b)
{
    return same_place(&a->place, &b->place) && same_posture(&a->posture, &b->posture);
}

static BehaviourRules make_behaviour_rules(const Parameters *pars, const Animal *animal, const Habitat *habitat)
{
    BehaviourRules rules = {};
    const Microclimate *climate = habitat->microclimate;
    // the usual place (its ground at the surface the soil surface, as behaviour needs: check_parameters)
    rules.usual_choice.place = usual_place(pars, climate);
    rules.usual_choice.posture = animal->usual_posture;
    if (rules.usual_choice.place.microhabitat.kind == MicrohabitatKind_surface)
    {
        check_shade(climate, pars->shade_percent);
    }
    if (failed())
    {
        return {};
    }

    rules.water_depth_fraction_min = pars->water_depth_range.numbers[0]; // two (check_each_value)
    rules.water_depth_fraction_max = pars->water_depth_range.numbers[1];
    rules.active_at_surface = has_keyword(&pars->active_places, ActivePlace_surface);
    rules.active_in_water = has_keyword(&pars->active_places, ActivePlace_water);
    rules.thermoregulation = has_keyword(&pars->regulation, Regulation_temperature);
    rules.hydroregulation = has_keyword(&pars->regulation, Regulation_water);
    if (rules.active_in_water && !require_water(climate, "active_places: water"))
    {
        return {};
    }

    const KeywordArray *refuges = &pars->refuges;
    // retreat_depths_cm empty: every soil depth below the surface
    f64 depths[max_retreat_depths];
    u64 depth_count = 0;
    if (has_keyword(refuges, Refuge_soil))
    {
        if (pars->retreat_depths_cm.count == 0)
        {
            depth_count = soil_depths_below_surface(climate, depths, array_count(depths));
        }
        else
        {
            depth_count = pars->retreat_depths_cm.count;
            memcpy(depths, pars->retreat_depths_cm.numbers, depth_count * sizeof(f64));
        }
    }
    sort_increasing(depths, depth_count);
    if (depth_count > 0 && has_keyword(&pars->retreat_ground, RetreatGround_shaded) && !require_shaded_ground(climate))
    {
        return {};
    }
    for (u64 i = 0; i < depth_count; ++i) // each depth under each ground of retreat_ground, in its order
    {
        const u64 soil_depth_index = find_soil_depth_index(climate, depths[i], "retreat_depths_cm");
        for (u64 ground_index = 0; ground_index < pars->retreat_ground.count; ++ground_index)
        {
            rules.retreats[rules.retreat_count++] = {MicrohabitatKind_retreat, soil_depth_index,
                                                     pars->retreat_ground.keywords[ground_index] ==
                                                         RetreatGround_shaded};
        }
    }

    for (u64 refuge_index = 0; refuge_index < refuges->count; ++refuge_index)
    {
        if (refuges->keywords[refuge_index] == Refuge_soil)
        {
            memcpy(rules.refuges + rules.refuge_count, rules.retreats, rules.retreat_count * sizeof(Microhabitat));
            rules.refuge_count += rules.retreat_count;
        }
        else if (require_water(climate, "refuges: water"))
        {
            rules.refuges[rules.refuge_count++] = {MicrohabitatKind_water, 0, false};
        }
    }

    // T_pref is between the voluntary limits (check_parameters)
    const f64 precision = pars->temperature_precision;
    const f64 t_pref = pars->temperature_preferred_C;
    rules.target_low_C = t_pref - (1.0 - precision) * (t_pref - pars->temperature_voluntary_min_C);
    rules.target_high_C = t_pref + (1.0 - precision) * (pars->temperature_voluntary_max_C - t_pref);
    return rules;
}

static InputsByKind inputs_everywhere(const BodyInputs *inputs)
{
    InputsByKind by_kind = {};
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        by_kind.of_kind[kind] = *inputs;
    }
    return by_kind;
}

// Whether the animal forages in the coming hour: born, in a place of foraging_places, not
// satiated, and within the same limits as is_active (hydration: m / W).
static bool forages(const Parameters *pars, bool born, MicrohabitatKind kind, f64 temperature_core_C, f64 hydration,
                    bool satiated)
{
    const bool can = has_keyword(&pars->foraging_places, kind);
    return born && can && !satiated && within_voluntary_limits(pars, temperature_core_C, hydration);
}

static IntervalPlans plan_interval(const Parameters *pars, const Parameters *shared_settings,
                                   const EnergyBudget *budget, const DebState *state, const Conditions *conditions,
                                   f64 temperature_core_C, f64 hydration, bool satiated, const BodyInputs *inputs)
{
    IntervalPlans plans = {};
    plans.inputs = inputs_everywhere(inputs);
    if (!budget)
    {
        return plans;
    }
    // feeding: born, and not in the climax of a metamorphosis (romoli), which does not feed
    const AllocationRule rule = make_allocation_rule(budget, state->maturity_J, temperature_core_C);
    const bool born = feeds(budget_phase(budget, state), &rule);
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        plans.foraging[kind] = forages(pars, born, (MicrohabitatKind)kind, temperature_core_C, hydration, satiated);
        // f = deb_f X / (X + K)
        plans.food_f[kind] = functional_response(pars, food_density(pars, conditions, (MicrohabitatKind)kind));
        const DebFlows rates =
            deb_flows_per_day(budget, state, plans.foraging[kind], plans.food_f[kind], temperature_core_C);
        set_body_inputs_from_budget(shared_settings, budget, &rates, &plans.inputs.of_kind[kind]);
    }
    return plans;
}

// within the voluntary temperatures (where a clutch is laid)
static bool within_voluntary_temperatures(const Parameters *pars, f64 temperature_core_C)
{
    return temperature_core_C >= pars->temperature_voluntary_min_C &&
           temperature_core_C <= pars->temperature_voluntary_max_C;
}

static bool within_voluntary_limits(const Parameters *pars, f64 temperature_core_C, f64 hydration)
{
    return within_voluntary_temperatures(pars, temperature_core_C) && hydration >= pars->hydration_voluntary_min;
}

static bool can_spawn(const Parameters *pars, f64 temperature_core_C, MicrohabitatKind kind)
{
    return within_voluntary_temperatures(pars, temperature_core_C) && has_keyword(&pars->spawning_places, kind);
}

static bool is_active(const BehaviourRules *rules, const Animal *animal, const Choice *choice, f64 temperature_core_C,
                      f64 body_mass_kg)
{
    const MicrohabitatKind kind = choice->place.microhabitat.kind;
    return ((kind == MicrohabitatKind_surface && rules->active_at_surface) ||
            (kind == MicrohabitatKind_water && rules->active_in_water)) &&
           within_voluntary_limits(&animal->parameters, temperature_core_C, body_mass_kg / animal->standard_mass_kg);
}

static Choice choose_place(const BehaviourRules *rules, BehaviourMemory *memory, const Animal *animal,
                           const InputsByKind *inputs, const Habitat *habitat, ConditionsCache *cache, u64 hour,
                           f64 time_s, f64 next_time_s, f64 temperature_core_C, f64 body_mass_kg, const Choice *current,
                           f64 time_since_contact_s)
{
    TimeBlock("behaviour decision");
    TemporaryMemory temporary = begin_temporary_memory(memory->arena);
    Decision decision = {rules, memory, animal, inputs, habitat, cache, ""};
    Choice chosen = decide_choice(&decision, hour, time_s, next_time_s, temperature_core_C, body_mass_kg, current,
                                  time_since_contact_s);
    end_temporary_memory(temporary);
    return chosen; // as decided, as explain records it (settle_choice takes it to the hour's shade)
}

static bool blocked_by_ice(const Animal *animal, const Microclimate *climate, u64 hour, const Choice *from,
                           const Choice *to)
{
    // into the water or out of it: the ice closes the pond both ways
    return (to->place.microhabitat.kind == MicrohabitatKind_water) !=
               (from->place.microhabitat.kind == MicrohabitatKind_water) &&
           pond_is_iced(climate, hour) && !animal->parameters.enters_water_under_ice;
}

static Choice start_choice(const BehaviourRules *rules, const Animal *animal)
{
    if (rules)
    {
        return rules->usual_choice;
    }
    Choice choice = {};
    choice.posture = animal->usual_posture;
    return choice;
}

static void count_hour(BehaviourCounts *counts, const Choice *choice, f64 hours, bool active)
{
    counts->hours_by_kind[choice->place.microhabitat.kind] += hours;
    if (active)
    {
        counts->hours_active += hours;
    }
}

static void count_place_change(BehaviourCounts *counts, bool same_choice, bool posture_forced)
{
    counts->place_changes += !same_choice || posture_forced ? 1 : 0;
}

static void count_hours_until(BehaviourCounts *counts, const BehaviourCounts *before, f64 fraction)
{
    f64 BehaviourCounts::*const hours[] = {&BehaviourCounts::hours_active, &BehaviourCounts::hours_dry_bed,
                                           &BehaviourCounts::hours_waiting_ice};
    for (u64 i = 0; i < array_count(hours); ++i)
    {
        counts->*hours[i] = before->*hours[i] + fraction * (counts->*hours[i] - before->*hours[i]);
    }
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        counts->hours_by_kind[kind] =
            before->hours_by_kind[kind] + fraction * (counts->hours_by_kind[kind] - before->hours_by_kind[kind]);
    }
}

static Choice choice_on_dry_pond(const Animal *animal)
{
    return surface_choice(animal->parameters.shade_percent, &animal->usual_posture);
}

static bool settle_choice(const BehaviourRules *rules, const Animal *animal, const Microclimate *climate, u64 hour,
                          f64 hours, const Choice *current, Choice *next, BehaviourCounts *counts)
{
    // the shade the conditions of the hour take (the usual shade, or one kept, may be outside it)
    place_at_hour(&next->place, climate, hour);
    const bool dry = !pond_has_water(climate, hour);
    Choice bed = choice_on_dry_pond(animal);
    place_at_hour(&bed.place, climate, hour);
    if (next->place.microhabitat.kind == MicrohabitatKind_water && dry)
    {
        if (animal->parameters.on_dry_pond == OnDryPond_stop)
        {
            return false;
        }
        *next = bed;
        counts->on_dry_bed = true;
    }
    else if (!dry || !same_choice(next, &bed))
    {
        counts->on_dry_bed = false;
    }
    if (counts->on_dry_bed)
    {
        counts->hours_dry_bed += hours;
    }
    // it does not move into or out of water under ice (enters_water_under_ice)
    if (blocked_by_ice(animal, climate, hour, current, next))
    {
        *next = *current;
    }
    if (rules->usual_choice.place.microhabitat.kind == MicrohabitatKind_water &&
        blocked_by_ice(animal, climate, hour, next, &rules->usual_choice))
    {
        counts->hours_waiting_ice += hours; // its usual place, the water, is closed by ice
    }
    place_at_hour(&next->place, climate, hour); // and that of where it stays at the ice, or an egg's place
    return true;
}
