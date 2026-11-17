#include "behaviour.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "../balance/skin_balance.h"
#include "../base/numbers.h"
#include "../base/profiler.h"
#include "decision.h"
#include "../environment/conditions.h"
#include "../numerics/root_finding.h"

// within this of the target range counts as in it (the shade is solved to this precision)
const f64 thermal_tolerance_C = 0.05;
const f64 shade_tolerance_percent = 0.5;
const f64 depth_tolerance_fraction = 0.005; // of the pond depth
// shortfalls closer than these are ties
const f64 thermal_tie_C = 0.05;
const f64 hydric_tie = 1e-4;
const f64 wettest_tie_J_kg = 0.01;

static LongText joined_words(const TextList *words)
{
    LongText text = {};
    if (words->count == 0)
    {
        snprintf(text.chars, sizeof(text.chars), "none");
        return text;
    }
    u64 used = 0;
    for (u64 i = 0; i < words->count && used < sizeof(text.chars); ++i)
    {
        used += (u64)maximum(
            snprintf(text.chars + used, sizeof(text.chars) - used, "%s%s", i ? ", " : "", words->texts[i]), 0);
    }
    return text;
}

static LongText describe_choice(const Choice *choice, const Microclimate *climate, const Animal *animal)
{
    LongText text = {};
    u64 used = 0;
    const Microhabitat *microhabitat = &choice->place.microhabitat;
    switch (microhabitat->kind)
    {
        case MicrohabitatKind_surface:
        {
            used = (u64)snprintf(text.chars, sizeof(text.chars), "the surface at %.1f%% shade",
                                 choice->place.shade_percent);
            break;
        }
        case MicrohabitatKind_retreat:
        {
            used = (u64)snprintf(text.chars, sizeof(text.chars), "a retreat %g cm deep under %s ground",
                                 climate->depths_cm.values[microhabitat->soil_depth_index],
                                 microhabitat->shaded_ground ? "shaded" : "open");
            break;
        }
        case MicrohabitatKind_water:
        {
            used = (u64)snprintf(text.chars, sizeof(text.chars), "the water at depth fraction %.3f",
                                 choice->place.water_depth_fraction);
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
        assert(choice->posture.body_state < animal->body_state_count);
        state = animal->body_states[choice->posture.body_state].name;
    }
    if (used < sizeof(text.chars))
    {
        snprintf(text.chars + used, sizeof(text.chars) - used, "%s%s%s", orientation, state[0] ? ", " : "", state);
    }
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
    // the ground of the usual place at the surface: the soil node substrate_soil_node (1 = the
    // soil surface); behaviour, which moves the animal, has every surface place on the soil surface
    const u64 substrate = substrate_depth_index(pars);
    if (failed())
    {
        return {};
    }
    if ((pars->thermoregulation || pars->hydroregulation) && substrate != 0)
    {
        fail("with behaviour the ground at the surface is the soil surface (substrate_soil_node = 1)");
        return {};
    }
    // the threshold rules are thresholds on the temperature (water only through a body state for dry)
    if (animal->options.behaviour_active == BehaviourActive_thresholds && pars->hydroregulation &&
        !pars->thermoregulation)
    {
        fail("behaviour_active = thresholds regulates the temperature: regulation must include temperature");
        return {};
    }
    rules.default_choice.place.microhabitat = parse_microhabitat(pars->microhabitat, climate, substrate);
    rules.default_choice.place.shade_percent = pars->shade_percent;
    rules.default_choice.place.water_depth_fraction = pars->water_depth_fraction;
    rules.default_choice.posture = animal->default_posture;
    if (rules.default_choice.place.microhabitat.kind == MicrohabitatKind_surface)
    {
        check_shade(climate, pars->shade_percent);
    }
    if (failed())
    {
        return {};
    }

    const Numbers *range = &pars->water_depth_range;
    if (range->count != 2 ||
        !(0.0 <= range->values[0] && range->values[0] <= range->values[1] && range->values[1] <= 1.0))
    {
        fail("water_depth_range must be two depth fractions, 0 <= shallowest <= deepest <= 1");
        return {};
    }
    rules.water_depth_fraction_min = range->values[0];
    rules.water_depth_fraction_max = range->values[1];
    if (!(pars->water_depth_fraction >= rules.water_depth_fraction_min &&
          pars->water_depth_fraction <= rules.water_depth_fraction_max))
    {
        fail("water_depth_fraction must be within water_depth_range");
        return {};
    }
    const ModelOptions *opts = &animal->options;
    rules.active_at_surface = has_option(&opts->active_places, ActivePlace_surface);
    rules.active_in_water = has_option(&opts->active_places, ActivePlace_water);
    if (rules.active_in_water && !climate_has_water(climate))
    {
        fail("active_places: water needs the water temperature in the microclimate");
        return {};
    }
    if (!rules.active_at_surface && rules.default_choice.place.microhabitat.kind == MicrohabitatKind_surface &&
        (pars->thermoregulation || pars->hydroregulation))
    {
        fail("an animal that is not active at the surface (active_places) needs another usual place (microhabitat)");
        return {};
    }
    if (rules.active_in_water && opts->behaviour_active == BehaviourActive_thresholds)
    {
        fail("the threshold rules (behaviour_active = thresholds) are for the surface: active_places must be "
             "surface");
        return {};
    }

    const OptionList *refuges = &animal->options.refuges;
    // retreat_depths_cm empty: every soil depth below the surface
    f64 depths[64];
    u64 depth_count = 0;
    if (has_option(refuges, Refuge_soil))
    {
        if (pars->retreat_depths_cm.count > array_count(depths))
        {
            fail("retreat_depths_cm: at most %d depths", (s32)array_count(depths));
            return {};
        }
        if (pars->retreat_depths_cm.count == 0)
        {
            depth_count = soil_depths_below_surface(climate, depths, array_count(depths));
        }
        else
        {
            depth_count = pars->retreat_depths_cm.count;
            memcpy(depths, pars->retreat_depths_cm.values, depth_count * sizeof(f64));
        }
    }
    sort_increasing(depths, depth_count);
    for (u64 i = 0; i < depth_count; ++i)
    {
        f64 depth = depths[i];
        if (depth <= 0.0)
        {
            fail("retreat_depths_cm: retreats must be below the surface");
            return {};
        }
        const u64 soil_depth_index = find_soil_depth_index(climate, depth, "retreat_depths_cm");
        for (u64 ground_index = 0; ground_index < animal->options.retreat_ground.count; ++ground_index)
        {
            const RetreatGround ground = (RetreatGround)animal->options.retreat_ground.values[ground_index];
            if (ground == RetreatGround_shaded && !shaded_ground_available(climate))
            {
                return {};
            }
            Microhabitat retreat = {};
            retreat.kind = MicrohabitatKind_retreat;
            retreat.shaded_ground = ground == RetreatGround_shaded;
            retreat.soil_depth_index = soil_depth_index;
            if (rules.retreat_count == array_count(rules.retreats))
            {
                fail("retreat_depths_cm: at most %d retreats (depths times grounds)", (s32)array_count(rules.retreats));
                return {};
            }
            rules.retreats[rules.retreat_count++] = retreat;
        }
    }

    for (u64 refuge_index = 0; refuge_index < refuges->count; ++refuge_index)
    {
        const Refuge refuge = (Refuge)refuges->values[refuge_index];
        if (refuge == Refuge_soil)
        {
            if (rules.refuge_count + rules.retreat_count > array_count(rules.refuges))
            {
                fail("refuges: at most %d refuges", (s32)array_count(rules.refuges));
                return {};
            }
            for (u64 i = 0; i < rules.retreat_count; ++i)
            {
                rules.refuges[rules.refuge_count++] = rules.retreats[i];
            }
        }
        else
        {
            if (!climate_has_water(climate))
            {
                fail("refuges: water needs the water temperature in the microclimate");
                return {};
            }
            Microhabitat water = {};
            water.kind = MicrohabitatKind_water;
            if (rules.refuge_count == array_count(rules.refuges))
            {
                fail("refuges: at most %d refuges", (s32)array_count(rules.refuges));
                return {};
            }
            rules.refuges[rules.refuge_count++] = water;
        }
    }

    const f64 precision = pars->temperature_precision;
    const f64 t_pref = pars->temperature_preferred_C;
    if (!(pars->temperature_voluntary_min_C <= t_pref && t_pref <= pars->temperature_voluntary_max_C))
    {
        fail("temperature_preferred_C must be between the voluntary minimum and maximum");
        return {};
    }
    if (!(pars->hydration_voluntary_min <= pars->hydration_resume))
    {
        fail("hydration_resume must be at least hydration_voluntary_min");
        return {};
    }
    rules.target_low_C = t_pref - (1.0 - precision) * (t_pref - pars->temperature_voluntary_min_C);
    rules.target_high_C = t_pref + (1.0 - precision) * (pars->temperature_voluntary_max_C - t_pref);
    return rules;
}

static Choice surface_choice(f64 shade_percent, const Posture *posture)
{
    Choice choice = {};
    choice.place.microhabitat.kind = MicrohabitatKind_surface;
    choice.place.shade_percent = shade_percent;
    choice.posture = *posture;
    return choice;
}

static Choice refuge_choice(Decision *decision, const Microhabitat *refuge)
{
    Choice choice = {};
    choice.place.microhabitat = *refuge;
    choice.posture = decision->animal->default_posture;
    if (refuge->kind == MicrohabitatKind_water)
    {
        choice.place.water_depth_fraction = decision->animal->parameters.water_depth_fraction;
    }
    return choice;
}

static Choice water_choice(Decision *decision, f64 depth_fraction)
{
    Choice choice = {};
    choice.place.microhabitat.kind = MicrohabitatKind_water;
    choice.place.water_depth_fraction = depth_fraction;
    choice.posture = decision->animal->default_posture;
    return choice;
}

static bool is_available(Decision *decision, const HourState *hour_state, const Choice *choice)
{
    // the ice closes the pond both ways: into it, and out of it
    if (blocked_by_ice(decision->animal, decision->habitat->microclimate, hour_state->hour, &hour_state->current,
                       choice))
    {
        return false;
    }
    return choice->place.microhabitat.kind != MicrohabitatKind_water ||
           pond_has_water(decision->habitat->microclimate, hour_state->hour);
}

// an option predicted, in the explanation (when explaining), with the step that tried it
static void record_option(Decision *decision, const PredictedChoice *option)
{
    if (!is_explaining(decision))
    {
        return;
    }
    BehaviourExplanation *explanation = decision->memory->explanation;
    if (explanation->option_count < array_count(explanation->options))
    {
        explanation->options[explanation->option_count++] = {*option, decision->step};
    }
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

static IntervalPlans plan_interval(const Parameters *pars, const ModelOptions *opts, const Parameters *shared_settings,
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
    const bool born = deb_stage(budget, state) >= DebStage_juvenile &&
                      !make_allocation_rule(budget, state->maturity_J, temperature_core_C).climax;
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        plans.foraging[kind] =
            forages(pars, opts, born, (MicrohabitatKind)kind, temperature_core_C, hydration, satiated);
        // f = deb_f X / (X + K)
        plans.food_f[kind] = functional_response(pars, food_density(pars, conditions, (MicrohabitatKind)kind));
        const DebFlows rates =
            deb_flows_per_day(budget, state, plans.foraging[kind], plans.food_f[kind], temperature_core_C);
        set_body_inputs_from_budget(shared_settings, budget, &rates, &plans.inputs.of_kind[kind]);
    }
    return plans;
}

// The time on the soil of a place, elapsed_s into the hour: on the soil of the current place, its time
// there so far; on another, a new contact; infinite (at equilibrium) in a steady-state run
static f64 soil_contact_of(const HourState *hour_state, const Choice *choice, f64 elapsed_s)
{
    if (isinf(hour_state->time_since_contact_s))
    {
        return INFINITY;
    }
    return same_soil(&choice->place, &hour_state->current.place) ? hour_state->time_since_contact_s + elapsed_s
                                                                 : elapsed_s;
}

static PredictedChoice predict_option(Decision *decision, const HourState *hour_state, const Choice *choice)
{
    TimeBlock("behaviour prediction");
    const BodyInputs *inputs = &decision->inputs->of_kind[choice->place.microhabitat.kind];
    ++decision->memory->prediction_count;
    const f64 dt = hour_state->duration_s;
    const Conditions conditions =
        conditions_at(decision->habitat, decision->cache, &choice->place, hour_state->conditions_time_s);
    const f64 contact = soil_contact_of(hour_state, choice, 0.5 * hour_state->duration_s); // the hour's middle
    // Eq. 7 linearised at T, dT/dt = (T_ss - T) / tau:
    //   T_ss = T + tau dT/dt,  T(t + dt) = T_ss + (T - T_ss) exp(-dt / tau)
    //   T_mean = T_ss + (T - T_ss) (tau / dt) (1 - exp(-dt / tau))
    // a refill after the choice (drinking = refill) of the water there, a (W - m)
    const f64 standard_mass_kg = decision->animal->standard_mass_kg;
    const f64 body_mass_kg =
        inputs->refilling && conditions.drinking_water_available > 0.0
            ? hour_state->body_mass_kg +
                  conditions.drinking_water_available * maximum(standard_mass_kg - hour_state->body_mass_kg, 0.0)
            : hour_state->body_mass_kg;
    const ConditionsTerms terms = conditions_terms(decision->animal, &conditions, &choice->posture);
    // the shell and the limbs at their steady state for the core: tau takes them as conductances in
    // series without heat capacity, so the rate takes their flows as those of that state (taken at
    // their temperatures of the moment, the rate and tau would not belong together: limbs far from it
    // send the target far beyond any temperature of the place)
    const Fluxes now = fluxes_nodes_steady(decision->animal, inputs, &conditions, &terms, contact,
                                           hour_state->temperature_core_C, body_mass_kg, &choice->posture, true);
    const f64 tau = now.time_constant_s;
    f64 end_temperature = hour_state->temperature_core_C, mean_temperature = hour_state->temperature_core_C;
    f64 steady_temperature = hour_state->temperature_core_C;
    // the whole-body rate: the core alone lags behind the shell
    if (tau > 0.0 && isfinite(tau))
    {
        const f64 target = hour_state->temperature_core_C + tau * now.temperature_body_rate_K_s;
        steady_temperature = target;
        const f64 decay = exp(-dt / tau);
        end_temperature = target + (hour_state->temperature_core_C - target) * decay;
        mean_temperature = target + (hour_state->temperature_core_C - target) * (tau / dt) * (1.0 - decay);
    }
    // theta(t + dt) = (m + m_st dt) / W, m_st at T_mean
    const Fluxes mean = fluxes_nodes_steady(decision->animal, inputs, &conditions, &terms, contact, mean_temperature,
                                            body_mass_kg, &choice->posture, false);
    PredictedChoice option = {};
    option.choice = *choice;
    option.temperature_predicted_C = end_temperature;
    option.temperature_steady_C = steady_temperature;
    // at most full: the run holds the body at m = W (urination)
    option.hydration_predicted = minimum((body_mass_kg + mean.storage_kg_s * dt) / standard_mass_kg, 1.0);
    // zero when the regulation is off
    option.temperature_shortfall_C = decision->animal->parameters.thermoregulation
                                         ? maximum(maximum(decision->rules->target_low_C - end_temperature, 0.0),
                                                   end_temperature - decision->rules->target_high_C)
                                         : 0.0;
    option.hydration_shortfall = decision->animal->parameters.hydroregulation
                                     ? maximum(hour_state->hydration_target - option.hydration_predicted, 0.0)
                                     : 0.0;
    record_option(decision, &option);
    return option;
}

static PredictedChoice predict_steady_state(Decision *decision, const HourState *hour_state, const Choice *choice)
{
    TimeBlock("behaviour prediction");
    ++decision->memory->prediction_count;
    const Conditions conditions =
        conditions_at(decision->habitat, decision->cache, &choice->place, hour_state->conditions_time_s);
    const f64 contact = soil_contact_of(hour_state, choice, 0.5 * hour_state->duration_s); // the hour's middle
    const Fluxes steady = fluxes_at_steady_state(
        decision->animal, &decision->inputs->of_kind[choice->place.microhabitat.kind], &conditions,
        hour_state->hydration, contact, &choice->posture, hour_state->temperature_core_C);
    PredictedChoice option = {};
    option.choice = *choice;
    option.temperature_predicted_C = steady.temperature_core_C;
    option.temperature_steady_C = steady.temperature_core_C;
    option.hydration_predicted = hour_state->hydration;
    // the shortfalls stay 0: the steady state is where it ends up
    record_option(decision, &option);
    return option;
}

static bool meets_targets(const PredictedChoice *option)
{
    return option->temperature_shortfall_C <= thermal_tolerance_C && option->hydration_shortfall <= 0.0;
}

static LongText option_verdict(Decision *decision, const PredictedChoice *option)
{
    LongText text = {};
    const s32 used =
        snprintf(text.chars, sizeof(text.chars), "predicted %s at the end of the hour (steady state %s), hydration %s",
                 degrees_text(option->temperature_predicted_C).chars, degrees_text(option->temperature_steady_C).chars,
                 decimal_text(option->hydration_predicted, 3).chars);
    char *rest = text.chars + used;
    const u64 room = sizeof(text.chars) - (u64)used;
    if (meets_targets(option))
    {
        if (option->temperature_shortfall_C > 0.0)
        {
            snprintf(rest, room, ": meets the targets (within the %g C tolerance)", thermal_tolerance_C);
        }
        else
        {
            snprintf(rest, room, ": meets the targets");
        }
        return text;
    }
    char thermal[64] = {}, hydric[64] = {};
    const bool misses_temperature = option->temperature_shortfall_C > 0.0,
               misses_water = option->hydration_shortfall > 0.0;
    if (misses_temperature)
    {
        snprintf(thermal, sizeof(thermal), "%s %s C",
                 option->temperature_predicted_C > decision->rules->target_high_C ? "too hot by" : "too cold by",
                 decimal_text(option->temperature_shortfall_C, 2).chars);
    }
    if (misses_water)
    {
        snprintf(hydric, sizeof(hydric), "short of water by %s", decimal_text(option->hydration_shortfall, 4).chars);
    }
    if (!misses_temperature && !misses_water) // NaN
    {
        snprintf(rest, room, ": not a number");
    }
    else if (misses_temperature && misses_water)
    {
        snprintf(rest, room, ": %s and %s", thermal, hydric);
    }
    else
    {
        snprintf(rest, room, ": %s", misses_temperature ? thermal : hydric);
    }
    return text;
}

// night: no global radiation; twilight: light with the sun below the horizon; else day
static ActivePeriod period_of_hour(const Microclimate *climate, u64 hour)
{
    if (climate->solar_global_W_m2.values[hour] <= 0.0)
    {
        return ActivePeriod_night;
    }
    if (climate->zenith_deg.values[hour] >= 90.0)
    {
        return ActivePeriod_twilight;
    }
    return ActivePeriod_day;
}

static LongText describe_period(Decision *decision, u64 hour)
{
    const Microclimate *climate = decision->habitat->microclimate;
    const char *period = active_period_names[period_of_hour(climate, hour)];
    LongText text = {};
    snprintf(text.chars, sizeof(text.chars), "%s (global radiation %.0f W/m2, zenith angle %.1f deg)", period,
             climate->solar_global_W_m2.values[hour], climate->zenith_deg.values[hour]);
    return text;
}

static bool is_better(Decision *decision, const PredictedChoice *a, const PredictedChoice *b)
{
    const bool hydration_first = decision->animal->options.regulation_priority == RegulationPriority_hydration;
    // the shortfall of the need with priority, then of the other
    const f64 first_tie = hydration_first ? hydric_tie : thermal_tie_C;
    const f64 second_tie = hydration_first ? thermal_tie_C : hydric_tie;
    const f64 a_first = hydration_first ? a->hydration_shortfall : a->temperature_shortfall_C;
    const f64 b_first = hydration_first ? b->hydration_shortfall : b->temperature_shortfall_C;
    if (fabs(a_first - b_first) > first_tie)
    {
        return a_first < b_first;
    }
    const f64 a_second = hydration_first ? a->temperature_shortfall_C : a->hydration_shortfall;
    const f64 b_second = hydration_first ? b->temperature_shortfall_C : b->hydration_shortfall;
    return a_second < b_second - second_tie;
}

// the option of a choice predicted before in the search, or 0
static const PredictedChoice *predicted_before(const OptionSearch *search, const Choice *choice)
{
    for (u64 i = 0; i < search->predicted_count; ++i)
    {
        if (same_choice(&search->predicted[i].choice, choice))
        {
            return &search->predicted[i];
        }
    }
    return 0;
}

static bool consider_choice(Decision *decision, OptionSearch *search, const HourState *hour_state, const Choice *choice,
                            PredictedChoice *result)
{
    const PredictedChoice *before = predicted_before(search, choice);
    PredictedChoice option;
    if (before)
    {
        // counted and explained as a prediction: the same as predicting it again
        option = *before;
        option.choice = *choice; // as asked (a retreat's shade, which does not count, may differ)
        ++decision->memory->prediction_count;
        record_option(decision, &option);
    }
    else
    {
        option = predict_option(decision, hour_state, choice);
        if (search->predicted_count < array_count(search->predicted))
        {
            search->predicted[search->predicted_count++] = option;
        }
    }
    if (!search->have_best || is_better(decision, &option, &search->best))
    {
        search->best = option;
        search->have_best = true;
    }
    if (same_choice(choice, &hour_state->current))
    {
        search->current = option;
        search->have_current = true;
    }
    if (result)
    {
        *result = option;
    }
    return meets_targets(&option);
}

static Choice best_or_current(Decision *decision, const OptionSearch *search, const HourState *hour_state)
{
    if (!search->have_best)
    {
        if (is_explaining(decision))
        {
            note(decision, "no option was predicted: it stays where it is");
        }
        return hour_state->current;
    }
    const char *first = regulation_priority_names[decision->animal->options.regulation_priority];
    if (search->have_current && !is_better(decision, &search->best, &search->current))
    {
        if (is_explaining(decision))
        {
            note(decision,
                 "no option meets the targets; staying where it is is as good as the best (%s first, "
                 "regulation_priority; ties within %g C and %g of hydration): it stays, %s",
                 first, thermal_tie_C, hydric_tie, option_verdict(decision, &search->current).chars);
        }
        return hour_state->current;
    }
    if (is_explaining(decision))
    {
        note(decision,
             "no option meets the targets: the best, with the smallest shortfall in %s (regulation_priority), then in "
             "the other need: %s, %s",
             first, choice_words(decision, &search->best.choice).chars, option_verdict(decision, &search->best).chars);
    }
    return search->best.choice;
}

static bool can_shelter(Decision *decision)
{
    return decision->animal->options.behaviour_shelter == BehaviourShelter_thresholds
               ? decision->rules->retreat_count > 0
               : decision->rules->refuge_count > 0;
}

static bool try_refuge(Decision *decision, OptionSearch *search, const HourState *hour_state, const Choice *choice)
{
    if (!is_available(decision, hour_state, choice))
    {
        if (is_explaining(decision))
        {
            note(decision, "  %s: not available (the pond is dry, or under ice)", choice_words(decision, choice).chars);
        }
        return false;
    }
    PredictedChoice option = {};
    const bool meets = consider_choice(decision, search, hour_state, choice, &option);
    if (is_explaining(decision))
    {
        note(decision, "  %s: %s%s", choice_words(decision, choice).chars, option_verdict(decision, &option).chars,
             meets ? ": it takes it" : "");
    }
    return meets;
}

struct RankedRefuge
{
    Choice choice;
    f64 outside_C, potential_J_kg;
};

static RankedRefuge rank_refuge(Decision *decision, OptionSearch *search, const HourState *hour_state,
                                const Choice *choice, f64 lowest, f64 highest)
{
    PredictedChoice option = {};
    consider_choice(decision, search, hour_state, choice, &option);
    const f64 temperature_C = option.temperature_predicted_C;
    f64 potential = conditions_at(decision->habitat, decision->cache, &choice->place, hour_state->conditions_time_s)
                        .soil_water_potential_J_kg;
    if (isnan(potential))
    {
        potential = -INFINITY;
    }
    const f64 outside = maximum(maximum(lowest - temperature_C, 0.0), temperature_C - highest);
    if (is_explaining(decision))
    {
        const ShortText by = decimal_text(outside, 2), water = decimal_text(potential, 1);
        note(decision, "  %s: predicted %s, %s%s%s, soil water potential %s%s", choice_words(decision, choice).chars,
             degrees_text(temperature_C).chars,
             outside > 0.0 ? "outside the critical limits by " : "within the critical limits",
             outside > 0.0 ? by.chars : "", outside > 0.0 ? " C" : "", isfinite(potential) ? water.chars : "not given",
             isfinite(potential) ? " J/kg" : "");
    }
    return RankedRefuge{*choice, outside, potential};
}

// strictly better
static bool wetter(const RankedRefuge *a, const RankedRefuge *b)
{
    if (fabs(a->outside_C - b->outside_C) > thermal_tie_C)
    {
        return a->outside_C < b->outside_C;
    }
    return a->potential_J_kg > b->potential_J_kg + wettest_tie_J_kg;
}

static Choice conserve_water(Decision *decision, OptionSearch *search, const HourState *hour_state,
                             const Choice *chosen)
{
    const Animal *animal = decision->animal;
    if (chosen->place.microhabitat.kind != MicrohabitatKind_retreat || !animal->parameters.hydroregulation)
    {
        return *chosen;
    }
    u64 dry_state = animal->body_state_count;
    for (u64 i = 0; i < animal->body_state_count && dry_state == animal->body_state_count; ++i)
    {
        dry_state = animal->body_states[i].when_dry ? i : dry_state;
    }
    if (dry_state == animal->body_state_count || chosen->posture.body_state == dry_state)
    {
        return *chosen;
    }
    PredictedChoice option = {};
    consider_choice(decision, search, hour_state, chosen, &option);
    if (!(option.hydration_shortfall > 0.0))
    {
        return *chosen;
    }
    Choice conserving = *chosen;
    conserving.posture.body_state = dry_state;
    PredictedChoice conserving_option = {};
    decision->step = "retreat: body state for dry";
    consider_choice(decision, search, hour_state, &conserving, &conserving_option);
    const bool better = is_better(decision, &conserving_option, &option);
    if (is_explaining(decision))
    {
        note(decision, "still short of water in the retreat: in its body state %s %s",
             animal->body_states[dry_state].name,
             better ? "it does better, and takes it" : "it does no better, and keeps its body state");
    }
    return better ? conserving : *chosen;
}

static bool choose_shelter(Decision *decision, OptionSearch *search, const HourState *hour_state, bool usual_first,
                           Choice *chosen)
{
    if (is_explaining(decision) && decision->rules->refuge_count == 0)
    {
        note(decision, "it has no refuges (refuges is empty)");
    }
    // its usual place first, when that is a shelter
    const bool usual_shelter_first =
        usual_first && decision->rules->default_choice.place.microhabitat.kind != MicrohabitatKind_surface;
    switch (decision->animal->options.behaviour_shelter)
    {
        case BehaviourShelter_first_in_range:
        {
            decision->step = "refuge (first_in_range)";
            if (is_explaining(decision) && decision->rules->refuge_count > 0)
            {
                note(decision,
                     "shelter (behaviour_shelter = first_in_range): the first refuge, in the order of refuges, that "
                     "meets the targets%s",
                     usual_shelter_first ? ", its usual place first" : "");
            }
            if (usual_shelter_first && try_refuge(decision, search, hour_state, &decision->rules->default_choice))
            {
                *chosen = decision->rules->default_choice;
                return true;
            }
            for (u64 refuge_index = 0; refuge_index < decision->rules->refuge_count; ++refuge_index)
            {
                const Microhabitat *refuge = &decision->rules->refuges[refuge_index];
                const Choice choice = refuge_choice(decision, refuge);
                if (try_refuge(decision, search, hour_state, &choice))
                {
                    *chosen = choice;
                    return true;
                }
            }
            if (is_explaining(decision) && decision->rules->refuge_count > 0)
            {
                note(decision, "no refuge meets the targets");
            }
            return false;
        }
        case BehaviourShelter_wettest:
        {
            // ranked by d_CT = max(CT_min - T(t + dt), 0, T(t + dt) - CT_max), then by -Psi_soil
            // (no soil water given: the driest). Psi_soil, not the hour's water gain: over days
            // the animal comes to equilibrium with its soil.
            Choice *candidates = push_array(decision->memory->arena, Choice, decision->rules->refuge_count + 1);
            u64 place_count = 0;
            if (usual_shelter_first && is_available(decision, hour_state, &decision->rules->default_choice))
            {
                candidates[place_count++] = decision->rules->default_choice;
            }
            for (u64 refuge_index = 0; refuge_index < decision->rules->refuge_count; ++refuge_index)
            {
                const Microhabitat *refuge = &decision->rules->refuges[refuge_index];
                const Choice choice = refuge_choice(decision, refuge);
                if (is_available(decision, hour_state, &choice))
                {
                    candidates[place_count++] = choice;
                }
            }
            if (place_count == 0)
            {
                return false;
            }
            const f64 lowest = decision->animal->parameters.temperature_critical_min_C,
                      highest = decision->animal->parameters.temperature_critical_max_C;
            decision->step = "refuge (wettest)";
            if (is_explaining(decision))
            {
                note(decision,
                     "shelter (behaviour_shelter = wettest): the refuge with the wettest soil among those whose "
                     "predicted temperature is between CT_min %s and CT_max %s (outside them, the closest to them); "
                     "ties within %g C and %g J/kg keep it where it is",
                     degrees_text(lowest).chars, degrees_text(highest).chars, thermal_tie_C, wettest_tie_J_kg);
            }
            RankedRefuge best = rank_refuge(decision, search, hour_state, &candidates[0], lowest, highest),
                         current = best;
            bool have_current = same_choice(&candidates[0], &hour_state->current);
            for (u64 i = 1; i < place_count; ++i)
            {
                const RankedRefuge ranked = rank_refuge(decision, search, hour_state, &candidates[i], lowest, highest);
                if (wetter(&ranked, &best))
                {
                    best = ranked;
                }
                if (same_choice(&candidates[i], &hour_state->current))
                {
                    current = ranked;
                    have_current = true;
                }
            }
            *chosen = have_current && !wetter(&best, &current) ? hour_state->current : best.choice;
            if (is_explaining(decision))
            {
                note(decision, "%s%s",
                     same_choice(chosen, &hour_state->current) && !same_choice(&best.choice, &hour_state->current)
                         ? "staying where it is is as good as the wettest: it stays, "
                         : "the wettest: ",
                     choice_words(decision, chosen).chars);
            }
            return true;
        }
        case BehaviourShelter_thresholds:
        {
            if (decision->rules->retreat_count == 0)
            {
                if (is_explaining(decision))
                {
                    note(decision, "shelter (behaviour_shelter = thresholds): it has no retreats");
                }
                return false;
            }
            *chosen = retreat_by_soil_temperature(decision, hour_state->hour);
            return true;
        }
        case BehaviourShelter_count:
        {
            assert(false && "not a behaviour_shelter value");
            break;
        }
    }
    return false;
}

static Choice shelter_choice(Decision *decision, OptionSearch *search, const HourState *hour_state, bool usual_first)
{
    Choice chosen = {};
    if (!choose_shelter(decision, search, hour_state, usual_first, &chosen))
    {
        chosen = best_or_current(decision, search, hour_state); // without refuges: stays
    }
    return conserve_water(decision, search, hour_state, &chosen);
}

static Choice decide_choice(Decision *decision, u64 hour, f64 time_s, f64 next_time_s, f64 temperature_core_C,
                            f64 body_mass_kg, const Choice *current, f64 time_since_contact_s)
{
    HourState hour_state = {};
    hour_state.hour = hour;
    hour_state.duration_s = next_time_s - time_s;
    hour_state.temperature_core_C = temperature_core_C;
    hour_state.body_mass_kg = body_mass_kg;
    hour_state.hydration = body_mass_kg / decision->animal->standard_mass_kg;
    // hysteresis: theta_resume from when theta falls below theta_min until it is back there
    if (hour_state.hydration < decision->animal->parameters.hydration_voluntary_min)
    {
        decision->memory->recovering = true;
    }
    if (hour_state.hydration >= decision->animal->parameters.hydration_resume)
    {
        decision->memory->recovering = false;
    }
    hour_state.hydration_target = decision->memory->recovering ? decision->animal->parameters.hydration_resume
                                                               : decision->animal->parameters.hydration_voluntary_min;
    hour_state.current = *current;
    // a shade kept from the hour before, as this hour allows it
    if (current->place.microhabitat.kind == MicrohabitatKind_surface)
    {
        hour_state.current.place.shade_percent =
            shade_of_hour(decision->habitat->microclimate, hour, current->place.shade_percent);
    }
    hour_state.time_since_contact_s = time_since_contact_s;
    hour_state.conditions_time_s = time_s + 0.5 * hour_state.duration_s;
    if (is_explaining(decision))
    {
        note(decision,
             "the state: body temperature %s, hydration %s (body mass %s g of a standard %s g), in %s, on its soil for "
             "%s min",
             degrees_text(temperature_core_C).chars, decimal_text(hour_state.hydration, 3).chars,
             decimal_text(body_mass_kg * 1000.0, 3).chars,
             decimal_text(decision->animal->parameters.standard_mass_g, 3).chars, choice_words(decision, current).chars,
             decimal_text(time_since_contact_s / 60.0, 0).chars);
        note(decision, "regulated: %s%s%s%s", decision->animal->parameters.thermoregulation ? "temperature" : "",
             decision->animal->parameters.thermoregulation && decision->animal->parameters.hydroregulation ? " and "
                                                                                                           : "",
             decision->animal->parameters.hydroregulation ? "water" : "",
             !decision->animal->parameters.thermoregulation && !decision->animal->parameters.hydroregulation
                 ? "nothing (the setting regulation is empty)"
                 : "");
    }
    if (!decision->animal->parameters.thermoregulation && !decision->animal->parameters.hydroregulation)
    {
        if (is_explaining(decision))
        {
            note(decision, "without regulation the animal is at its usual place, %s",
                 choice_words(decision, &decision->rules->default_choice).chars);
        }
        return decision->rules->default_choice;
    }
    if (is_explaining(decision))
    {
        note(decision, "the period of the hour: %s; active_periods: %s", describe_period(decision, hour).chars,
             joined_words(&decision->animal->parameters.active_periods).chars);
    }
    if (decision->animal->options.behaviour_active == BehaviourActive_thresholds)
    {
        hour_state.conditions_time_s = time_s;
        return choose_by_thresholds(decision, &hour_state);
    }

    if (is_explaining(decision))
    {
        if (decision->animal->parameters.thermoregulation)
        {
            note(decision,
                 "the target range of the body temperature: %s to %s (T_pref %s, VT_min %s, VT_max %s, "
                 "temperature_precision %s; met within %g C)",
                 degrees_text(decision->rules->target_low_C).chars, degrees_text(decision->rules->target_high_C).chars,
                 degrees_text(decision->animal->parameters.temperature_preferred_C).chars,
                 degrees_text(decision->animal->parameters.temperature_voluntary_min_C).chars,
                 degrees_text(decision->animal->parameters.temperature_voluntary_max_C).chars,
                 decimal_text(decision->animal->parameters.temperature_precision, 2).chars, thermal_tolerance_C);
        }
        if (decision->animal->parameters.hydroregulation)
        {
            if (decision->memory->recovering)
            {
                note(decision,
                     "the hydration target: %s (hydration_resume: it fell below hydration_voluntary_min %s and has "
                     "not yet recovered)",
                     decimal_text(hour_state.hydration_target, 3).chars,
                     decimal_text(decision->animal->parameters.hydration_voluntary_min, 3).chars);
            }
            else
            {
                note(decision, "the hydration target: %s (hydration_voluntary_min)",
                     decimal_text(hour_state.hydration_target, 3).chars);
            }
        }
        note(decision,
             "each option is predicted for the end of the hour, in the conditions of the middle of the hour; the "
             "first that meets the targets is taken (behaviour_active = target_range)");
    }

    OptionSearch search = {};

    Choice chosen = {};
    if (!in_active_period(decision, hour))
    {
        if (is_explaining(decision))
        {
            note(decision, "the hour is not in an active period: it shelters");
        }
        return shelter_choice(decision, &search, &hour_state, true);
    }
    if (is_explaining(decision))
    {
        note(decision, "the hour is in an active period");
    }

    // 1. the place of the parameters
    PredictedChoice default_option = {};
    const bool usual_available = is_available(decision, &hour_state, &decision->rules->default_choice);
    decision->step = "1 usual place";
    if (usual_available)
    {
        const bool meets =
            consider_choice(decision, &search, &hour_state, &decision->rules->default_choice, &default_option);
        if (is_explaining(decision))
        {
            note(decision, "1. its usual place, %s: %s%s",
                 choice_words(decision, &decision->rules->default_choice).chars,
                 option_verdict(decision, &default_option).chars, meets ? ": it goes (or stays) there" : "");
        }
        if (meets)
        {
            return decision->rules->default_choice;
        }
    }
    else if (is_explaining(decision))
    {
        note(decision, "1. its usual place, %s: not available (the pond is dry, or under ice)",
             choice_words(decision, &decision->rules->default_choice).chars);
    }

    // 2-4. the active places, in order
    const PredictedChoice *usual = usual_available ? &default_option : 0;
    for (u64 kind_index = 0; kind_index < decision->animal->options.active_places.count; ++kind_index)
    {
        const ActivePlace place_kind = (ActivePlace)decision->animal->options.active_places.values[kind_index];
        const bool found = place_kind == ActivePlace_surface
                               ? try_surface_places(decision, &search, &hour_state, usual, &chosen)
                               : try_water_places(decision, &search, &hour_state, usual, &chosen);
        if (found)
        {
            return chosen;
        }
    }

    // 5. shelter
    if (is_explaining(decision))
    {
        note(decision, "5. no place where it can be active meets the targets: it shelters");
    }
    return shelter_choice(decision, &search, &hour_state, false);
}

static bool take_choice(Choice *chosen, const Choice *choice)
{
    *chosen = *choice;
    return true;
}

// predicted T at a trial shade or depth minus the edge of the target range; keeps the trial value
// and its option
struct EdgeSearch
{
    Decision *decision;
    OptionSearch *search;
    const HourState *hour_state;
    const Posture *posture;
    f64 edge_C;
    f64 at;               // the last trial shade or depth
    PredictedChoice last; // and its option
};

static f64 shade_excess(void *data, f64 shade)
{
    EdgeSearch *edge_search = (EdgeSearch *)data;
    const Choice shaded = surface_choice(shade, edge_search->posture);
    edge_search->at = shade;
    consider_choice(edge_search->decision, edge_search->search, edge_search->hour_state, &shaded, &edge_search->last);
    return edge_search->last.temperature_predicted_C - edge_search->edge_C;
}

static f64 depth_excess(void *data, f64 depth)
{
    EdgeSearch *edge_search = (EdgeSearch *)data;
    const Choice at_depth = water_choice(edge_search->decision, depth);
    edge_search->at = depth;
    consider_choice(edge_search->decision, edge_search->search, edge_search->hour_state, &at_depth, &edge_search->last);
    return edge_search->last.temperature_predicted_C - edge_search->edge_C;
}

// The range of an edge search (the shade, or the depth in water), and how the explanation names
// it: the step ("4. the shade"), the range ("the minimum 0.0% and the maximum 90.0% of the
// hour"), the quantity, its ends ("the minimum shade") and the unit of the tolerance.
struct EdgeRange
{
    RootFunction *excess; // shade_excess or depth_excess
    f64 lower, upper, tolerance;
    const char *step, *quantity, *lower_end, *upper_end, *unit;
    LongText range_text;
};

// The value of the range with T(t + dt) at the edge of the targets (T_high when hot, T_low
// when cold), by Brent's method, then the ends of the range; true when one meets the targets.
static bool take_edge(EdgeSearch *edge_search, const EdgeRange *range, bool hot, Choice *chosen)
{
    Decision *decision = edge_search->decision;
    const f64 at_lower = range->excess(edge_search, range->lower);
    const PredictedChoice lower_option = edge_search->last;
    const f64 at_upper = range->excess(edge_search, range->upper);
    const PredictedChoice upper_option = edge_search->last;
    if (is_explaining(decision))
    {
        note(decision, "%s, between %s, at which the predicted temperature is at the %s edge, %s: at %s %s, at %s %s",
             range->step, range->range_text.chars, hot ? "upper" : "lower", degrees_text(edge_search->edge_C).chars,
             range->lower_end, degrees_text(lower_option.temperature_predicted_C).chars, range->upper_end,
             degrees_text(upper_option.temperature_predicted_C).chars);
    }
    if (at_lower * at_upper < 0.0)
    {
        const f64 value =
            brent_root(range->excess, edge_search, range->lower, at_lower, range->upper, at_upper, range->tolerance);
        if (edge_search->at != value)
        {
            range->excess(edge_search, value);
        }
        const bool meets = meets_targets(&edge_search->last);
        if (is_explaining(decision))
        {
            note(decision, "  found by Brent's method (to %g%s): %s: %s%s", range->tolerance, range->unit,
                 choice_words(decision, &edge_search->last.choice).chars,
                 option_verdict(decision, &edge_search->last).chars, meets ? ": it takes it" : "");
        }
        if (meets)
        {
            return take_choice(chosen, &edge_search->last.choice);
        }
    }
    else if (is_explaining(decision))
    {
        note(decision, "  not bracketed: no %s in the range brings it to the edge", range->quantity);
    }
    const PredictedChoice *const ends[] = {&lower_option, &upper_option};
    const char *const end_names[] = {range->lower_end, range->upper_end};
    for (u64 i = 0; i < array_count(ends); ++i)
    {
        if (meets_targets(ends[i]))
        {
            if (is_explaining(decision))
            {
                note(decision, "  %s meets the targets: it takes it", end_names[i]);
            }
            return take_choice(chosen, &ends[i]->choice);
        }
    }
    return false;
}

// 2. staying: the prediction at `base` (that of step 1 when it is the usual place); true when it
// meets the targets. The explanation names where it is ("at the surface") and how it gets
// there ("staying where it is, ").
static bool stays(Decision *decision, OptionSearch *search, const HourState *hour_state, const PredictedChoice *usual,
                  const Choice *base, const char *where, const char *how, PredictedChoice *base_option)
{
    if (usual && same_choice(base, &decision->rules->default_choice))
    {
        *base_option = *usual;
        if (is_explaining(decision))
        {
            note(decision, "2. %s, staying: %s is its usual place, predicted in step 1", where,
                 choice_words(decision, base).chars);
        }
        return false;
    }
    const bool meets = consider_choice(decision, search, hour_state, base, base_option);
    if (is_explaining(decision))
    {
        note(decision, "2. %s, %s%s: %s%s", where, how, choice_words(decision, base).chars,
             option_verdict(decision, base_option).chars, meets ? ": it takes it" : "");
    }
    return meets;
}

// beyond the target temperatures by more than thermal_tolerance_C, with thermoregulation
static bool too_hot(const Decision *decision, const PredictedChoice *option)
{
    return decision->animal->parameters.thermoregulation &&
           option->temperature_predicted_C > decision->rules->target_high_C + thermal_tolerance_C;
}
static bool too_cold(const Decision *decision, const PredictedChoice *option)
{
    return decision->animal->parameters.thermoregulation &&
           option->temperature_predicted_C < decision->rules->target_low_C - thermal_tolerance_C;
}

static bool try_surface_places(Decision *decision, OptionSearch *search, const HourState *hour_state,
                               const PredictedChoice *usual, Choice *chosen)
{
    const Choice *current = &hour_state->current;
    // 2. staying (from elsewhere: the shade of the parameters)
    const bool at_surface = current->place.microhabitat.kind == MicrohabitatKind_surface;
    const Choice base =
        at_surface ? *current
                   : surface_choice(decision->animal->parameters.shade_percent, &decision->animal->default_posture);
    PredictedChoice base_option = {};
    decision->step = "2 surface: stay";
    if (stays(decision, search, hour_state, usual, &base, "at the surface",
              at_surface ? "staying where it is, " : "from elsewhere, ", &base_option))
    {
        return take_choice(chosen, &base);
    }
    const bool hot = too_hot(decision, &base_option), cold = too_cold(decision, &base_option);
    const bool short_of_water = decision->animal->parameters.hydroregulation && base_option.hydration_shortfall > 0.0;

    // 3. the orientation of the need, with each body state whose `when` answers an unmet need
    // (else the orientation alone); step 4 uses the first of these postures
    Orientation orientation = base.posture.orientation;
    const bool orientable = orientation_matters(&decision->animal->options);
    if (orientable)
    {
        if (hot)
        {
            orientation = Orientation_parallel_to_sun;
        }
        if (cold)
        {
            orientation = Orientation_normal_to_sun;
        }
    }
    const Animal *animal = decision->animal;
    Posture *postures = push_array(decision->memory->arena, Posture, animal->body_state_count + 1);
    u64 posture_count = 0;
    for (u64 i = 0; i < animal->body_state_count; ++i)
    {
        const BodyState *state = &animal->body_states[i];
        if ((hot && state->when_hot) || (cold && state->when_cold) || (short_of_water && state->when_dry))
        {
            Posture candidate = {};
            candidate.orientation = orientation;
            candidate.body_state = i;
            postures[posture_count++] = candidate;
        }
    }
    if (posture_count == 0)
    {
        Posture candidate = base.posture;
        candidate.orientation = orientation;
        postures[posture_count++] = candidate;
    }
    const Posture posture = postures[0];
    decision->step = "3 surface: posture";
    bool tried = false;
    for (u64 k = 0; k < posture_count; ++k)
    {
        const Posture *candidate = &postures[k];
        if (same_posture(candidate, &base.posture))
        {
            continue;
        }
        tried = true;
        Choice choice = base;
        choice.posture = *candidate;
        PredictedChoice option = {};
        const bool meets = consider_choice(decision, search, hour_state, &choice, &option);
        if (is_explaining(decision))
        {
            note(decision, "3. a posture, %s: %s%s", choice_words(decision, &choice).chars,
                 option_verdict(decision, &option).chars, meets ? ": it takes it" : "");
        }
        if (meets)
        {
            return take_choice(chosen, &choice);
        }
    }
    if (!tried && is_explaining(decision))
    {
        note(decision, "3. no other posture to try%s",
             (hot || cold) && !orientable ? " (the orientation does not matter with silhouette = zenith)" : "");
    }

    // 4. the shade s with T(t + dt; s) = T_high (hot) or T_low (cold)
    const Microclimate *climate = decision->habitat->microclimate;
    const f64 shade_min = climate->shade_min_percent.values[hour_state->hour],
              shade_max = climate->shade_max_percent.values[hour_state->hour];
    decision->step = "4 surface: shade";
    if (shade_max > shade_min && (hot || cold))
    {
        const f64 edge = hot ? decision->rules->target_high_C : decision->rules->target_low_C;
        EdgeSearch edge_search = {decision, search, hour_state, &posture, edge, NAN, {}};
        EdgeRange range = {shade_excess,
                           shade_min,
                           shade_max,
                           shade_tolerance_percent,
                           "4. the shade",
                           "shade",
                           "the minimum shade",
                           "the maximum shade",
                           "%",
                           {}};
        snprintf(range.range_text.chars, sizeof(range.range_text.chars),
                 "the minimum %s%% and the maximum %s%% of the hour", decimal_text(shade_min, 1).chars,
                 decimal_text(shade_max, 1).chars);
        return take_edge(&edge_search, &range, hot, chosen);
    }
    if (shade_max > shade_min && short_of_water)
    {
        const Choice choice = surface_choice(shade_max, &posture);
        PredictedChoice option = {};
        const bool meets = consider_choice(decision, search, hour_state, &choice, &option);
        if (is_explaining(decision))
        {
            note(decision, "4. short of water only: the maximum shade, %s: %s%s", choice_words(decision, &choice).chars,
                 option_verdict(decision, &option).chars, meets ? ": it takes it" : "");
        }
        return meets && take_choice(chosen, &choice);
    }
    if (is_explaining(decision))
    {
        if (shade_max > shade_min)
        {
            note(decision, "4. the shade is not tried (neither too hot, too cold nor short of water)");
        }
        else
        {
            note(decision, "4. the shade cannot change this hour (minimum and maximum shade %s%%)",
                 decimal_text(shade_min, 1).chars);
        }
    }
    return false;
}

static bool try_water_places(Decision *decision, OptionSearch *search, const HourState *hour_state,
                             const PredictedChoice *usual, Choice *chosen)
{
    const BehaviourRules *rules = decision->rules;
    const Choice water = water_choice(decision, rules->water_depth_fraction_min);
    if (!is_available(decision, hour_state, &water))
    {
        if (is_explaining(decision))
        {
            note(decision, "2. in the water: not available (the pond is dry, or under ice)");
        }
        return false;
    }
    // 2. staying, at its depth within the range (from elsewhere: the usual depth)
    const Choice *current = &hour_state->current;
    const bool in_water = current->place.microhabitat.kind == MicrohabitatKind_water;
    const f64 depth = in_water ? minimum(maximum(current->place.water_depth_fraction, rules->water_depth_fraction_min),
                                         rules->water_depth_fraction_max)
                               : decision->animal->parameters.water_depth_fraction;
    const Choice base = water_choice(decision, depth);
    PredictedChoice base_option = {};
    decision->step = "2 water: stay";
    if (stays(decision, search, hour_state, usual, &base, "in the water",
              in_water ? "staying where it is, " : "from elsewhere, at its usual depth, ", &base_option))
    {
        return take_choice(chosen, &base);
    }
    const bool hot = too_hot(decision, &base_option), cold = too_cold(decision, &base_option);

    // 3. the depth d with T(t + dt; d) = T_high (hot) or T_low (cold)
    decision->step = "3 water: depth";
    if (rules->water_depth_fraction_max > rules->water_depth_fraction_min && (hot || cold))
    {
        const f64 edge = hot ? rules->target_high_C : rules->target_low_C;
        EdgeSearch edge_search = {decision, search, hour_state, 0, edge, NAN, {}};
        EdgeRange range = {depth_excess,
                           rules->water_depth_fraction_min,
                           rules->water_depth_fraction_max,
                           depth_tolerance_fraction,
                           "3. the depth",
                           "depth",
                           "the shallowest depth",
                           "the deepest depth",
                           "",
                           {}};
        snprintf(range.range_text.chars, sizeof(range.range_text.chars), "%s and %s (water_depth_range)",
                 decimal_text(rules->water_depth_fraction_min, 3).chars,
                 decimal_text(rules->water_depth_fraction_max, 3).chars);
        return take_edge(&edge_search, &range, hot, chosen);
    }
    if (is_explaining(decision))
    {
        note(decision, "%s",
             rules->water_depth_fraction_max > rules->water_depth_fraction_min
                 ? "3. the depth is not tried (neither too hot nor too cold)"
                 : "3. a single depth (water_depth_range): no thermoregulation in water");
    }
    return false;
}

static bool in_active_period(Decision *decision, u64 hour)
{
    return has_option(&decision->animal->options.active_periods, period_of_hour(decision->habitat->microclimate, hour));
}

static f64 soil_temperature_C(Decision *decision, const Microhabitat *retreat, u64 hour)
{
    const Microclimate *climate = decision->habitat->microclimate;
    const SoilProfile *soil = &(retreat->shaded_ground ? climate->shaded_soil : climate->open_soil);
    return depth_value(&soil->temperature_C, retreat->soil_depth_index, hour);
}

static bool within_voluntary_temperatures(const Parameters *pars, f64 temperature_core_C)
{
    return temperature_core_C >= pars->temperature_voluntary_min_C &&
           temperature_core_C <= pars->temperature_voluntary_max_C;
}

static bool within_voluntary_limits(const Parameters *pars, f64 temperature_core_C, f64 hydration)
{
    return within_voluntary_temperatures(pars, temperature_core_C) && hydration >= pars->hydration_voluntary_min;
}

static bool is_active(const BehaviourRules *rules, const Animal *animal, const Choice *choice, f64 temperature_core_C,
                      f64 body_mass_kg)
{
    const MicrohabitatKind kind = choice->place.microhabitat.kind;
    return ((kind == MicrohabitatKind_surface && rules->active_at_surface) ||
            (kind == MicrohabitatKind_water && rules->active_in_water)) &&
           within_voluntary_limits(&animal->parameters, temperature_core_C, body_mass_kg / animal->standard_mass_kg);
}

static bool forages(const Parameters *pars, const ModelOptions *opts, bool born, MicrohabitatKind kind,
                    f64 temperature_core_C, f64 hydration, bool satiated)
{
    const bool can = has_option(&opts->foraging_places, kind);
    return born && can && !satiated && within_voluntary_limits(pars, temperature_core_C, hydration);
}

static Choice make_choice(const BehaviourRules *rules, BehaviourMemory *memory, const Animal *animal,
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
    return surface_choice(animal->parameters.shade_percent, &animal->default_posture);
}

static bool settle_choice(const BehaviourRules *rules, const Animal *animal, const Microclimate *climate, u64 hour,
                          f64 hours, const Choice *current, Choice *next, BehaviourCounts *counts)
{
    // the shade the conditions of the hour take (the usual shade, or one kept, may be outside it)
    if (next->place.microhabitat.kind == MicrohabitatKind_surface)
    {
        next->place.shade_percent = shade_of_hour(climate, hour, next->place.shade_percent);
    }
    const bool dry = !pond_has_water(climate, hour);
    Choice bed = choice_on_dry_pond(animal);
    bed.place.shade_percent = shade_of_hour(climate, hour, bed.place.shade_percent); // as the hour allows it
    if (next->place.microhabitat.kind == MicrohabitatKind_water && dry)
    {
        if (animal->options.on_dry_pond == OnDryPond_stop)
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
    if (rules->default_choice.place.microhabitat.kind == MicrohabitatKind_water &&
        blocked_by_ice(animal, climate, hour, next, &rules->default_choice))
    {
        counts->hours_waiting_ice += hours; // its usual place, the water, is closed by ice
    }
    // and that of where it stays at the ice, or an egg's place
    if (next->place.microhabitat.kind == MicrohabitatKind_surface)
    {
        next->place.shade_percent = shade_of_hour(climate, hour, next->place.shade_percent);
    }
    return true;
}
