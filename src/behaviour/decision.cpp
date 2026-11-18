// The decision of an hour, shared by the rule sets: the hour's state and its targets, the options
// as choices (the surface, a refuge, the water), their prediction and comparison, and the words
// of an explanation; decide_choice() hands the hour to the threshold rules (thresholds.cpp) or
// the target-range rules (target_range.cpp).

#include "decision.h"
#include "../base/types.h"

#include <assert.h>
#include <math.h>

#include "../base/numbers.h"
#include "../base/profiler.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"
#include "../parameters/options.h"
#include "../physiology/drinking.h"

static Choice surface_choice(f64 shade_percent, const Posture *posture)
{
    Choice choice = {};
    choice.place.microhabitat.kind = MicrohabitatKind_surface;
    choice.place.shade_percent = shade_percent;
    choice.posture = *posture;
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
    const f64 body_mass_kg = inputs->refilling && conditions.drinking_water_available > 0.0
                                 ? hour_state->body_mass_kg + refill_kg(conditions.drinking_water_available,
                                                                        standard_mass_kg, hour_state->body_mass_kg)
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

static bool meets_targets(const PredictedChoice *option)
{
    return option->temperature_shortfall_C <= thermal_tolerance_C && option->hydration_shortfall <= 0.0;
}

static LongText option_verdict(Decision *decision, const PredictedChoice *option)
{
    LongText text = {};
    append_long_text(&text, "predicted %s at the end of the hour (steady state %s), hydration %s",
                     degrees_text(option->temperature_predicted_C).chars,
                     degrees_text(option->temperature_steady_C).chars,
                     decimal_text(option->hydration_predicted, 3).chars);
    if (meets_targets(option))
    {
        if (option->temperature_shortfall_C > 0.0)
        {
            append_long_text(&text, ": meets the targets (within the %g C tolerance)", thermal_tolerance_C);
        }
        else
        {
            append_long_text(&text, ": meets the targets");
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
        append_long_text(&text, ": not a number");
    }
    else if (misses_temperature && misses_water)
    {
        append_long_text(&text, ": %s and %s", thermal, hydric);
    }
    else
    {
        append_long_text(&text, ": %s", misses_temperature ? thermal : hydric);
    }
    return text;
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
    place_at_hour(&hour_state.current.place, decision->habitat->microclimate, hour); // a shade kept from before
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
                 choice_words(decision, &decision->rules->usual_choice).chars);
        }
        return decision->rules->usual_choice;
    }
    if (is_explaining(decision))
    {
        const TextArray *periods = &decision->animal->parameters.active_periods;
        LongText named = {};
        for (u64 i = 0; i < periods->count; ++i)
        {
            append_long_text(&named, "%s%s", i ? ", " : "", periods->texts[i]);
        }
        note(decision, "the period of the hour: %s; active_periods: %s", describe_period(decision, hour).chars,
             periods->count ? named.chars : "none");
    }
    if (decision->animal->options.behaviour_active == BehaviourActive_thresholds)
    {
        hour_state.conditions_time_s = time_s;
        return choose_by_thresholds(decision, &hour_state);
    }
    return choose_by_target_range(decision, &hour_state);
}

static bool in_active_period(Decision *decision, u64 hour)
{
    return has_option(&decision->animal->options.active_periods, period_of_hour(decision->habitat->microclimate, hour));
}
