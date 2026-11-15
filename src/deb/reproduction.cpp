#include "reproduction.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>

#include "../base/text.h"
#include "energy_budget.h"

static CueKind find_cue_kind(const char *parameter, const char *name, bool start)
{
    const CueKind *allowed = start ? start_cues : end_cues;
    const u64 count = start ? array_count(start_cues) : array_count(end_cues);
    const char *names[CueKind_count];
    for (u64 i = 0; i < count; ++i)
    {
        if (same_text(name, cue_kind_names[allowed[i]]))
        {
            return allowed[i];
        }
        names[i] = cue_kind_names[allowed[i]];
    }
    fail("%s must be %s", parameter, names_text(names, count, "or").chars);
    return CueKind_count;
}

// a cue by name, among those allowed at the start or end, with its day or temperature
static Cue parse_cue(const char *name, bool start, f64 day, f64 temperature_C, const char *parameter)
{
    Cue cue = {};
    cue.kind = find_cue_kind(parameter, name, start);
    if (failed())
    {
        return {};
    }
    if (cue.kind == CueKind_day)
    {
        if (!(day >= 1.0 && day <= 366.0))
        {
            fail("%s = day needs its day of the year (1-366)", parameter);
            return {};
        }
        cue.value = round(day);
    }
    if (cue.kind == CueKind_warm || cue.kind == CueKind_cool)
    {
        if (temperature_C == -999.0 || !isfinite(temperature_C))
        {
            fail("%s = %s needs its temperature", parameter, name);
            return {};
        }
        cue.value = temperature_C;
    }
    return cue;
}

static bool is_calendar(const Cue *cue)
{
    return cue->kind == CueKind_day || cue->kind == CueKind_summer_solstice || cue->kind == CueKind_autumn_equinox ||
           cue->kind == CueKind_winter_solstice || cue->kind == CueKind_spring_equinox;
}

// day of the year of a calendar cue; the opposite season in the south
static s32 calendar_day(const Cue *cue, bool south)
{
    switch (cue->kind)
    {
        case CueKind_day:
        {
            return (s32)cue->value;
        }
        case CueKind_summer_solstice:
        {
            return south ? 357 : 173;
        }
        case CueKind_autumn_equinox:
        {
            return south ? 80 : 266;
        }
        case CueKind_winter_solstice:
        {
            return south ? 173 : 357;
        }
        case CueKind_spring_equinox:
        {
            return south ? 266 : 80;
        }
        case CueKind_always:
        case CueKind_never:
        case CueKind_warm:
        case CueKind_cool:
        case CueKind_buffer_empty:
        case CueKind_count:
        {
            assert(false && "not a calendar cue"); // the callers check is_calendar()
            break;
        }
    }
    return 0;
}

static s32 day_of(f64 day_of_year)
{
    if (isnan(day_of_year))
    {
        fail("a breeding season on a day of the year needs the day (day_of_year)");
        return {};
    }
    return (s32)lround(day_of_year);
}

// n for a whole clutch, else E / E_0
static f64 eggs_in(const ReproductionRules *rules, f64 energy_J, f64 target_J, f64 egg_reserve_J)
{
    return rules->batch_size == BatchSize_clutch && energy_J == target_J ? rules->clutch_size
                                                                         : energy_J / egg_reserve_J;
}

// the batch, or without one the reproduction buffer
static f64 *clutch_source(const ReproductionRules *rules, DebState *state)
{
    return &(rules->batch == BatchRule_pecquerie ? state->batch_J : state->reproduction_J);
}

static ReproductionRules make_reproduction_rules(const Parameters *pars)
{
    ReproductionRules rules = {};
    rules.season_fraction = 1.0;
    rules.season_start = parse_cue(pars->deb_breeding_start, true, pars->deb_breeding_start_day,
                                   pars->deb_breeding_start_C, "deb_breeding_start");
    rules.season_end = parse_cue(pars->deb_breeding_end, false, pars->deb_breeding_end_day, pars->deb_breeding_end_C,
                                 "deb_breeding_end");
    if (!(pars->deb_breeding_temperature_d > 0.0))
    {
        fail("deb_breeding_temperature_d must be positive");
        return {};
    }
    rules.temperature_mean_days = pars->deb_breeding_temperature_d;
    rules.batch = (BatchRule)choose_option("deb_batch", pars->deb_batch, batch_rule_names, BatchRule_count, "");
    if (failed())
    {
        return {};
    }
    rules.batch_size =
        (BatchSize)choose_option("deb_batch_size", pars->deb_batch_size, batch_size_names, BatchSize_count, "");
    if (failed())
    {
        return {};
    }
    rules.batch_J_cm3 = pars->deb_batch_J_cm3;
    if (rules.batch_size == BatchSize_structure && !(rules.batch_J_cm3 > 0.0))
    {
        fail("deb_batch_size = structure needs deb_batch_J_cm3, the energy of a batch per structural volume");
        return {};
    }
    rules.clutch_size = pars->deb_clutch_size;
    rules.kappa_R = pars->deb_kap_R;
    if (rules.season_end.kind == CueKind_buffer_empty && rules.batch != BatchRule_pecquerie)
    {
        fail("deb_breeding_end = buffer_empty needs deb_batch = pecquerie");
        return {};
    }
    // the hemisphere, once: a solstice or an equinox needs the latitude
    const bool solar_cue = (is_calendar(&rules.season_start) && rules.season_start.kind != CueKind_day) ||
                           (is_calendar(&rules.season_end) && rules.season_end.kind != CueKind_day);
    if (solar_cue && pars->latitude_deg == -999.0)
    {
        fail("a breeding season on a solstice or an equinox needs latitude_deg");
        return {};
    }
    rules.south = pars->latitude_deg != -999.0 && pars->latitude_deg < 0.0;
    const bool south = rules.south;
    // a calendar season that opens and closes on the same day is no season
    if (is_calendar(&rules.season_start) && is_calendar(&rules.season_end))
    {
        if (calendar_day(&rules.season_start, south) == calendar_day(&rules.season_end, south))
        {
            fail("deb_breeding_start and deb_breeding_end fall on the same day of the year");
            return {};
        }
    }
    // lambda: given, or a calendar season's fraction of the year, or 1 when always breeding
    if (!(pars->deb_lambda >= 0.0 && pars->deb_lambda <= 1.0))
    {
        fail("deb_lambda must be between 0 and 1");
        return {};
    }
    if (pars->deb_lambda > 0.0)
    {
        rules.season_fraction = pars->deb_lambda;
    }
    else if (rules.season_start.kind == CueKind_always)
    {
        rules.season_fraction = 1.0;
    }
    else if (is_calendar(&rules.season_start) && is_calendar(&rules.season_end))
    {
        const s32 days =
            (calendar_day(&rules.season_end, south) - calendar_day(&rules.season_start, south) + 365) % 365;
        rules.season_fraction = days / 365.0;
    }
    else if (rules.batch == BatchRule_pecquerie)
    {
        fail("deb_lambda must be given when the breeding season is not set by two days of the year");
        return {};
    }
    rules.lambda_change = (LambdaChange)choose_option("deb_lambda_change", pars->deb_lambda_change, lambda_change_names,
                                                      LambdaChange_count, "");
    if (failed())
    {
        return {};
    }
    rules.mode = (ReproductionMode)choose_option("deb_reproduction_mode", pars->deb_reproduction_mode,
                                                 reproduction_mode_names, ReproductionMode_count, "");
    if (failed())
    {
        return {};
    }
    rules.continuous = choose_option("deb_reproduction", pars->deb_reproduction, deb_reproduction_names,
                                     DebReproduction_count, "") == DebReproduction_continuous;
    if (failed())
    {
        return {};
    }
    if (rules.mode == ReproductionMode_viviparous && rules.continuous)
    {
        fail("deb_reproduction_mode viviparous needs deb_reproduction clutches");
        return {};
    }
    if (!(pars->deb_young_birth_maturity_J >= 0.0))
    {
        fail("deb_young_birth_maturity_J must be at least 0 (0 = deb_E_Hb)");
        return {};
    }
    rules.young_birth_maturity_J =
        pars->deb_young_birth_maturity_J > 0.0 ? pars->deb_young_birth_maturity_J : pars->deb_E_Hb;
    return rules;
}

static bool cue_fires(const Cue *cue, const BreedingContext *context)
{
    switch (cue->kind)
    {
        case CueKind_always:
        {
            return true;
        }
        case CueKind_never:
        {
            return false;
        }
        case CueKind_day:
        case CueKind_summer_solstice:
        case CueKind_autumn_equinox:
        case CueKind_winter_solstice:
        case CueKind_spring_equinox:
        {
            return day_of(context->day_of_year) == calendar_day(cue, context->south);
        }
        case CueKind_warm:
        {
            return context->temperature_mean_before_C < cue->value && context->temperature_mean_C >= cue->value;
        }
        case CueKind_cool:
        {
            return context->temperature_mean_before_C >= cue->value && context->temperature_mean_C < cue->value;
        }
        case CueKind_buffer_empty: // after a clutch: a season does not end before its first
        {
            return context->buffer_exhausted && context->laid_this_season;
        }
        case CueKind_count:
        {
            assert(false && "not a cue");
            break;
        }
    }
    return false;
}

static void update_breeding_season(const ReproductionRules *rules, DebState *state, f64 day_of_year,
                                   f64 temperature_body_C, f64 hours)
{
    // T_mean += (T - T_mean) (1 - exp(-t / t_mean))
    const bool first = !state->season_initialised || isnan(state->temperature_mean_C);
    const f64 before = first ? temperature_body_C : state->temperature_mean_C;
    if (first)
    {
        state->temperature_mean_C = temperature_body_C;
    }
    else
    {
        state->temperature_mean_C += (temperature_body_C - state->temperature_mean_C) *
                                     (1.0 - exp(-hours / (24.0 * rules->temperature_mean_days)));
    }
    const bool was_in_season = state->in_season;
    const BreedingContext context = {day_of_year,
                                     rules->south,
                                     state->temperature_mean_C,
                                     before,
                                     state->buffer_exhausted,
                                     state->in_season && state->clutches_laid > state->clutches_at_season_open};
    // a calendar start opens the season only in the first hour of its day: closed that day, it
    // stays closed until next year
    const bool calendar_start = is_calendar(&rules->season_start);
    const s32 today = calendar_start ? day_of(day_of_year) : 0;
    if (state->season_opened_day != today)
    {
        state->season_opened_day = 0;
    }
    if (!state->season_initialised)
    {
        // the starting season (a calendar season may span the new year)
        state->season_initialised = true;
        state->in_season =
            rules->season_start.kind == CueKind_always ||
            (rules->season_start.kind == CueKind_warm && state->temperature_mean_C >= rules->season_start.value);
        if (is_calendar(&rules->season_start) && is_calendar(&rules->season_end))
        {
            const s32 day = day_of(day_of_year);
            const s32 start = calendar_day(&rules->season_start, rules->south);
            const s32 end = calendar_day(&rules->season_end, rules->south);
            state->in_season = start <= end ? day >= start && day < end : day >= start || day < end;
        }
        if (calendar_start && state->in_season)
        {
            state->season_opened_day = today;
        }
    }
    if (!state->in_season && state->season_opened_day == 0 && cue_fires(&rules->season_start, &context))
    {
        state->in_season = true;
        state->season_opened_day = today;
    }
    else if (state->in_season && cue_fires(&rules->season_end, &context))
    {
        state->in_season = false;
    }
    if (!was_in_season && state->in_season)
    {
        state->clutches_at_season_open = state->clutches_laid;
    }
}

static f64 batch_target_J(const ReproductionRules *rules, const DebState *state, f64 egg_reserve_J)
{
    // E_B* = min(E_R, [E_B] L^3) of Pecquerie et al. 2009: spawn() applies the minimum
    return rules->batch_size == BatchSize_clutch
               ? rules->clutch_size * egg_reserve_J
               : rules->batch_J_cm3 * state->length_cm * state->length_cm * state->length_cm;
}

static BatchDraw batch_draw(const ReproductionRules *rules, const BatchInputs *in)
{
    // Pecquerie et al. 2009, Eqs. B1-B2 as evaluated (reproduction.h):
    //   p_B = max((kappa_R / lambda) ((1 - kappa) p_Cm - k_J E_H^p), kappa_R p_R)
    const f64 l2 = in->length_cm * in->length_cm, l3 = l2 * in->length_cm;
    const f64 ad_libitum = in->reserve_density_max * (in->energy_conductance * l2 + in->somatic_maintenance_rate * l3) /
                           (1.0 + 1.0 / in->investment_ratio);
    const f64 preparation = maximum(
        rules->kappa_R / in->season_fraction * ((1.0 - in->kappa) * ad_libitum - in->maturity_maintenance_J_d), 0.0);
    const f64 gain = rules->kappa_R * maximum(in->allocation_J_d, 0.0);
    const f64 fastest = maximum(preparation, gain);
    if (in->buffer_J >= (fastest - gain) * in->step_d)
    {
        return {fastest, false};
    }
    return {gain, true};
}

static void start_pregnancy_if_ready(const ReproductionRules *rules, DebState *state, f64 egg_reserve_J, bool adult)
{
    if (rules->mode != ReproductionMode_viviparous || !state->in_season || state->pregnant || !adult)
    {
        return;
    }
    const f64 litter = batch_target_J(rules, state, egg_reserve_J);
    if (*clutch_source(rules, state) < litter)
    {
        return;
    }
    // the young are energetically independent of the mother (Kooijman 2010, glossary,
    // ovoviviparous; section 2.7): a starving mother cannot draw on the litter
    *clutch_source(rules, state) -= litter;
    state->pregnant = true;
    state->litter_J = litter;
    state->litter_young = eggs_in(rules, litter, litter, egg_reserve_J);
    state->young_reserve_J = egg_reserve_J;
    state->young_length_cm = 0.0;
    state->young_maturity_J = 0.0;
}

static void reduce_season_fraction(const ReproductionRules *rules, DebState *state, f64 days)
{
    // as NicheMapR: lambda -= t_pregnant / 365 d, 0.1 when below 0
    if (rules->lambda_change != LambdaChange_pregnancy || !state->pregnant)
    {
        return;
    }
    state->season_fraction -= days / 365.0;
    if (state->season_fraction < 0.0)
    {
        state->season_fraction = 0.1;
    }
}

static bool spawn(const ReproductionRules *rules, DebState *state, f64 egg_reserve_J, bool adult)
{
    f64 *source = clutch_source(rules, state);
    if (rules->mode == ReproductionMode_viviparous)
    {
        // birth at the young's birth maturity
        if (!state->pregnant || state->young_maturity_J < rules->young_birth_maturity_J)
        {
            return false;
        }
        state->eggs_laid += state->litter_young;
        state->clutches_laid += 1.0;
        state->pregnant = false;
        state->litter_J = state->litter_young = state->young_reserve_J = state->young_length_cm =
            state->young_maturity_J = 0.0;
        return true;
    }
    if (!state->in_season || !adult)
    {
        return false;
    }
    if (rules->continuous)
    {
        // males: E_R -> 0
        if (!(state->reproduction_J > 0.0))
        {
            return false;
        }
        state->reproduction_released_J += state->reproduction_J;
        state->reproduction_J = 0.0;
        return true;
    }
    // a clutch when the source exceeds its target, or the last, smaller batch (buffer_empty)
    const f64 target = batch_target_J(rules, state, egg_reserve_J);
    const bool complete = *source > target;
    // (the last holds at least one egg; less stays in the buffer)
    const bool last =
        rules->season_end.kind == CueKind_buffer_empty && state->buffer_exhausted && *source >= egg_reserve_J;
    if (!complete && !last)
    {
        return false;
    }
    const f64 laid = complete ? target : *source;
    *source -= laid;
    state->eggs_laid += eggs_in(rules, laid, target, egg_reserve_J);
    state->clutches_laid += 1.0;
    return true;
}
