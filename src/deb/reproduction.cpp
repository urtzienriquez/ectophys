#include "reproduction.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <math.h>
#include <string>

#include "energy_budget.h"

// the cues that can open a season, and those that can close it, in the order of the message
const CueKind start_cues[] = {
    CueKind_always,         CueKind_day, CueKind_summer_solstice, CueKind_autumn_equinox, CueKind_winter_solstice,
    CueKind_spring_equinox, CueKind_warm};
const CueKind end_cues[] = {
    CueKind_never,          CueKind_day,  CueKind_summer_solstice, CueKind_autumn_equinox, CueKind_winter_solstice,
    CueKind_spring_equinox, CueKind_cool, CueKind_buffer_empty};

// a cue by its name, among those allowed where it is used (start or end of the season)
static Cue parse_cue(const char *name_text, bool start, f64 day, f64 temperature_C, const char *parameter)
{
    const std::string name = name_text;
    const CueKind *allowed = start ? start_cues : end_cues;
    const u64 count = start ? sizeof(start_cues) / sizeof(start_cues[0]) : sizeof(end_cues) / sizeof(end_cues[0]);
    Cue cue = {};
    u64 found = count;
    for (u64 i = 0; i < count && found == count; ++i)
    {
        if (name == cue_kind_names[allowed[i]])
            found = i;
    }
    if (found == count)
    {
        std::string names;
        for (u64 i = 0; i < count; ++i)
            names += std::string(i == 0 ? "" : i + 1 == count ? " or " : ", ") + cue_kind_names[allowed[i]];
        fail("%s must be %s", parameter, names.c_str());
        return {};
    }
    cue.kind = allowed[found];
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
            fail("%s = %s needs its temperature", parameter, name.c_str());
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

// the day of the year of a calendar cue, north or south of the equator (the solstices and
// equinoxes on 22 June, 23 September, 23 December and 21 March, and the opposite season to
// the south)
static s32 calendar_day(const Cue *cue, bool south)
{
    switch (cue->kind)
    {
        case CueKind_day:
            return (s32)cue->value;
        case CueKind_summer_solstice:
            return south ? 357 : 173;
        case CueKind_autumn_equinox:
            return south ? 80 : 266;
        case CueKind_winter_solstice:
            return south ? 173 : 357;
        case CueKind_spring_equinox:
            return south ? 266 : 80;
        default:
            return 0;
    }
}

static bool south_of_equator(const Cue *cue, f64 latitude_deg)
{
    if (cue->kind == CueKind_day)
        return false; // a given day needs no hemisphere
    if (latitude_deg == -999.0)
    {
        fail("a breeding season on a solstice or an equinox needs latitude_deg");
        return {};
    }
    return latitude_deg < 0.0;
}

static s32 day_of(f64 day_of_year)
{
    if (isnan(day_of_year))
    {
        fail("a breeding season on a day of the year needs the day (doy)");
        return {};
    }
    return (s32)lround(day_of_year);
}

// the eggs (or young) in an amount of a batch's energy: n for a whole clutch, else E / E_0
static f64 eggs_in(const ReproductionRules *rules, f64 energy_J, f64 target_J, f64 egg_reserve_J)
{
    return rules->batch_size == BatchSize_clutch && energy_J == target_J ? rules->clutch_size
                                                                         : energy_J / egg_reserve_J;
}

// where a clutch comes from: the batch, or without one the reproduction buffer
static f64 *clutch_source(const ReproductionRules *rules, DebState *state)
{
    return &(rules->batch == BatchRule_pecquerie ? state->batch_J : state->reproduction_J);
}

static ReproductionRules make_reproduction_rules(const Parameters *p)
{
    ReproductionRules r = {};
    r.temperature_days = 1.0;
    r.clutch_size = 5.0;
    r.kappa_R = 0.95;
    r.lambda = 1.0;
    r.season_start = parse_cue(p->deb_breeding_start.c_str(), true, p->deb_breeding_start_day, p->deb_breeding_start_C,
                               "deb_breeding_start");
    r.season_end = parse_cue(p->deb_breeding_end.c_str(), false, p->deb_breeding_end_day, p->deb_breeding_end_C,
                             "deb_breeding_end");
    if (!(p->deb_breeding_temperature_days > 0.0))
    {
        fail("deb_breeding_temperature_days must be positive");
        return {};
    }
    r.temperature_days = p->deb_breeding_temperature_days;
    r.batch = (BatchRule)choose("deb_batch", p->deb_batch.c_str(), batch_rule_names, BatchRule_count, "");
    if (failed())
        return {};
    r.batch_size =
        (BatchSize)choose("deb_batch_size", p->deb_batch_size.c_str(), batch_size_names, BatchSize_count, "");
    if (failed())
        return {};
    r.batch_J_cm3 = p->deb_batch_J_cm3;
    if (r.batch_size == BatchSize_structure && !(r.batch_J_cm3 > 0.0))
    {
        fail("deb_batch_size = structure needs deb_batch_J_cm3, the energy of a batch per structural volume");
        return {};
    }
    r.clutch_size = p->deb_clutch_size;
    r.kappa_R = p->deb_kap_R;
    if (r.season_end.kind == CueKind_buffer_empty && r.batch != BatchRule_pecquerie)
    {
        fail("deb_breeding_end = buffer_empty needs deb_batch = pecquerie");
        return {};
    }
    // a calendar season needs two days: one that opens and closes on the same day is no season
    // (the hemisphere of latitude_deg, the north when it is not given)
    if (is_calendar(&r.season_start) && is_calendar(&r.season_end))
    {
        const bool south = p->latitude_deg != -999.0 && p->latitude_deg < 0.0;
        if (calendar_day(&r.season_start, south) == calendar_day(&r.season_end, south))
        {
            fail("deb_breeding_start and deb_breeding_end fall on the same day of the year");
            return {};
        }
    }
    // lambda: given, or the length of a calendar season over the year (the hemisphere of
    // latitude_deg, the north when it is not given), or 1 for an animal that always breeds
    if (!(p->deb_lambda >= 0.0 && p->deb_lambda <= 1.0))
    {
        fail("deb_lambda must be between 0 and 1");
        return {};
    }
    if (p->deb_lambda > 0.0)
    {
        r.lambda = p->deb_lambda;
    }
    else if (r.season_start.kind == CueKind_always)
    {
        r.lambda = 1.0;
    }
    else if (is_calendar(&r.season_start) && is_calendar(&r.season_end))
    {
        const bool south = p->latitude_deg != -999.0 && p->latitude_deg < 0.0;
        const s32 days = (calendar_day(&r.season_end, south) - calendar_day(&r.season_start, south) + 365) % 365;
        r.lambda = days / 365.0;
    }
    else if (r.batch == BatchRule_pecquerie)
    {
        fail("deb_lambda must be given when the breeding season is not set by two days of the year");
        return {};
    }
    r.lambda_change = (LambdaChange)choose("deb_lambda_change", p->deb_lambda_change.c_str(), lambda_change_names,
                                           LambdaChange_count, "");
    if (failed())
        return {};
    r.mode = (ReproductionMode)choose("deb_reproduction_mode", p->deb_reproduction_mode.c_str(),
                                      reproduction_mode_names, ReproductionMode_count, "");
    if (failed())
        return {};
    r.continuous = p->deb_reproduction == deb_release_names[DebRelease_continuous];
    if (r.mode == ReproductionMode_viviparous && r.continuous)
    {
        fail("deb_reproduction_mode viviparous needs deb_reproduction clutches");
        return {};
    }
    if (!(p->deb_young_birth_maturity_J >= 0.0))
    {
        fail("deb_young_birth_maturity_J must be at least 0 (0 = deb_E_Hb)");
        return {};
    }
    r.young_birth_maturity_J = p->deb_young_birth_maturity_J > 0.0 ? p->deb_young_birth_maturity_J : p->deb_E_Hb;
    return r;
}

static bool cue_fires(const Cue *cue, const BreedingContext *c)
{
    switch (cue->kind)
    {
        case CueKind_always:
            return true;
        case CueKind_never:
            return false;
        case CueKind_day:
        case CueKind_summer_solstice:
        case CueKind_autumn_equinox:
        case CueKind_winter_solstice:
        case CueKind_spring_equinox:
            return day_of(c->day_of_year) == calendar_day(cue, south_of_equator(cue, c->latitude_deg));
        case CueKind_warm:
            return c->temperature_mean_before_C < cue->value && c->temperature_mean_C >= cue->value;
        case CueKind_cool:
            return c->temperature_mean_before_C >= cue->value && c->temperature_mean_C < cue->value;
        case CueKind_buffer_empty:
            return c->buffer_exhausted;
        case CueKind_count: // the count, not a value
            break;
    }
    return false;
}

static void update_breeding_season(const ReproductionRules *rules, DebState *s, f64 day_of_year, f64 latitude_deg,
                                   f64 temperature_body_C, f64 hours)
{
    // the mean body temperature of the temperature cues, exponential over temperature_days:
    //   T_mean <- T_mean + (T - T_mean) (1 - exp(-t / t_mean))
    const bool first = !s->season_set || isnan(s->temperature_mean_C);
    const f64 before = first ? temperature_body_C : s->temperature_mean_C;
    if (first)
    {
        s->temperature_mean_C = temperature_body_C;
    }
    else
    {
        s->temperature_mean_C +=
            (temperature_body_C - s->temperature_mean_C) * (1.0 - exp(-hours / (24.0 * rules->temperature_days)));
    }
    const BreedingContext context = {day_of_year, latitude_deg, s->temperature_mean_C, before, s->buffer_exhausted};
    // a calendar start opens the season once, in the first hour of its day: a season that closes
    // on that day (its last batch laid, or a cue of temperature) stays closed until the next year
    const bool calendar_start = is_calendar(&rules->season_start);
    const s32 today = calendar_start ? day_of(day_of_year) : 0;
    if (s->season_opened_day != today)
        s->season_opened_day = 0;
    if (!s->season_set)
    {
        // the season of the start: open with the start cue always, at the threshold of warm, or
        // between the days of a calendar season (over the new year when it ends before it starts)
        s->season_set = true;
        s->in_season = rules->season_start.kind == CueKind_always ||
                       (rules->season_start.kind == CueKind_warm && s->temperature_mean_C >= rules->season_start.value);
        if (is_calendar(&rules->season_start) && is_calendar(&rules->season_end))
        {
            const s32 day = day_of(day_of_year);
            const s32 start = calendar_day(&rules->season_start, south_of_equator(&rules->season_start, latitude_deg));
            const s32 end = calendar_day(&rules->season_end, south_of_equator(&rules->season_end, latitude_deg));
            s->in_season = start <= end ? day >= start && day < end : day >= start || day < end;
        }
        if (calendar_start && s->in_season)
            s->season_opened_day = today;
    }
    if (!s->in_season && s->season_opened_day == 0 && cue_fires(&rules->season_start, &context))
    {
        s->in_season = true;
        s->season_opened_day = today;
    }
    else if (s->in_season && cue_fires(&rules->season_end, &context))
    {
        s->in_season = false;
    }
}

static f64 batch_target_J(const ReproductionRules *rules, const DebState *s, f64 egg_reserve_J)
{
    // n E_0, or [E_B] L^3 (the target of Pecquerie et al. 2009, E_B* = min(E_R, [E_B] L_V^3), whose
    // minimum spawn() applies with the last batch)
    return rules->batch_size == BatchSize_clutch ? rules->clutch_size * egg_reserve_J
                                                 : rules->batch_J_cm3 * s->length_cm * s->length_cm * s->length_cm;
}

static BatchDraw batch_draw(const ReproductionRules *rules, const BatchInputs *in)
{
    // Pecquerie et al. (2009) Eqs. B1-B2 (reproduction.h), as evaluated here:
    //   p_Cm = [E_m] (v L^2 + k_M L^3) / (1 + 1/g),
    //   p_B = max((kappa_R / lambda) ((1 - kappa) p_Cm - k_J E_H^p), kappa_R p_R),
    // drawn while the buffer holds the excess over the gain for a whole step, else the gain
    const f64 l2 = in->length_cm * in->length_cm, l3 = l2 * in->length_cm;
    const f64 ad_libitum = in->reserve_density_max * (in->energy_conductance * l2 + in->somatic_maintenance_rate * l3) /
                           (1.0 + 1.0 / in->investment_ratio);
    const f64 preparation =
        maximum(rules->kappa_R / in->lambda * ((1.0 - in->kappa) * ad_libitum - in->maturity_maintenance_J_d), 0.0);
    const f64 gain = rules->kappa_R * maximum(in->allocation_J_d, 0.0);
    const f64 fastest = maximum(preparation, gain);
    if (in->buffer_J >= (fastest - gain) * in->step_d)
        return {fastest, false};
    return {gain, true};
}

static void start_pregnancy_if_ready(const ReproductionRules *rules, DebState *s, f64 egg_reserve_J, bool adult)
{
    if (rules->mode != ReproductionMode_viviparous || !s->in_season || s->pregnant || !adult)
        return;
    const f64 litter = batch_target_J(rules, s, egg_reserve_J);
    if (*clutch_source(rules, s) < litter)
        return;
    // the litter's energy leaves the batch (or the buffer) now: the young are energetically
    // independent of the mother (Kooijman 2010, the glossary's ovoviviparous; Sec. 2.7, the
    // buffer becomes eggs when they form), so the deficits of a starving mother cannot draw on
    // it, and the young of the litter are counted as it starts
    *clutch_source(rules, s) -= litter;
    s->pregnant = true;
    s->litter_J = litter;
    s->litter_young = eggs_in(rules, litter, litter, egg_reserve_J);
    s->young_reserve_J = egg_reserve_J; // the embryo starts as an egg
    s->young_length_cm = 0.0;
    s->young_maturity_J = 0.0;
}

static void change_lambda(const ReproductionRules *rules, DebState *s, f64 days)
{
    // deb_lambda_change = pregnancy (as NicheMapR's ectotherm model, to compare with it):
    //   lambda <- lambda - t_pregnant / 365 d, and 0.1 when below 0
    if (rules->lambda_change != LambdaChange_pregnancy || !s->pregnant)
        return;
    s->lambda -= days / 365.0;
    if (s->lambda < 0.0)
        s->lambda = 0.1;
}

static bool spawn(const ReproductionRules *rules, DebState *s, f64 egg_reserve_J, bool adult)
{
    f64 &source = *clutch_source(rules, s);
    if (rules->mode == ReproductionMode_viviparous)
    {
        // birth: the embryo has the maturity of the young at birth; the litter, set aside when
        // the pregnancy began, leaves the mother
        if (!s->pregnant || s->young_maturity_J < rules->young_birth_maturity_J)
            return false;
        s->eggs += s->litter_young;
        s->clutches += 1.0;
        s->pregnant = false;
        s->litter_J = s->litter_young = s->young_reserve_J = s->young_length_cm = s->young_maturity_J = 0.0;
        return true;
    }
    if (!s->in_season || !adult)
        return false;
    if (rules->continuous)
    {
        // males: the whole buffer released, E_R -> 0
        if (!(s->reproduction_J > 0.0))
            return false;
        s->reproduction_released_J += s->reproduction_J;
        s->reproduction_J = 0.0;
        return true;
    }
    // a clutch when the batch (or the buffer) exceeds its target; with the end cue
    // buffer_empty, the last batch, smaller, when the buffer is exhausted
    const f64 target = batch_target_J(rules, s, egg_reserve_J);
    const bool complete = source > target;
    const bool last = rules->season_end.kind == CueKind_buffer_empty && s->buffer_exhausted && source > 0.0;
    if (!complete && !last)
        return false;
    const f64 laid = complete ? target : source;
    source -= laid;
    s->eggs += eggs_in(rules, laid, target, egg_reserve_J);
    s->clutches += 1.0;
    return true;
}
