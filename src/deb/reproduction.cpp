#include "reproduction.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "energy_budget.h"

namespace ectophys
{

namespace
{

// a cue by its name, among those allowed where it is used (start or end of the season)
Cue parse_cue(const char *name_text, bool start, double day, double temperature_C, const char *parameter)
{
    const std::string name = name_text;
    Cue cue = {};
    if (name == "always" && start)
        cue.kind = CueKind::always;
    else if (name == "never" && !start)
        cue.kind = CueKind::never;
    else if (name == "day")
        cue.kind = CueKind::day;
    else if (name == "summer_solstice")
        cue.kind = CueKind::summer_solstice;
    else if (name == "autumn_equinox")
        cue.kind = CueKind::autumn_equinox;
    else if (name == "winter_solstice")
        cue.kind = CueKind::winter_solstice;
    else if (name == "spring_equinox")
        cue.kind = CueKind::spring_equinox;
    else if (name == "warm" && start)
        cue.kind = CueKind::warm;
    else if (name == "cool" && !start)
        cue.kind = CueKind::cool;
    else if (name == "buffer_empty" && !start)
        cue.kind = CueKind::buffer_empty;
    else
    {
        throw std::invalid_argument(std::string(parameter) + " must be " +
                                    (start ? "always, day, summer_solstice, autumn_equinox, winter_solstice, "
                                             "spring_equinox or warm"
                                           : "never, day, summer_solstice, autumn_equinox, winter_solstice, "
                                             "spring_equinox, cool or buffer_empty"));
    }
    if (cue.kind == CueKind::day)
    {
        if (!(day >= 1.0 && day <= 366.0))
        {
            throw std::invalid_argument(std::string(parameter) + " = day needs its day of the year (1-366)");
        }
        cue.value = std::round(day);
    }
    if (cue.kind == CueKind::warm || cue.kind == CueKind::cool)
    {
        if (temperature_C == -999.0 || !std::isfinite(temperature_C))
        {
            throw std::invalid_argument(std::string(parameter) + " = " + name + " needs its temperature");
        }
        cue.value = temperature_C;
    }
    return cue;
}

bool is_calendar(const Cue *cue)
{
    return cue->kind == CueKind::day || cue->kind == CueKind::summer_solstice || cue->kind == CueKind::autumn_equinox ||
           cue->kind == CueKind::winter_solstice || cue->kind == CueKind::spring_equinox;
}

// the day of the year of a calendar cue, north or south of the equator (the solstices and
// equinoxes on 22 June, 23 September, 23 December and 21 March, and the opposite season to
// the south)
int calendar_day(const Cue *cue, bool south)
{
    switch (cue->kind)
    {
    case CueKind::day:
        return static_cast<int>(cue->value);
    case CueKind::summer_solstice:
        return south ? 357 : 173;
    case CueKind::autumn_equinox:
        return south ? 80 : 266;
    case CueKind::winter_solstice:
        return south ? 173 : 357;
    case CueKind::spring_equinox:
        return south ? 266 : 80;
    default:
        return 0;
    }
}

bool south_of_equator(const Cue *cue, double latitude_deg)
{
    if (cue->kind == CueKind::day)
        return false; // a given day needs no hemisphere
    if (latitude_deg == -999.0)
    {
        throw std::invalid_argument("a breeding season on a solstice or an equinox needs latitude_deg");
    }
    return latitude_deg < 0.0;
}

int day_of(double day_of_year)
{
    if (std::isnan(day_of_year))
        throw std::invalid_argument("a breeding season on a day of the year needs the day (doy)");
    return static_cast<int>(std::lround(day_of_year));
}

// the eggs (or young) in an amount of a batch's energy: n for a whole clutch, else E / E_0
double eggs_in(const ReproductionRules *rules, double energy_J, double target_J, double egg_reserve_J)
{
    return rules->batch_size == BatchSize::clutch && energy_J == target_J ? rules->clutch_size
                                                                          : energy_J / egg_reserve_J;
}

// where a clutch comes from: the batch, or without one the reproduction buffer
double *clutch_source(const ReproductionRules *rules, DebState *state)
{
    return &(rules->batch == BatchRule::pecquerie ? state->batch_J : state->reproduction_J);
}

} // namespace

ReproductionRules make_reproduction_rules(const Parameters *p)
{
    ReproductionRules r = {};
    r.season_start = parse_cue(p->deb_breeding_start.c_str(), true, p->deb_breeding_start_day, p->deb_breeding_start_C,
                               "deb_breeding_start");
    r.season_end = parse_cue(p->deb_breeding_end.c_str(), false, p->deb_breeding_end_day, p->deb_breeding_end_C,
                             "deb_breeding_end");
    if (!(p->deb_breeding_temperature_days > 0.0))
        throw std::invalid_argument("deb_breeding_temperature_days must be positive");
    r.temperature_days = p->deb_breeding_temperature_days;
    if (p->deb_batch != "none" && p->deb_batch != "pecquerie")
        throw std::invalid_argument("deb_batch must be none or pecquerie");
    r.batch = p->deb_batch == "pecquerie" ? BatchRule::pecquerie : BatchRule::none;
    if (p->deb_batch_size != "clutch" && p->deb_batch_size != "structure")
    {
        throw std::invalid_argument("deb_batch_size must be clutch or structure");
    }
    r.batch_size = p->deb_batch_size == "structure" ? BatchSize::structure : BatchSize::clutch;
    r.batch_J_cm3 = p->deb_batch_J_cm3;
    if (r.batch_size == BatchSize::structure && !(r.batch_J_cm3 > 0.0))
    {
        throw std::invalid_argument(
            "deb_batch_size = structure needs deb_batch_J_cm3, the energy of a batch per structural volume");
    }
    r.clutch_size = p->deb_clutch_size;
    r.kappa_R = p->deb_kap_R;
    if (r.season_end.kind == CueKind::buffer_empty && r.batch != BatchRule::pecquerie)
    {
        throw std::invalid_argument("deb_breeding_end = buffer_empty needs deb_batch = pecquerie");
    }
    // lambda: given, or the length of a calendar season over the year (the hemisphere of
    // latitude_deg, the north when it is not given), or 1 for an animal that always breeds
    if (!(p->deb_lambda >= 0.0 && p->deb_lambda <= 1.0))
        throw std::invalid_argument("deb_lambda must be between 0 and 1");
    if (p->deb_lambda > 0.0)
    {
        r.lambda = p->deb_lambda;
    }
    else if (r.season_start.kind == CueKind::always)
    {
        r.lambda = 1.0;
    }
    else if (is_calendar(&r.season_start) && is_calendar(&r.season_end))
    {
        const bool south = p->latitude_deg != -999.0 && p->latitude_deg < 0.0;
        const int days = (calendar_day(&r.season_end, south) - calendar_day(&r.season_start, south) + 365) % 365;
        r.lambda = days > 0 ? days / 365.0 : 1.0;
    }
    else if (r.batch == BatchRule::pecquerie)
    {
        throw std::invalid_argument(
            "deb_lambda must be given when the breeding season is not set by two days of the year");
    }
    if (p->deb_lambda_change != "none" && p->deb_lambda_change != "pregnancy")
    {
        throw std::invalid_argument("deb_lambda_change must be none or pregnancy");
    }
    r.lambda_change = p->deb_lambda_change == "pregnancy" ? LambdaChange::pregnancy : LambdaChange::none;
    if (p->deb_reproduction_mode != "oviparous" && p->deb_reproduction_mode != "viviparous")
    {
        throw std::invalid_argument("deb_reproduction_mode must be oviparous or viviparous");
    }
    r.mode = p->deb_reproduction_mode == "viviparous" ? ReproductionMode::viviparous : ReproductionMode::oviparous;
    r.continuous = p->deb_reproduction == "continuous";
    if (r.mode == ReproductionMode::viviparous && r.continuous)
    {
        throw std::invalid_argument("deb_reproduction_mode viviparous needs deb_reproduction clutches");
    }
    if (!(p->deb_young_birth_maturity_J >= 0.0))
    {
        throw std::invalid_argument("deb_young_birth_maturity_J must be at least 0 (0 = deb_E_Hb)");
    }
    r.young_birth_maturity_J = p->deb_young_birth_maturity_J > 0.0 ? p->deb_young_birth_maturity_J : p->deb_E_Hb;
    return r;
}

bool cue_fires(const Cue *cue, const BreedingContext *c)
{
    switch (cue->kind)
    {
    case CueKind::always:
        return true;
    case CueKind::never:
        return false;
    case CueKind::day:
    case CueKind::summer_solstice:
    case CueKind::autumn_equinox:
    case CueKind::winter_solstice:
    case CueKind::spring_equinox:
        return day_of(c->day_of_year) == calendar_day(cue, south_of_equator(cue, c->latitude_deg));
    case CueKind::warm:
        return c->temperature_mean_before_C < cue->value && c->temperature_mean_C >= cue->value;
    case CueKind::cool:
        return c->temperature_mean_before_C >= cue->value && c->temperature_mean_C < cue->value;
    case CueKind::buffer_empty:
        return c->buffer_exhausted;
    }
    return false;
}

void update_breeding_season(const ReproductionRules *rules, DebState *s, double day_of_year, double latitude_deg,
                            double temperature_body_C, double hours)
{
    // the mean body temperature of the temperature cues, exponential over temperature_days:
    //   T_mean <- T_mean + (T - T_mean) (1 - exp(-t / t_mean))
    const bool first = !s->season_set || std::isnan(s->temperature_mean_C);
    const double before = first ? temperature_body_C : s->temperature_mean_C;
    if (first)
    {
        s->temperature_mean_C = temperature_body_C;
    }
    else
    {
        s->temperature_mean_C +=
            (temperature_body_C - s->temperature_mean_C) * (1.0 - std::exp(-hours / (24.0 * rules->temperature_days)));
    }
    const BreedingContext context{day_of_year, latitude_deg, s->temperature_mean_C, before, s->buffer_exhausted};
    if (!s->season_set)
    {
        // the season of the start: open with the start cue always, at the threshold of warm, or
        // between the days of a calendar season (over the new year when it ends before it starts)
        s->season_set = true;
        s->in_season =
            rules->season_start.kind == CueKind::always ||
            (rules->season_start.kind == CueKind::warm && s->temperature_mean_C >= rules->season_start.value);
        if (is_calendar(&rules->season_start) && is_calendar(&rules->season_end))
        {
            const int day = day_of(day_of_year);
            const int start = calendar_day(&rules->season_start, south_of_equator(&rules->season_start, latitude_deg));
            const int end = calendar_day(&rules->season_end, south_of_equator(&rules->season_end, latitude_deg));
            s->in_season = start <= end ? day >= start && day < end : day >= start || day < end;
        }
    }
    if (!s->in_season && cue_fires(&rules->season_start, &context))
    {
        s->in_season = true;
    }
    else if (s->in_season && cue_fires(&rules->season_end, &context))
    {
        s->in_season = false;
    }
}

double batch_target_J(const ReproductionRules *rules, const DebState *s, double egg_reserve_J)
{
    // n E_0, or [E_B] L^3 (the target of Pecquerie et al. 2009, E_B* = min(E_R, [E_B] L_V^3), whose
    // minimum spawn() applies with the last batch)
    return rules->batch_size == BatchSize::clutch ? rules->clutch_size * egg_reserve_J
                                                  : rules->batch_J_cm3 * s->length_cm * s->length_cm * s->length_cm;
}

BatchDraw batch_draw(const ReproductionRules *rules, const BatchInputs *in)
{
    // Pecquerie et al. (2009) Eqs. B1-B2 (reproduction.h), as evaluated here:
    //   p_Cm = [E_m] (v L^2 + k_M L^3) / (1 + 1/g),
    //   p_B = max((kappa_R / lambda) ((1 - kappa) p_Cm - k_J E_H^p), kappa_R p_R),
    // drawn while the buffer holds the excess over the gain for a whole step, else the gain
    const double l2 = in->length_cm * in->length_cm, l3 = l2 * in->length_cm;
    const double ad_libitum = in->reserve_density_max *
                              (in->energy_conductance * l2 + in->somatic_maintenance_rate * l3) /
                              (1.0 + 1.0 / in->investment_ratio);
    const double preparation =
        std::max(rules->kappa_R / in->lambda * ((1.0 - in->kappa) * ad_libitum - in->maturity_maintenance_J_d), 0.0);
    const double gain = rules->kappa_R * std::max(in->allocation_J_d, 0.0);
    const double fastest = std::max(preparation, gain);
    if (in->buffer_J >= (fastest - gain) * in->step_d)
        return {fastest, false};
    return {gain, true};
}

void start_pregnancy_if_ready(const ReproductionRules *rules, DebState *s, double egg_reserve_J, bool adult)
{
    if (rules->mode != ReproductionMode::viviparous || !s->in_season || s->pregnant || !adult)
        return;
    const double litter = batch_target_J(rules, s, egg_reserve_J);
    if (*clutch_source(rules, s) < litter)
        return;
    s->pregnant = true;
    s->litter_J = litter;
    s->young_reserve_J = egg_reserve_J; // the embryo starts as an egg
    s->young_length_cm = 0.0;
    s->young_maturity_J = 0.0;
}

void change_lambda(const ReproductionRules *rules, DebState *s, double days)
{
    // deb_lambda_change = pregnancy (as NicheMapR's ectotherm model, to compare with it):
    //   lambda <- lambda - t_pregnant / 365 d, and 0.1 when below 0
    if (rules->lambda_change != LambdaChange::pregnancy || !s->pregnant)
        return;
    s->lambda -= days / 365.0;
    if (s->lambda < 0.0)
        s->lambda = 0.1;
}

bool spawn(const ReproductionRules *rules, DebState *s, double egg_reserve_J, bool adult)
{
    double &source = *clutch_source(rules, s);
    if (rules->mode == ReproductionMode::viviparous)
    {
        // birth: the embryo has the maturity of the young at birth; the litter leaves the mother
        if (!s->pregnant || s->young_maturity_J < rules->young_birth_maturity_J)
            return false;
        source = std::max(source - s->litter_J, 0.0);
        s->eggs += eggs_in(rules, s->litter_J, batch_target_J(rules, s, egg_reserve_J), egg_reserve_J);
        s->clutches += 1.0;
        s->pregnant = false;
        s->litter_J = s->young_reserve_J = s->young_length_cm = s->young_maturity_J = 0.0;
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
    const double target = batch_target_J(rules, s, egg_reserve_J);
    const bool complete = source > target;
    const bool last = rules->season_end.kind == CueKind::buffer_empty && s->buffer_exhausted && source > 0.0;
    if (!complete && !last)
        return false;
    const double laid = complete ? target : source;
    source -= laid;
    s->eggs += eggs_in(rules, laid, target, egg_reserve_J);
    s->clutches += 1.0;
    return true;
}

} // namespace ectophys
