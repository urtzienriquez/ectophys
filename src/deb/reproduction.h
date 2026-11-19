// Reproduction: the breeding season, clutch preparation (reproduction or batch buffer) and how the
// young leave (eggs or live birth). State in DebState; science in docs/processes.md.

#ifndef ECTOPHYS_DEB_REPRODUCTION_H
#define ECTOPHYS_DEB_REPRODUCTION_H

struct DebState;

// in the order of the error messages
const CueKind start_cues[] = {
    CueKind_always,         CueKind_day, CueKind_summer_solstice, CueKind_autumn_equinox, CueKind_winter_solstice,
    CueKind_spring_equinox, CueKind_warm};
const CueKind end_cues[] = {
    CueKind_never,          CueKind_day,  CueKind_summer_solstice, CueKind_autumn_equinox, CueKind_winter_solstice,
    CueKind_spring_equinox, CueKind_cool, CueKind_buffer_empty};

// value: day of the year (day) or temperature in C (warm, cool)
struct Cue
{
    CueKind kind;
    f64 value;
};
struct BreedingContext
{
    f64 day_of_year; // 1-366 (NaN: not given)
    bool south;
    f64 temperature_mean_C;        // running mean body temperature
    f64 temperature_mean_before_C; // an hour before
    bool buffer_exhausted;         // in the last hour
    bool laid_this_season;
};

// From the zoomed parameters.
struct ReproductionRules
{
    Cue season_start, season_end;
    f64 temperature_mean_d;
    BatchRule batch;
    BatchSize batch_size;
    f64 batch_J_cm3; // [E_B]
    f64 clutch_size; // n, eggs
    f64 kappa_R;
    f64 season_fraction; // lambda at the start of a run
    LambdaChange lambda_change;
    ReproductionMode mode;
    f64 young_birth_maturity_J; // viviparous
    bool continuous;            // males
    bool south;                 // latitude_deg < 0
};
// calendar_day: the opposite season in the south.
static bool is_calendar(const Cue *cue);
static s32 calendar_day(const Cue *cue, bool south);
static Cue cue_of(CueKind kind, f64 day, f64 temperature_C);
static ReproductionRules make_reproduction_rules(const Parameters *pars); // checked by check_parameters
// Hourly: updates the mean body temperature, then opens or closes the season (the first call sets
// the starting season).
static void update_breeding_season(const ReproductionRules *rules, DebState *state, f64 day_of_year,
                                   f64 temperature_body_C, f64 hours);

// p_B of Eqs. B1-B2 (J per physiological day), capped so E_R does not go negative over the step;
// buffer_exhausted: the buffer limits it.
struct BatchDraw
{
    f64 rate_J_d;
    bool buffer_exhausted;
};
struct BatchInputs
{
    f64 kappa, reserve_density_max, energy_conductance, investment_ratio, somatic_maintenance_rate;
    f64 maturity_maintenance_J_d; // k_J E_H^p
    f64 length_cm, buffer_J, allocation_J_d, season_fraction, step_d;
    f64 buffer_rate_J_d; // dE_R/dt before the draw
};
static BatchDraw batch_draw(const ReproductionRules *rules, const BatchInputs *in);

// Viviparous: a ready litter leaves the buffers, its young are counted, its embryo starts as an egg.
static void start_pregnancy_if_ready(const ReproductionRules *rules, DebState *state, f64 egg_reserve_J, bool adult);
// days: real time
static void reduce_season_fraction(const ReproductionRules *rules, DebState *state, f64 days);

// Lays a clutch, gives birth, or (males) releases the buffer. Returns whether it did.
static bool spawn(const ReproductionRules *rules, DebState *state, f64 egg_reserve_J, bool adult);

#endif
