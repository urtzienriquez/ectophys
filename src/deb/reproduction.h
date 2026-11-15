// Reproduction in the energy budget: the breeding season, how a clutch is prepared (from the
// reproduction buffer or a batch buffer) and how the young leave (eggs or live birth). The state
// is in DebState (energy_budget.h).
//
// Breeding season, updated hourly: a closed season opens on its start cue, an open one closes on
// its end cue (deb_breeding_start, deb_breeding_end):
//   always (start), never (end)   the defaults
//   day                           deb_breeding_start_day, deb_breeding_end_day
//   summer_solstice, autumn_equinox, winter_solstice, spring_equinox
//                                 days 173, 266, 357, 80 in the north; the opposite season in the south
//   warm (start), cool (end)      the mean body temperature crosses deb_breeding_start_C or
//                                 deb_breeding_end_C within the hour; exponential mean over
//                                 deb_breeding_temperature_d (trigger T_R, Pecquerie et al. 2009)
//   buffer_empty (end)            the batch emptied the buffer: the last, smaller batch is laid
//                                 (internal trigger, Pecquerie et al. 2009; deb_batch = pecquerie)
// At the start, a calendar season is open between its days, warm is open at its threshold, always
// is open.
// New cue: CueKind value, start_cues or end_cues, parse_cue(), its parameter, a case in cue_fires(), and any new input
// in BreedingContext.
//
// Batch buffer (deb_batch = pecquerie; Pecquerie et al. 2009, J. Sea Res. 62: 93-105, App. B).
// As printed (Eqs. B1-B4): from the season start a batch is drawn from the buffer at
//   p_B = (kappa_R / lambda) ((1 - kappa) p_Cm - p_J),  p_Cm = [E_m] (v L^2 + k_M L^3) / (1 + 1/g),
//   at least p_R; complete at E_B* = min(E_R, [E_B] L^3); at spawning E_R -= E_B*, E_B = 0.
// Evaluated: the lower bound is kappa_R p_R (the buffer keeps kappa_R); the batch is a separate
// account (printed E_R = E_R + E_B); p_J = k_J E_H^p, k_M = [p_M] / [E_G]; the draw exceeds the
// gain only while the buffer can supply the excess over a whole step, else the buffer is
// exhausted; target [E_B] L^3 (deb_batch_size = structure) or n E_0 (clutch), the rest kept;
// eggs = energy / E_0 of the parameters; lambda = deb_lambda, or when 0 the calendar season's
// fraction of the year. Fills only in season, after puberty, not pregnant; under starvation it
// pays maintenance after the buffer, before structure.
//
// Viviparity: a clutch ready in season starts a pregnancy; one embryo develops from E_0 at the
// mother's temperature, and the young are born at deb_young_birth_maturity_J (0 = E_H^b). The
// litter's energy leaves the buffers and the young are counted when the pregnancy begins, so a
// starving mother never pays from the litter (NicheMapR pays from the batch). No young if she
// dies first; no batch during a pregnancy.
// deb_lambda_change = pregnancy (as NicheMapR): lambda -= fraction of the year pregnant, 0.1 when
// below 0.

#ifndef ECTOPHYS_DEB_REPRODUCTION_H
#define ECTOPHYS_DEB_REPRODUCTION_H

#include "../base/types.h"

#include "../parameters/options.h" // IWYU pragma: keep (OPTION_VALUE, OPTION_NAME)
#include "../parameters/parameters.h"

struct DebState;

// clang-format would wrap the list
// clang-format off
#define CUE_KIND_VALUES(X)                                                                                             \
    X(CueKind, always) X(CueKind, never) X(CueKind, day)                                                               \
    X(CueKind, summer_solstice) X(CueKind, autumn_equinox) X(CueKind, winter_solstice) X(CueKind, spring_equinox)      \
    X(CueKind, warm) X(CueKind, cool) X(CueKind, buffer_empty)
// clang-format on
enum CueKind : u32
{
    CUE_KIND_VALUES(OPTION_VALUE) CueKind_count
};
const char *const cue_kind_names[] = {CUE_KIND_VALUES(OPTION_NAME)};
// the cues allowed at the start and at the end of a season, in the order of the messages
const CueKind start_cues[] = {
    CueKind_always,         CueKind_day, CueKind_summer_solstice, CueKind_autumn_equinox, CueKind_winter_solstice,
    CueKind_spring_equinox, CueKind_warm};
const CueKind end_cues[] = {
    CueKind_never,          CueKind_day,  CueKind_summer_solstice, CueKind_autumn_equinox, CueKind_winter_solstice,
    CueKind_spring_equinox, CueKind_cool, CueKind_buffer_empty};
// the cue of a name among those allowed at the start (or the end) of a season; CueKind_count, and
// it fails (base/errors.h), for another name
static CueKind find_cue_kind(const char *parameter, const char *name, bool start);

// day of the year (day) or temperature, C (warm, cool)
struct Cue
{
    CueKind kind;
    f64 value;
};
struct BreedingContext
{
    f64 day_of_year;               // 1-365 (NaN: not given)
    bool south;                    // the hemisphere of the solstices and equinoxes
    f64 temperature_mean_C;        // mean body temperature of the temperature cues
    f64 temperature_mean_before_C; // an hour before
    bool buffer_exhausted;         // in the last hour
    bool laid_this_season;         // a clutch since the season opened
};

#define BATCH_RULE_VALUES(X) X(BatchRule, none) X(BatchRule, pecquerie) // deb_batch
enum BatchRule : u32
{
    BATCH_RULE_VALUES(OPTION_VALUE) BatchRule_count
};
const char *const batch_rule_names[] = {BATCH_RULE_VALUES(OPTION_NAME)};
#define BATCH_SIZE_VALUES(X) X(BatchSize, clutch) X(BatchSize, structure) // deb_batch_size
enum BatchSize : u32
{
    BATCH_SIZE_VALUES(OPTION_VALUE) BatchSize_count
};
const char *const batch_size_names[] = {BATCH_SIZE_VALUES(OPTION_NAME)};
#define REPRODUCTION_MODE_VALUES(X) X(ReproductionMode, oviparous) X(ReproductionMode, viviparous)
enum ReproductionMode : u32 // deb_reproduction_mode
{
    REPRODUCTION_MODE_VALUES(OPTION_VALUE) ReproductionMode_count
};
const char *const reproduction_mode_names[] = {REPRODUCTION_MODE_VALUES(OPTION_NAME)};
#define LAMBDA_CHANGE_VALUES(X) X(LambdaChange, none) X(LambdaChange, pregnancy) // deb_lambda_change
enum LambdaChange : u32
{
    LAMBDA_CHANGE_VALUES(OPTION_VALUE) LambdaChange_count
};
const char *const lambda_change_names[] = {LAMBDA_CHANGE_VALUES(OPTION_NAME)};
#define DEB_REPRODUCTION_VALUES(X) X(DebReproduction, clutches) X(DebReproduction, continuous) // deb_reproduction
enum DebReproduction : u32
{
    DEB_REPRODUCTION_VALUES(OPTION_VALUE) DebReproduction_count
};
const char *const deb_reproduction_names[] = {DEB_REPRODUCTION_VALUES(OPTION_NAME)};

// Fixed by the (zoomed) parameters.
struct ReproductionRules
{
    Cue season_start, season_end;
    f64 temperature_mean_days; // d
    BatchRule batch;
    BatchSize batch_size;
    f64 batch_J_cm3; // [E_B]
    f64 clutch_size; // n, eggs per clutch
    f64 kappa_R;
    f64 season_fraction; // lambda (deb_lambda), at the start of a run
    LambdaChange lambda_change;
    ReproductionMode mode;
    f64 young_birth_maturity_J; // E_H at the birth of the young (viviparous)
    bool continuous;            // deb_reproduction = continuous (males)
    bool south;                 // latitude_deg < 0: the solstices and equinoxes of the south
};
static ReproductionRules make_reproduction_rules(const Parameters *pars);

// One case per kind of cue.
static bool cue_fires(const Cue *cue, const BreedingContext *context);
// Hourly: the mean body temperature, then the season opens or closes (the first update sets
// the starting season).
static void update_breeding_season(const ReproductionRules *rules, DebState *state, f64 day_of_year,
                                   f64 temperature_body_C, f64 hours);

// n E_0, or [E_B] L^3.
static f64 batch_target_J(const ReproductionRules *rules, const DebState *state, f64 egg_reserve_J);

// p_B of Eqs. B1-B2 (per physiological day), and whether the buffer limits it.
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
};
static BatchDraw batch_draw(const ReproductionRules *rules, const BatchInputs *in);

// Viviparous: a ready litter leaves the buffers, its young are counted, its embryo starts as an egg.
static void start_pregnancy_if_ready(const ReproductionRules *rules, DebState *state, f64 egg_reserve_J, bool adult);
// over days of real time
static void reduce_season_fraction(const ReproductionRules *rules, DebState *state, f64 days);

// Lays a clutch, gives birth, or (males) releases the buffer. Returns whether it did.
static bool spawn(const ReproductionRules *rules, DebState *state, f64 egg_reserve_J, bool adult);

#endif
