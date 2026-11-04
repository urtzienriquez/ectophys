// Reproduction in the energy budget: when the animal breeds (the breeding season, opened and
// closed by cues), how a clutch is prepared (from the reproduction buffer, or through a batch
// buffer) and how the young leave the mother (as eggs, or born alive). The rules are plain
// data built once from the parameters (ReproductionRules); the state is part of DebState
// (energy_budget.h); the functions below decide with them, and EnergyBudget integrates.
//
// The breeding season. Every hour the run updates the season (update_breeding_season()): a
// closed season opens when its start cue fires, an open one closes when its end cue fires.
// The cues (deb_breeding_start, deb_breeding_end):
//   always (start)        the animal breeds all year (the default)
//   never (end)           the season, once open, stays open (the default)
//   day                   a day of the year (deb_breeding_start_day, deb_breeding_end_day)
//   summer_solstice, autumn_equinox, winter_solstice, spring_equinox
//                         the days of the year of the solstices and equinoxes, on their usual
//                         dates, 22 June, 23 September, 23 December and 21 March: days 173,
//                         266, 357 and 80 north of the equator, and the opposite season to the
//                         south (357, 80, 173 and 266), by latitude_deg
//   warm (start), cool (end)
//                         the mean body temperature rises to deb_breeding_start_C, or falls
//                         below deb_breeding_end_C (it crosses it in the hour, so that a
//                         season closed otherwise opens again only the next time it warms);
//                         the mean is exponential, over
//                         deb_breeding_temperature_days (the temperature trigger T_R of
//                         Pecquerie et al. 2009, there the surface water temperature, the body
//                         temperature of a fish)
//   buffer_empty (end)    the batch has emptied the reproduction buffer: the last, smaller
//                         batch is laid and the season closes (the internal trigger of
//                         Pecquerie et al. 2009; with deb_batch = pecquerie)
// At the start of a run a calendar season (both cues days of the year) is open when the day
// lies between them, a season that opens on warm is open when the mean is at its threshold,
// and with the start cue always the season is open (always opens it again as soon as an
// end cue closes it).
//
// Adding a cue: a value of CueKind and its name in parse_cue() (reproduction.cpp), its
// parameter (io/parameters.h) if it needs one, a case in cue_fires(), and, if it reads
// something new about the animal or its environment (day length, rain, hours active...), a
// field of BreedingContext filled where the run calls update_breeding_season().
//
// The batch buffer (deb_batch = "pecquerie"; Pecquerie et al. 2009, J. Sea Res. 62: 93-105,
// Appendix B, author version p. 24, and Table 1 p. 42). As printed: the buffer gains
// p_R = (1 - kappa) p_C - p_J after puberty; from the start of the season a batch is prepared
// from the buffer at
//   p_B = (kappa_R / lambda) ((1 - kappa) p_Cm - p_J),  p_Cm = [E_m] (v L_V^2 + k_M L_V^3) / (1 + 1/g)
//   (Eqs. B1, B2), never less than p_R,
// with lambda the largest fraction of the year in which the animal would spawn at ad libitum
// food; the batch is complete at E_B* = min(E_R, [E_B] L_V^3); at spawning
//   E_R(t_B + dt) = E_R(t_B) - E_B*,  E_B(t_B + dt) = 0  (Eqs. B3, B4),
// and the batch that empties the buffer is the last of the season. Evaluated here:
//   - the buffer keeps kappa_R of what is allocated to it (dE_R/dt = kappa_R p_R,
//     energy_budget.h), so p_B, which already carries kappa_R, is in the units of the
//     buffer, and its lower bound is the buffer's gain, kappa_R p_R;
//   - the batch is an account of its own, moved out of the buffer: the printed E_R is
//     E_R + E_B here, and at spawning the batch, not the buffer, steps down;
//   - p_J is that of an adult, k_J E_H^p, and k_M = [p_M] / [E_G];
//   - the batch draws faster than the buffer gains only while the buffer can supply the
//     difference over a whole integration step; once it cannot, the batch takes the gain
//     alone and the buffer is exhausted (so that a step never draws more than the buffer
//     holds);
//   - the target of a batch is [E_B] L^3 (deb_batch_size = "structure", [E_B] =
//     deb_batch_J_cm3), or a clutch of deb_clutch_size eggs, n E_0 (deb_batch_size =
//     "clutch"); a batch above its target lays the target and keeps the rest;
//   - the eggs of a batch are its energy over E_0, with E_0 that of the parameters (the
//     paper sets E_0 from the mother's reserve density at spawning);
//   - lambda is deb_lambda, or, when 0, the length of a calendar season over the year.
// The batch fills only in the season, after puberty and outside a pregnancy, and under
// starvation it pays maintenance after the buffer and before structure.
//
// Viviparity (deb_reproduction_mode = "viviparous"): a clutch ready in the season (its target
// in the batch, or without one in the buffer) starts a pregnancy. One embryo of the litter
// develops from an egg of reserve E_0 by the equations of the embryo (energy_budget.h) at the
// mother's body temperature, and the young are born when it has the maturity
// deb_young_birth_maturity_J (0 = E_H^b), where and when the mother can spawn. The litter's
// energy leaves the batch (or the buffer) when the pregnancy begins, and its young are counted
// then: the deficits of a starving mother are paid from what is left, and then from structure,
// never from the litter (NicheMapR's ectotherm model pays them from the batch and still counts
// the whole litter at birth). The mother carries the litter's mass until the birth; if she
// dies first, no young are born. No batch is prepared during a pregnancy.
// With deb_lambda_change = "pregnancy", lambda falls by the fraction of the year spent
// pregnant and is set to 0.1 when it falls below 0, as in NicheMapR's ectotherm model, with
// which it is compared; "none" (the default) keeps it.

#ifndef ECTOPHYS_DEB_REPRODUCTION_H
#define ECTOPHYS_DEB_REPRODUCTION_H

#include "../core/types.h"

#include "../core/options.h"
#include "../io/parameters.h"

struct DebState;

// the option families of reproduction, as those of core/options.h
// the list as it reads (clang-format would wrap it)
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
// A cue and its value: the day of the year (day) or the temperature (warm, cool), C.
struct Cue
{
    CueKind kind;
    f64 value;
};
// Everything a cue may read at an hour.
struct BreedingContext
{
    f64 day_of_year;               // 1-365 (NaN: not given)
    f64 latitude_deg;              // -999: not given
    f64 temperature_mean_C;        // the mean body temperature of the temperature cues
    f64 temperature_mean_before_C; // and an hour before
    bool buffer_exhausted;         // the batch emptied the reproduction buffer in the last hour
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
#define DEB_RELEASE_VALUES(X) X(DebRelease, clutches) X(DebRelease, continuous) // deb_reproduction
enum DebRelease : u32
{
    DEB_RELEASE_VALUES(OPTION_VALUE) DebRelease_count
};
const char *const deb_release_names[] = {DEB_RELEASE_VALUES(OPTION_NAME)};

// The rules of reproduction, fixed by the parameters (zoomed, deb_zoom).
struct ReproductionRules
{
    Cue season_start, season_end;
    f64 temperature_days; // the time scale of the mean body temperature, d
    BatchRule batch;
    BatchSize batch_size;
    f64 batch_J_cm3; // [E_B]
    f64 clutch_size; // n, eggs per clutch
    f64 kappa_R;
    f64 lambda; // at the start of a run
    LambdaChange lambda_change;
    ReproductionMode mode;
    f64 young_birth_maturity_J; // E_H at the birth of the young (viviparous)
    bool continuous;            // deb_reproduction = continuous (males)
};
static ReproductionRules make_reproduction_rules(const Parameters *parameters);

// Whether a cue fires in a context (one case per kind of cue).
static bool cue_fires(const Cue *cue, const BreedingContext *context);
// The hour's update of the breeding season: the mean body temperature, then the season
// opens or closes on its cues (the first update sets the season of the start).
static void update_breeding_season(const ReproductionRules *rules, DebState *state, f64 day_of_year, f64 latitude_deg,
                                   f64 temperature_body_C, f64 hours);

// The energy a batch (or a clutch) is complete at: n E_0, or [E_B] L^3.
static f64 batch_target_J(const ReproductionRules *rules, const DebState *state, f64 egg_reserve_J);

// The batch's draw on the buffer (per physiological day) and whether the buffer limits it:
// p_B of Eqs. B1-B2 at the state, at least the buffer's gain, while the buffer can supply
// the excess over a step (above).
struct BatchDraw
{
    f64 rate_J_d;
    bool buffer_exhausted;
};
struct BatchInputs
{
    f64 kappa, reserve_density_max, energy_conductance, investment_ratio, somatic_maintenance_rate;
    f64 maturity_maintenance_J_d; // k_J E_H^p
    f64 length_cm, buffer_J, allocation_J_d, lambda, step_d;
};
static BatchDraw batch_draw(const ReproductionRules *rules, const BatchInputs *in);

// A pregnancy begins (viviparous, in the season, an adult not pregnant whose batch, or
// buffer, holds a litter): the litter's energy leaves the buffers, its young are counted, and its
// embryo starts as an egg.
static void start_pregnancy_if_ready(const ReproductionRules *rules, DebState *state, f64 egg_reserve_J, bool adult);
// lambda over a step of real duration days, with deb_lambda_change = pregnancy
static void change_lambda(const ReproductionRules *rules, DebState *state, f64 days);

// Where and when the animal can spawn: lays a clutch (oviparous), gives birth (viviparous)
// or releases the buffer (males). Returns whether it did.
static bool spawn(const ReproductionRules *rules, DebState *state, f64 egg_reserve_J, bool adult);

#endif
