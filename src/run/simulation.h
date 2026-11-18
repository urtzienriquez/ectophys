// Runs the model and returns the results in memory (for the command line and the C library, which
// R and Julia use).
// A run is three independent choices:
//   mode: how the body temperature is found
//     transient     integrated through time with the body water
//     steady_state  the steady state of every row
//     given         read from the environment (temperature_core_C)
//   deb: the energy budget (src/deb/), in any mode
//   behaviour: in transient and steady_state runs from a microclimate
// and the other calculations: a decision explained, the energy budget alone, the body geometry,
// the core from the skin, the environment of a place; and what each takes.

#ifndef ECTOPHYS_RUN_SIMULATION_H
#define ECTOPHYS_RUN_SIMULATION_H

#include "../base/types.h"

#include <assert.h>
#include <math.h>

#include "../animal/life_cycle.h"
#include "../base/arena.h"
#include "../base/csv.h"
#include "../deb/energy_budget.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"
#include "../parameters/parameters.h"
#include "output.h"

// The environment of a run: one place given as a table, or a habitat whose places behaviour chooses
// (one of them is set).
struct RunEnvironment
{
    const EnvironmentTable *table;
    const Habitat *habitat;
};

// Whether a calculation other than a run was given what it takes: a microclimate (place, explain, a
// folder written) or an environment table (geometry's masses, core_from_skin, deb), and one
// animal, not a life cycle; else it fails, naming the calculation.
static bool given_what_it_takes(const char *calculation, bool takes_microclimate, bool given, bool life_cycle);
// The environment table of the animal's usual place (microhabitat, shade_percent,
// water_depth_fraction): what a run without behaviour takes from the microclimate.
static SimulationResult run_place_environment(const Parameters *pars, const Microclimate *climate, Arena *arena);

// A run of a life cycle (animal/life_cycle.h; one animal: single_set_cycle()): in one place,
// from the named columns of a table (the table route), or among the places of a microclimate,
// with or without behaviour (the habitat route).
static SimulationResult run_simulation(const LifeCycle *given_cycle, const NamedColumns *columns, Arena *arena);
static SimulationResult run_simulation(const LifeCycle *given_cycle, const Microclimate *microclimate, Arena *arena);

// The moment of a decision to explain: its hour (by the day of the year and the hour of the day
// of the microclimate) and the animal's body and place then.
// Its numbers, X(member, default), in the order of the struct (NaN: must be given): the hour,
// the body temperature, the hydration (m / W), the shade at the surface, the depth in water,
// and the time on its soil; and where it is, a text ("surface").
#define DECISION_MOMENT_NUMBERS(X)                                                                                     \
    X(day_of_year, NAN)                                                                                                \
    X(hour, NAN)                                                                                                       \
    X(temperature_core_C, NAN)                                                                                         \
    X(hydration, 1.0)                                                                                                  \
    X(shade_percent, 0.0)                                                                                              \
    X(water_depth_fraction, 0.0)                                                                                       \
    X(time_since_contact_s, 3600.0)                                                                                    \
    X(recovering, 0.0) /* 1: drinking back to hydration_resume (the run's memory of the hours before) */               \
    X(thirsty, 0.0)    /* 1: thirsty in the hour before (thirst holds until the body is full) */
#define DECISION_MOMENT_MEMBER(member, default_value) f64 member;
struct DecisionMoment
{
    DECISION_MOMENT_NUMBERS(DECISION_MOMENT_MEMBER)
    const char *microhabitat;
    const char *orientation, *body_state; // its posture now; none: those of the parameters
};
#undef DECISION_MOMENT_MEMBER
#define DECISION_MOMENT_NAME(member, default_value) #member,
const char *const decision_moment_number_names[] = {DECISION_MOMENT_NUMBERS(DECISION_MOMENT_NAME)};
#undef DECISION_MOMENT_NAME
#define DECISION_MOMENT_POINTER(member, default_value) &DecisionMoment::member,
f64 DecisionMoment::*const decision_moment_numbers[] = {DECISION_MOMENT_NUMBERS(DECISION_MOMENT_POINTER)};
#undef DECISION_MOMENT_POINTER

static DecisionMoment default_decision_moment();

// A value of the moment by its name (day_of_year, ..., microhabitat), from its text.
static void set_moment_value(DecisionMoment *now, const char *name, const char *text, Arena *arena);

// One decision of behaviour explained: every option predicted, a row each (chosen 1 for the one
// chosen), the steps of the rules in words (steps) and the place chosen (info "chosen").
static SimulationResult explain_decision(const Parameters *pars, const Microclimate *climate, const DecisionMoment *now,
                                         Arena *arena);
// The energy budget alone (run_deb in R and Julia, the command line's deb): a run of the table
// (time_s, temperature_core_C, foraging; day_of_year for a breeding season) in mode given, with
// the DEB model of the settings, the standard one when they have deb = none.
static SimulationResult run_energy_budget(const Parameters *pars, const NamedColumns *columns, Arena *arena);
// The body geometry (areas, lengths, volume, internal conductances) for each standard mass (none:
// the parameters').
static SimulationResult run_body_geometry(const Parameters *pars, const F64Array *standard_masses_g, Arena *arena);
// T_c from Eq. 7 at steady state with the measured temperature_skin_C, as Tracy's Table 3.
static SimulationResult run_core_from_skin(const Parameters *pars, const NamedColumns *columns, Arena *arena);

#endif
