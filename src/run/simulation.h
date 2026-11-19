// Runs the model and the other calculations, results in memory, for the command line and the C
// library. A run's mode (transient, steady_state, given), deb and behaviour are independent.

#ifndef ECTOPHYS_RUN_SIMULATION_H
#define ECTOPHYS_RUN_SIMULATION_H

// One place given as a table, or a habitat whose places behaviour chooses; exactly one is set.
struct RunEnvironment
{
    const EnvironmentTable *table;
    const Habitat *habitat;
};

// Fails, naming the calculation, unless it has its microclimate or table and one animal.
static bool given_what_it_takes(const char *calculation, bool takes_microclimate, bool given, bool life_cycle);
// The environment table a run without behaviour takes from the microclimate.
static SimulationResult run_place_environment(const Parameters *pars, const Microclimate *climate, Arena *arena);

// A run of a life cycle (one animal: single_set_cycle()), from a table or a microclimate.
static SimulationResult run_simulation(const LifeCycle *given_cycle, const NamedColumns *columns, Arena *arena);
static SimulationResult run_simulation(const LifeCycle *given_cycle, const Microclimate *microclimate, Arena *arena);

// The moment of a decision to explain. X(member, default), NaN: must be given; hydration is m / W.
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
    const char *orientation, *body_state; // none: those of the parameters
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

// A row per option predicted (chosen: 1), the rules' steps, and the place chosen (info "chosen").
static SimulationResult explain_decision(const Parameters *pars, const Microclimate *climate, const DecisionMoment *now,
                                         Arena *arena);
// The energy budget alone, in mode given; DEB model std when deb = none.
static SimulationResult run_energy_budget(const Parameters *pars, const NamedColumns *columns, Arena *arena);
// Areas, lengths, volume and internal conductances for each standard mass (none: the parameters').
static SimulationResult run_body_geometry(const Parameters *pars, const F64Array *standard_masses_g, Arena *arena);
// T_c from Eq. 7 at steady state with the measured temperature_skin_C, as Tracy's Table 3.
static SimulationResult run_core_from_skin(const Parameters *pars, const NamedColumns *columns, Arena *arena);

#endif
