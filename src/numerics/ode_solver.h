// Adaptive ODE integrators for dy/dt = f(t, y): Dormand-Prince 5(4), Rodas4, or automatic
// switching by stiffness (as LSODA, Petzold 1983). advance_to() integrates to a target or stops at
// an event, where the stop condition first becomes negative.

#ifndef ECTOPHYS_NUMERICS_ODE_SOLVER_H
#define ECTOPHYS_NUMERICS_ODE_SOLVER_H

// the body has at most 11
const u64 max_ode_states = 16;

struct SolverOptions
{
    IntegrationMethod method;
    f64 relative_tolerance[max_ode_states];
    f64 absolute_tolerance[max_ode_states];
    // in the integration's time unit (s for a run, d for the energy budget)
    f64 initial_step;
    f64 max_step;
    f64 min_step;
    f64 time_tolerance_s; // times closer than this are the same
    s64 max_step_count;
    // rosenbrock: the states the rates depend on (Jacobian columns computed); the others only
    // accumulate (zero columns). None given: every state.
    u64 coupled_states[max_ode_states];
    u64 coupled_state_count;
};

// steps in seconds, as for a run
static SolverOptions default_solver_options()
{
    SolverOptions options = {};
    options.method = IntegrationMethod_dormand_prince;
    options.initial_step = 1.0;
    options.max_step = 600.0;
    options.min_step = 1.0e-6;
    options.max_step_count = 100000000;
    return options;
}

// data is that given to make_ode_integrator; an event is where the stop condition first becomes negative.
typedef void DerivativeFunction(void *data, f64 time, const f64 *state, f64 *rates);
typedef f64 StopFunction(void *data, const f64 *state);

enum IntegrationOutcome : u32
{
    IntegrationOutcome_reached_target,
    IntegrationOutcome_event,
    IntegrationOutcome_count
};

// Read anything; change it only through the functions below.
struct OdeIntegrator
{
    DerivativeFunction *derivatives;
    StopFunction *stop_condition;
    void *data;
    SolverOptions options;
    IntegrationMethod method; // of the next step: dormand_prince or rosenbrock
    f64 time;
    u64 state_count;
    f64 state[max_ode_states];
    f64 base_time;    // time of the steps' base point (time may be snapped to a target)
    f64 step;         // asked by the error control; not reduced by a step shortened to a target
    bool new_state;   // after construction, set_state or an event: check the stop condition
    bool needs_start; // base-point data must be (re)computed
    // cost counters
    s64 accepted_steps, rejected_steps, evaluations;
    s64 rosenbrock_steps;
    // automatic: stiffness-test counters (ode_solver.cpp)
    s32 explicit_steps_since_test, explicit_steps_between_tests;
    s32 implicit_steps, short_implicit_steps;
    // rates at the base point (f), the stages, the trial state and its error estimate
    f64 rates[max_ode_states], stage[max_ode_states], trial[max_ode_states], error[max_ode_states];
    f64 k[7][max_ode_states]; // k_1 ... k_7
    // rosenbrock: coupled state indices, Jacobian J (rows: states; columns: coupled states), df/dt,
    // and I / (gamma h) - J factorised for step_factorised
    u64 coupled[max_ode_states];
    u64 coupled_count;
    bool is_coupled[max_ode_states];
    f64 jacobian[max_ode_states * max_ode_states], time_rate[max_ode_states];
    LuFactors implicit_matrix;
    f64 step_factorised;
};

static OdeIntegrator make_ode_integrator(DerivativeFunction *derivatives, StopFunction *stop_condition, void *data,
                                         const f64 *initial_state, u64 state_count, f64 start_time,
                                         const SolverOptions *options);
// Restarts step-size control from the initial step (when the dynamics change).
static void restart_step(OdeIntegrator *integrator);
// The derivatives changed at the current state (place, inputs): steps restart from it, as after set_state.
static void derivatives_changed(OdeIntegrator *integrator);
// Replaces the state at the current time; the step size is kept.
static void set_state(OdeIntegrator *integrator, const f64 *state);
// Steps never cross target_time. Returns event, at the event, if the stop condition becomes negative
// first or is negative at the start; a step whose derivatives fail is retried shorter.
static IntegrationOutcome advance_to(OdeIntegrator *integrator, f64 target_time);

#endif
