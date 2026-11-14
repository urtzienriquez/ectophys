// Adaptive ODE integrators, dy/dt = f(t, y), driven by the caller: advance_to(t) integrates to
// t or stops at an event, where the stop condition first becomes negative (located by the
// Illinois method); the caller may then set_state() and continue. Methods (IntegrationMethod):
//   dormand_prince  explicit Runge-Kutta 5(4) (Dormand and Prince 1980; Hairer, Norsett and
//                   Wanner 1993, Sec. II.5): 6 evaluations per step; steps limited to about 3.3
//                   time constants of the fastest part of the system
//   rosenbrock      Rodas4 (Hairer and Wanner 1996, Sec. IV.7, RODAS): 6 evaluations and a
//                   Jacobian per step, L-stable
//   automatic       switches by stiffness: Dormand-Prince while accuracy limits its steps,
//                   Rosenbrock while stability would (as LSODA, Petzold 1983)
//
//   OdeIntegrator integrator = make_ode_integrator(derivatives, stop_condition, &data, state, state_count,
//                                                  start_time, &options, arena);
//   for (u64 i = 0; i < target_count; ++i) {
//     while (advance_to(&integrator, targets[i]) == IntegrationOutcome_event) {
//       ... handle the event, e.g. set_state(&integrator, &changed_state) ...
//     }
//     ... output at targets[i]: integrator.state ...
//   }

#ifndef ECTOPHYS_NUMERICS_ODE_SOLVER_H
#define ECTOPHYS_NUMERICS_ODE_SOLVER_H

#include "../base/types.h"

#include "../base/arena.h"
#include "linear_algebra.h"
#include "../parameters/options.h"

// IntegrationMethod is an option family of parameters/options.h (the setting solver)

// the body has at most 11
const u64 max_ode_states = 16;

struct SolverOptions
{
    IntegrationMethod method;
    f64 relative_tolerance[max_ode_states]; // one per state
    f64 absolute_tolerance[max_ode_states]; // one per state
    // in the unit of time of the integration (s for a run, d for the energy budget)
    f64 initial_step;
    f64 max_step;
    f64 min_step;
    f64 time_tolerance; // times closer than this are the same
    s64 max_step_count;
    // rosenbrock: the states the rates depend on (Jacobian columns computed); the others only
    // accumulate (zero columns). None: every state.
    u64 coupled_states[max_ode_states];
    u64 coupled_state_count;
};

// Dormand-Prince, first step 1, steps 1e-6 to 600, at most 1e8 (a run: seconds)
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

// The rates at a time, and the stop condition (event where it first becomes negative); data
// is that given to make_ode_integrator.
typedef void DerivativeFunction(void *data, f64 time, const f64 *state, f64 *rates);
typedef f64 StopFunction(void *data, const f64 *state);

enum IntegrationOutcome : u32
{
    IntegrationOutcome_reached_target,
    IntegrationOutcome_event,
    IntegrationOutcome_count
};

// An integration in progress. Read anything; change it through the functions below.
struct OdeIntegrator
{
    DerivativeFunction *derivatives;
    StopFunction *stop_condition;
    void *data; // for both
    SolverOptions options;
    IntegrationMethod method; // of the next step: dormand_prince or rosenbrock
    f64 time;
    u64 state_count;
    f64 state[max_ode_states];
    f64 base_time;    // time of the steps' base point (time may be snapped to a target)
    f64 step;         // asked by the error control; not reduced by a step shortened to a target
    bool new_state;   // new (construction, set_state, event): check the stop condition
    bool needs_start; // base-point data must be (re)computed
    // cost: steps, derivative evaluations, Rosenbrock steps, method switches (automatic)
    s64 accepted_steps, rejected_steps, evaluations;
    s64 rosenbrock_steps;
    // automatic: stiffness-test counters (ode_solver.cpp)
    s32 explicit_steps_since_test, explicit_steps_between_tests;
    s32 implicit_steps, short_implicit_steps;
    // rates at the base point (f), the stages, the trial state and its error estimate
    f64 rates[max_ode_states], stage[max_ode_states], trial[max_ode_states], error[max_ode_states];
    f64 k[7][max_ode_states]; // k_1 ... k_7
    // rosenbrock: coupled state indices, Jacobian J (rows: states; columns: coupled states), df/dt,
    // and I / (gamma h) - J factorised for h_factorised
    u64 coupled[max_ode_states];
    u64 coupled_count;
    bool is_coupled[max_ode_states];
    f64 jacobian[max_ode_states * max_ode_states], time_rate[max_ode_states];
    LuFactors implicit_matrix;
    f64 step_factorised;
    f64 step_time_rate; // step size df/dt was computed for
    // temporaries of a step, given back at its end: the owner's arena, which outlives the integrator
    Arena *arena;
};

static OdeIntegrator make_ode_integrator(DerivativeFunction *derivatives, StopFunction *stop_condition, void *data,
                                         const f64 *initial_state, u64 state_count, f64 start_time,
                                         const SolverOptions *options, Arena *arena);
// Integrates to target_time (steps never cross it). Returns event, with time and state at the
// event, if the stop condition becomes negative first or is negative at the start. A step whose
// derivative function fails is rejected and retried shorter.
static IntegrationOutcome advance_to(OdeIntegrator *integrator, f64 target_time);
// Replaces the state at the current time; the step size is kept.
static void set_state(OdeIntegrator *integrator, const f64 *state);
// Restarts the step-size control from the initial step (when the dynamics change).
static void restart_step(OdeIntegrator *integrator);

#endif
