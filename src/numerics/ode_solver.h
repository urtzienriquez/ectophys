// Adaptive integrators of a system of ordinary differential equations, dy/dt = f(t, y),
// driven by the caller: advance_to(t) integrates to time t, or stops earlier at an event,
// the first point where the stop condition becomes negative (located within the step by
// the Illinois method). The caller then decides what to do: stop, or change the state
// with set_state() and continue. The methods (IntegrationMethod) share the step-size
// control and the events:
//   dormand_prince  explicit Runge-Kutta 5(4) (Dormand and Prince 1980; Hairer, Norsett and
//                   Wanner 1993, Sec. II.5): 6 evaluations of f per step. Its steps must
//                   stay below about 3.3 time constants of the fastest part of the system (a
//                   small or wet body, a thin shell, a body in water), however slowly the
//                   environment changes.
//   rosenbrock      linearly implicit Rodas4 (Hairer and Wanner 1996, Sec. IV.7, their code
//                   RODAS): 6 evaluations of f and a Jacobian per step, but stable at any
//                   step (L-stable), so its steps follow the environment, not the body.
//   automatic       each in turn, by the stiffness of the moment: Dormand-Prince while its
//                   steps are limited by accuracy, Rosenbrock while they would be limited
//                   by stability (as LSODA chooses, Petzold 1983).
//
//   OdeIntegrator integrator = make_ode_integrator(derivatives, stop_condition, &data, &state, start_time, &options);
//   for (u64 i = 0; i < target_count; ++i) {
//     while (advance_to(&integrator, targets[i]) == IntegrationOutcome_event) {
//       ... handle the event, e.g. set_state(&integrator, &changed_state) ...
//     }
//     ... output at targets[i]: integrator.state ...
//   }

#ifndef ECTOPHYS_NUMERICS_ODE_SOLVER_H
#define ECTOPHYS_NUMERICS_ODE_SOLVER_H

#include "../core/types.h"

#include <vector>

#include "../core/arena.h"
#include "../core/options.h"
#include "linear_algebra.h"

// the methods, IntegrationMethod: an option family of core/options.h (the setting solver)

struct SolverOptions
{
    IntegrationMethod method;
    std::vector<f64> relative_tolerance; // one per state
    std::vector<f64> absolute_tolerance; // one per state
    f64 initial_step;                    // s
    f64 maximum_step;                    // s
    f64 minimum_step;                    // s
    f64 time_tolerance;                  // times closer than this are the same, s
    s64 maximum_steps;
    // rosenbrock: the states the rates depend on, whose columns of the Jacobian are computed;
    // the others are totals that only accumulate (for example the water lost so far), whose
    // columns are zero. Empty: every state.
    std::vector<u64> coupled_states;
};

// the defaults: Dormand-Prince, a first step of 1 s, steps of 1e-6 s to 10 min, at most 1e8
static SolverOptions default_solver_options()
{
    SolverOptions o = {};
    o.method = IntegrationMethod_dormand_prince;
    o.initial_step = 1.0;
    o.maximum_step = 600.0;
    o.minimum_step = 1.0e-6;
    o.maximum_steps = 100000000;
    return o;
}

// The functions of an integration: the rates of the state at a time, and the stop condition,
// whose event happens where it first becomes negative. Both take the data given to
// make_ode_integrator, what they need besides the state.
typedef void DerivativeFunction(void *data, f64 time, const std::vector<f64> *state, std::vector<f64> *rates);
typedef f64 StopFunction(void *data, const std::vector<f64> *state);

enum IntegrationOutcome : u32
{
    IntegrationOutcome_reached_target,
    IntegrationOutcome_event,
    IntegrationOutcome_count
};

// An integration in progress: what is integrated, where it is, the step-size control and
// what the steps reuse. Read anything; change it through the functions below.
struct OdeIntegrator
{
    DerivativeFunction *derivatives;
    StopFunction *stop_condition;
    void *data; // for both
    SolverOptions options;
    IntegrationMethod method; // of the next step: dormand_prince or rosenbrock
    f64 time;
    std::vector<f64> state;
    f64 base_time;    // time of the base point of the steps (time can be snapped to a
                      // target within the time tolerance)
    f64 step;         // the step the error control asks for; a step shortened to land
                      // on a target does not reduce it
    bool new_state;   // the state is new (construction, set_state, event): check the stop condition
    bool needs_start; // what the base point needs must be (re)computed
    // what the integration cost: accepted and rejected steps, evaluations of the derivative
    // function, accepted Rosenbrock steps and, with automatic, the switches of method
    s64 accepted_steps, rejected_steps, evaluations;
    s64 rosenbrock_steps, method_switches;
    // automatic: the explicit steps since the last test of stiffness and between tests, the
    // implicit steps since the switch and the short ones among the last (ode_solver.cpp)
    s32 explicit_steps_since_test, explicit_steps_between_tests;
    s32 implicit_steps, short_implicit_steps;
    // the rates at the base point (f), the stages, the trial state and its error estimate
    std::vector<f64> rates, stage, trial, error;
    std::vector<std::vector<f64>> k; // the stages k_1 ... k_7
    // rosenbrock: the coupled states (indices), the Jacobian J (one row per state, one column
    // per coupled state), df/dt, and the factorised matrix I / (gamma h) - J of the coupled
    // states for the step size h_factorised
    std::vector<u64> coupled;
    std::vector<u8> is_coupled; // 1 for a coupled state
    std::vector<f64> jacobian, time_rate;
    LuFactors implicit_matrix;
    f64 h_factorised;
    f64 h_time_rate; // the step size df/dt was computed for
    // the temporary arrays of a step (the matrix and the stages of Rosenbrock, the power
    // iteration, the state inside a step at an event), sized once: no step allocates
    Arena scratch;
};

static OdeIntegrator make_ode_integrator(DerivativeFunction *derivatives, StopFunction *stop_condition, void *data,
                                         const std::vector<f64> *initial_state, f64 start_time,
                                         const SolverOptions *options);
// Integrates to target_time (steps never cross it). Returns event, with time and state at
// the event, if the stop condition becomes negative first, or is negative at the start
// (after make_ode_integrator() or set_state()). A trial step in which the derivative
// function fails (for example at an unphysical intermediate state of a too long step) is
// rejected and retried shorter.
static IntegrationOutcome advance_to(OdeIntegrator *integrator, f64 target_time);
// Replaces the state at the current time (for example after an event); the integration
// continues from it with the same step size.
static void set_state(OdeIntegrator *integrator, const std::vector<f64> *state);
// Starts the step-size control again from the initial step (when the dynamics change, for
// example when the derivative function changes).
static void restart_step(OdeIntegrator *integrator);

#endif
