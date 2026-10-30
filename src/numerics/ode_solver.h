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
//   OdeIntegrator integrator = make_ode_integrator(derivatives, stop_condition, state, start_time, options);
//   for (double t : targets) {
//     while (advance_to(integrator, t) == IntegrationOutcome::event) {
//       ... handle the event, e.g. set_state(integrator, changed_state) ...
//     }
//     ... output at t: integrator.state ...
//   }

#ifndef ECTOPHYS_NUMERICS_ODE_SOLVER_H
#define ECTOPHYS_NUMERICS_ODE_SOLVER_H

#include <functional>
#include <vector>

#include "linear_algebra.h"

namespace ectophys
{

enum class IntegrationMethod
{
    dormand_prince,
    rosenbrock,
    automatic
};

struct SolverOptions
{
    IntegrationMethod method = IntegrationMethod::dormand_prince;
    std::vector<double> relative_tolerance; // one per state
    std::vector<double> absolute_tolerance; // one per state
    double initial_step = 1.0;              // s
    double maximum_step = 600.0;            // s
    double minimum_step = 1.0e-6;           // s
    double time_tolerance = 0.0;            // times closer than this are the same, s
    long maximum_steps = 100000000;
    // rosenbrock: the states the rates depend on, whose columns of the Jacobian are computed;
    // the others are totals that only accumulate (for example the water lost so far), whose
    // columns are zero. Empty: every state.
    std::vector<size_t> coupled_states;
};

using DerivativeFunction =
    std::function<void(double time, const std::vector<double> *state, std::vector<double> *rates)>;
// The event happens where this function first becomes negative.
using StopFunction = std::function<double(const std::vector<double> *state)>;

enum class IntegrationOutcome
{
    reached_target,
    event
};

// An integration in progress: what is integrated, where it is, the step-size control and
// what the steps reuse. Read anything; change it through the functions below.
struct OdeIntegrator
{
    DerivativeFunction derivatives;
    StopFunction stop_condition;
    SolverOptions options;
    IntegrationMethod method = IntegrationMethod::dormand_prince; // of the next step: dormand_prince or rosenbrock
    double time = 0.0;
    std::vector<double> state;
    double base_time = 0.0;  // time of the base point of the steps (time can be snapped to a
                             // target within the time tolerance)
    double step = 0.0;       // the step the error control asks for; a step shortened to land
                             // on a target does not reduce it
    bool new_state = true;   // the state is new (construction, set_state, event): check the stop condition
    bool needs_start = true; // what the base point needs must be (re)computed
    // what the integration cost: accepted and rejected steps, evaluations of the derivative
    // function, accepted Rosenbrock steps and, with automatic, the switches of method
    long accepted_steps = 0, rejected_steps = 0, evaluations = 0;
    long rosenbrock_steps = 0, method_switches = 0;
    // automatic: the explicit steps since the last test of stiffness and between tests, the
    // implicit steps since the switch and the short ones among the last (ode_solver.cpp)
    int explicit_steps_since_test = 0, explicit_steps_between_tests = 15;
    int implicit_steps = 0, short_implicit_steps = 0;
    // the rates at the base point (f), the stages, the trial state and its error estimate
    std::vector<double> rates, stage, trial, error;
    std::vector<std::vector<double>> k; // the stages k_1 ... k_7
    // rosenbrock: the coupled states (indices), the Jacobian J (one row per state, one column
    // per coupled state), df/dt, and the factorised matrix I / (gamma h) - J of the coupled
    // states for the step size h_factorised
    std::vector<size_t> coupled;
    std::vector<char> is_coupled;
    std::vector<double> jacobian, time_rate;
    LuFactors implicit_matrix;
    double h_factorised = 0.0;
    double h_time_rate = 0.0; // the step size df/dt was computed for
};

OdeIntegrator make_ode_integrator(DerivativeFunction derivatives, StopFunction stop_condition,
                                  std::vector<double> initial_state, double start_time, SolverOptions options);
// Integrates to target_time (steps never cross it). Returns event, with time and state at
// the event, if the stop condition becomes negative first, or is negative at the start
// (after make_ode_integrator() or set_state()). A trial step in which the derivative
// function throws (for example at an unphysical intermediate state of a too long step) is
// rejected and retried shorter.
IntegrationOutcome advance_to(OdeIntegrator *integrator, double target_time);
// Replaces the state at the current time (for example after an event); the integration
// continues from it with the same step size.
void set_state(OdeIntegrator *integrator, const std::vector<double> *state);
// Starts the step-size control again from the initial step (when the dynamics change, for
// example when the derivative function changes).
void restart_step(OdeIntegrator *integrator);

} // namespace ectophys

#endif
