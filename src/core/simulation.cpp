#include "simulation.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../behaviour/behaviour.h"
#include "../body/geometry.h"
#include "../numerics/ode_solver.h"
#include "../physics/conduction.h"
#include "../physics/constants.h"
#include "animal.h"
#include "options.h"

namespace ectophys {

namespace {

const double missing_value = std::numeric_limits<double>::quiet_NaN();

std::string format_number(double value) {
  std::ostringstream out;
  out.precision(10);
  out << value;
  return out.str();
}

// Where the animal is and whether it is active, for the outputs of runs with behaviour.
struct BehaviourOutput {
  const Place* place;
  double retreat_depth_cm;  // of the soil node, in a retreat
  bool active;
};

// The output columns, in order: each line gives the name of a column and its value, so
// that names and values cannot get out of step. `column` is called once per column.
template <class Column>
void flux_columns(double time_s, double standard_mass_g, const Fluxes& f, const Conditions& c,
                  const std::vector<double>* state, double rehydration_events,
                  double rehydration_g, const BehaviourOutput* behaviour, Column column) {
  const double g_per_min = 1000.0 * seconds_per_minute;  // kg/s -> g/min
  const AbsorbedRadiation& q = f.skin.radiation;
  // the water exchanged since the start (g), from the cumulative states
  auto total_g = [&](int index) { return state ? (*state)[index] * 1000.0 : missing_value; };
  column("time_s", time_s);
  column("standard_mass_g", standard_mass_g);
  // state
  column("temperature_core_C", f.temperature_core_C);
  column("temperature_skin_C", f.temperature_skin_C);
  column("body_mass_g", f.body_mass_g);
  column("hydration", f.hydration);
  column("water_potential_J_kg", f.water_potential_J_kg);
  column("humidity_skin_percent", f.skin.humidity_skin_percent);
  // heat (W): the skin balance, Eq. 6 (radiation_absorbed + core_to_skin + water_to_skin =
  // longwave_emitted + convection + evaporation), then the core balance, Eq. 7
  column("radiation_absorbed_W", q.total);
  column("solar_direct_W", q.solar_direct);
  column("solar_scattered_W", q.solar_scattered);
  column("solar_reflected_W", q.solar_reflected);
  column("longwave_sky_W", q.longwave_sky);
  column("longwave_ground_W", q.longwave_ground);
  column("longwave_emitted_W", f.skin.longwave_emitted_W);
  column("convection_W", f.skin.convection_W);
  column("evaporation_W", f.skin.evaporation_W);
  column("core_to_skin_W", f.core_to_skin_W);
  column("water_to_skin_W", f.skin.water_to_skin_W);
  column("substrate_to_core_W", f.substrate_to_core_W);
  column("metabolism_W", f.metabolism_W);
  column("respiration_W", f.respiration_W);
  // water (g/min): Eq. 1, storage = uptake - evaporation - eyes - respiration - urination
  column("evaporation_g_min", f.evaporation_kg_s * g_per_min);
  column("eyes_g_min", f.eyes_kg_s * g_per_min);
  column("respiration_g_min", f.respiration_kg_s * g_per_min);
  column("uptake_g_min", f.uptake_kg_s * g_per_min);
  column("uptake_equilibrium_g_min", f.uptake_equilibrium_kg_s * g_per_min);
  column("soil_conductivity_kg_s_m3", f.soil_conductivity_kg_s_m3);
  column("soil_diffusivity_m2_s", f.soil_diffusivity_m2_s);
  column("urination_g_min", f.urination_kg_s * g_per_min);
  column("storage_g_min", f.storage_kg_s * g_per_min);
  // water since the start (g)
  column("evaporation_g", total_g(evaporation_state));
  column("eyes_g", total_g(eyes_state));
  column("respiration_g", total_g(respiration_state));
  column("uptake_g", total_g(uptake_state));
  column("urination_g", total_g(urination_state));
  column("rehydration_events", rehydration_events);
  column("rehydration_g", rehydration_g);
  // transfer
  column("heat_transfer_W_m2_K", f.skin.convection.heat_transfer_coefficient);
  column("mass_transfer_m_s", f.skin.convection.mass_transfer_coefficient);
  column("reynolds", f.skin.convection.reynolds);
  column("time_constant_min", f.time_constant_s / seconds_per_minute);
  // environment
  column("temperature_air_C", c.temperature_air_C);
  column("humidity_air_percent", c.humidity_air_percent);
  column("wind_speed_m_s", c.wind_speed_m_s);
  column("temperature_substrate_C", c.temperature_substrate_C);
  if (!behaviour) return;
  // behaviour: where the animal is
  const Place& place = *behaviour->place;
  const bool retreat = place.microhabitat.kind == MicrohabitatKind::retreat;
  const bool in_water = place.microhabitat.kind == MicrohabitatKind::water;
  column("shade_percent", retreat || in_water ? missing_value : place.shade_percent);
  column("retreat_depth_cm", retreat ? behaviour->retreat_depth_cm : missing_value);
  column("retreat_shaded", retreat ? (place.microhabitat.shaded_ground ? 1.0 : 0.0) : missing_value);
  // 1 normal to the sun, 2 parallel, 0 in between
  const Orientation orientation = place.posture.orientation;
  column("orientation", orientation == Orientation::normal_to_sun ? 1.0 : orientation == Orientation::parallel_to_sun ? 2.0 : 0.0);
  column("water_conserving", place.posture.water_conserving ? 1.0 : 0.0);
  column("active", behaviour->active ? 1.0 : 0.0);
  column("in_water", in_water ? 1.0 : 0.0);
}

std::vector<std::string> flux_column_names(bool with_behaviour = false) {
  std::vector<std::string> names;
  const Place place;
  const BehaviourOutput behaviour{&place, 0.0, false};
  flux_columns(0.0, 0.0, Fluxes{}, Conditions{}, nullptr, 0.0, 0.0, with_behaviour ? &behaviour : nullptr,
               [&](const char* name, double) { names.push_back(name); });
  return names;
}

std::vector<double> flux_row(double time_s, double standard_mass_g, const Fluxes& f,
                             const Conditions& c, const std::vector<double>* state,
                             double rehydration_events = missing_value,
                             double rehydration_g = missing_value,
                             const BehaviourOutput* behaviour = nullptr) {
  std::vector<double> values;
  values.reserve(64);
  flux_columns(time_s, standard_mass_g, f, c, state, rehydration_events, rehydration_g,
               behaviour, [&](const char*, double value) { values.push_back(value); });
  return values;
}

// The times the integration must reach: every output time, and every environment time
// (steps never cross them), with times closer than the time tolerance merged.
struct IntegrationTargets {
  std::vector<double> times;
  std::vector<char> is_output;  // per time
  double time_tolerance;
  bool start_is_output;
};
IntegrationTargets integration_targets(std::vector<double> outputs, const std::vector<double>& breakpoints,
                                       double start_time) {
  IntegrationTargets targets;
  std::sort(outputs.begin(), outputs.end());
  const double end_time = outputs.back();
  const double epsilon = 1.0e-9 * std::max(1.0, std::fabs(end_time));
  targets.time_tolerance = epsilon;
  for (double t : outputs) if (t > start_time + epsilon) targets.times.push_back(t);
  for (double t : breakpoints)
    if (t > start_time + epsilon && t < end_time - epsilon) targets.times.push_back(t);
  std::sort(targets.times.begin(), targets.times.end());
  targets.times.erase(std::unique(targets.times.begin(), targets.times.end(),
                                  [&](double a, double b) { return std::fabs(a - b) < epsilon; }),
                      targets.times.end());
  auto is_output_time = [&](double t) {  // outputs are sorted
    const auto next = std::lower_bound(outputs.begin(), outputs.end(), t - epsilon);
    return next != outputs.end() && std::fabs(*next - t) < epsilon;
  };
  for (double t : targets.times) targets.is_output.push_back(is_output_time(t));
  targets.start_is_output = is_output_time(start_time);
  return targets;
}

// the counter of the hours spent in a kind of microhabitat
double& hours_by_kind(MicrohabitatKind kind, double& surface, double& retreat, double& water) {
  return kind == MicrohabitatKind::surface ? surface : kind == MicrohabitatKind::water ? water : retreat;
}

double row_or_default(double row_value, double default_value) {
  return std::isnan(row_value) ? default_value : row_value;
}

// The environment of a transient run: a table, or the places of a microclimate among
// which behaviour chooses every hour.
struct TransientEnvironment {
  const EnvironmentTable* table = nullptr;
  PlaceConditions* places = nullptr;
};

void run_transient(const Parameters& p, TransientEnvironment environment, SimulationResult& out) {
  const Animal animal(p, p.standard_mass_g);
  std::unique_ptr<Behaviour> behaviour;
  if (environment.places) behaviour.reset(new Behaviour(p, animal, *environment.places));
  const std::vector<double> knots = behaviour ? environment.places->times() : environment.table->times();
  const double start = knots.front(), end = knots.back();
  std::vector<double> output_times;
  if (p.output_interval_s > 0.0) {
    for (double t = start; t < end - 1e-9; t += p.output_interval_s) output_times.push_back(t);
    output_times.push_back(end);
  } else {
    output_times = knots;
  }

  // where the animal is (always the posture of the parameters without behaviour)
  Place place = behaviour ? behaviour->default_place() : Place{};
  if (!behaviour) place.posture = animal.default_posture();
  double contact_start = start;  // with behaviour: when the animal came onto its soil
  auto conditions_at = [&](double t) {
    return behaviour ? environment.places->at(place.microhabitat, place.shade_percent, t)
                     : environment.table->at(t);
  };
  auto contact_time = [&](const Conditions& c, double t) {
    return behaviour ? t - contact_start : t - row_or_default(c.soil_contact_start_s, start);
  };
  // the initial state: T_c(0) = temperature_initial_C (-999: the first air temperature),
  // m(0) = hydration_initial W, and no water exchanged yet
  std::vector<double> state(number_of_states, 0.0);
  const Conditions first = conditions_at(start);
  state[temperature_core_state] =
      p.temperature_initial_C <= -998.0 ? first.temperature_air_C : p.temperature_initial_C;
  state[body_mass_state] = p.hydration_initial * animal.standard_mass_kg();

  SolverOptions options;
  options.relative_tolerance = p.solver_tolerance;
  options.maximum_step = p.solver_step_max_s;
  options.absolute_tolerance.assign(number_of_states, animal.standard_mass_kg() * 1e-9);
  options.absolute_tolerance[temperature_core_state] = p.solver_tolerance_C;

  out.columns = flux_column_names(behaviour != nullptr);
  // each solve of the skin balance (Eq. 6) starts from the T_s of the previous evaluation
  double temperature_skin_C = std::numeric_limits<double>::quiet_NaN();
  DerivativeFunction rhs = [&](double t, const std::vector<double>& y, std::vector<double>& dydt) {
    const Conditions c = conditions_at(t);
    animal.derivatives(c, contact_time(c, t), y, place.posture, dydt, temperature_skin_C);
  };
  // the event of lethal dehydration, where m / W - hydration_lethal crosses zero
  StopFunction lethal_dehydration = [&](const std::vector<double>& y) {
    return y[body_mass_state] / animal.standard_mass_kg() - p.hydration_lethal;
  };
  // "rehydrate": at lethal dehydration the body mass is reset to the standard mass and
  // the run continues; the events and the water added are reported
  const bool rehydrate = p.on_lethal_dehydration == "rehydrate";
  if (!rehydrate && p.on_lethal_dehydration != "stop") {
    throw std::invalid_argument("on_lethal_dehydration must be stop or rehydrate");
  }
  int events = 0;
  double rehydration_water_kg = 0.0;
  std::vector<double> event_times;
  auto record = [&](double t, const std::vector<double>& y) {
    const Conditions c = conditions_at(t);
    const Fluxes f = animal.fluxes(c, contact_time(c, t), y[temperature_core_state], y[body_mass_state],
                                  place.posture);
    if (!behaviour) {
      out.rows.push_back(flux_row(t, p.standard_mass_g, f, c, &y, events, rehydration_water_kg * 1000.0));
      return;
    }
    const BehaviourOutput where{&place, environment.places->climate().depths_cm[place.microhabitat.node],
                                behaviour->active(place, y[temperature_core_state], y[body_mass_state])};
    out.rows.push_back(flux_row(t, p.standard_mass_g, f, c, &y, events, rehydration_water_kg * 1000.0, &where));
  };

  const IntegrationTargets targets = integration_targets(output_times, knots, start);
  options.time_tolerance = targets.time_tolerance;
  DormandPrince integrator(rhs, lethal_dehydration, state, start, options);
  bool stopped = false;
  double stop_time = 0.0;
  // At lethal dehydration: rehydrate and continue (returns true), or stop the run with a
  // last output at the event.
  auto continue_after_event = [&] {
    const double t = integrator.time();
    if (!rehydrate) {
      record(t, integrator.state());
      stopped = true;
      stop_time = t;
      return false;
    }
    std::vector<double> y = integrator.state();
    ++events;
    event_times.push_back(t);
    rehydration_water_kg += animal.standard_mass_kg() - y[body_mass_state];
    y[body_mass_state] = animal.standard_mass_kg();
    integrator.set_state(y);
    return true;
  };

  // behaviour: at the start of every hour (knot) the animal chooses where to be
  double hours_surface = 0.0, hours_retreat = 0.0, hours_water = 0.0, hours_active = 0.0;
  long place_changes = 0;
  auto decide = [&](size_t knot) {
    if (!behaviour || knot + 1 >= knots.size()) return;
    const std::vector<double>& y = integrator.state();
    const double t = knots[knot], hours = (knots[knot + 1] - t) / 3600.0;
    const Place next = behaviour->choose(knot, t, knots[knot + 1], y[temperature_core_state],
                                         y[body_mass_state], place, t - contact_start);
    hours_by_kind(next.microhabitat.kind, hours_surface, hours_retreat, hours_water) += hours;
    if (behaviour->active(next, y[temperature_core_state], y[body_mass_state])) hours_active += hours;
    if (same_place(next, place)) return;
    if (!same_soil(next, place)) contact_start = t;
    place = next;
    ++place_changes;
    integrator.set_state(y);  // the derivatives change with the place,
    integrator.restart_step();  // and so may the time scale
  };
  // the knot of each target time (or none)
  auto knot_of = [&](double t) -> long {
    const auto next = std::lower_bound(knots.begin(), knots.end(), t - targets.time_tolerance);
    if (next == knots.end() || std::fabs(*next - t) >= targets.time_tolerance) return -1;
    return next - knots.begin();
  };

  // the animal can start below the lethal hydration
  bool running = true;
  try {
    while (running && integrator.advance_to(start) == DormandPrince::Outcome::event) {
      running = continue_after_event();
    }
    if (running && targets.start_is_output) record(start, integrator.state());
    if (running) decide(0);
    for (size_t i = 0; running && i < targets.times.size(); ++i) {
      const double target = targets.times[i];
      while (running && integrator.advance_to(target) == DormandPrince::Outcome::event) {
        running = continue_after_event();
      }
      if (running && targets.is_output[i]) record(target, integrator.state());
      if (running && behaviour) {
        const long knot = knot_of(target);
        if (knot >= 0) decide(static_cast<size_t>(knot));
      }
    }
  } catch (const std::exception& error) {
    throw std::runtime_error(std::string(error.what()) + " (transient run, at t = " +
                             format_number(integrator.time()) + " s)");
  }
  const long accepted = integrator.accepted_steps(), rejected = integrator.rejected_steps();

  std::ostringstream times;
  for (size_t i = 0; i < event_times.size(); ++i) times << (i ? ";" : "") << event_times[i];
  out.stopped_early = stopped;
  out.stop_time_s = stopped ? stop_time : 0.0;
  out.stop_reason = stopped ? "lethal dehydration" : "none";
  out.info = {{"mode", "transient"},
              {"stopped_early", stopped ? "true" : "false"},
              {"stop_time_s", stopped ? format_number(stop_time) : "NA"},
              {"stop_reason", out.stop_reason},
              {"rehydration_events", std::to_string(events)},
              {"rehydration_g", format_number(rehydration_water_kg * 1000.0)},
              {"rehydration_times_s", times.str()},
              {"steps_accepted", std::to_string(accepted)},
              {"steps_rejected", std::to_string(rejected)}};
  if (behaviour) {
    out.info.push_back({"hours_surface", format_number(hours_surface)});
    out.info.push_back({"hours_retreat", format_number(hours_retreat)});
    out.info.push_back({"hours_water", format_number(hours_water)});
    out.info.push_back({"hours_active", format_number(hours_active)});
    out.info.push_back({"place_changes", std::to_string(place_changes)});
    out.info.push_back({"predictions", std::to_string(behaviour->predictions())});
  }
}

void run_steady_state(const Parameters& p, const EnvironmentTable& environment,
                      SimulationResult& out) {
  out.columns = flux_column_names();
  for (size_t i = 0; i < environment.rows(); ++i) {
    const Conditions& c = environment.row(i);
    const double mass = row_or_default(c.standard_mass_g, p.standard_mass_g);
    const double hydration = row_or_default(c.hydration, p.hydration_initial);
    const Animal animal(p, mass);
    const double contact_time = std::isnan(c.soil_contact_start_s)
                                    ? std::numeric_limits<double>::infinity()
                                    : c.time_s - c.soil_contact_start_s;
    const Fluxes f = animal.steady_state(c, hydration, contact_time, animal.default_posture());
    out.rows.push_back(flux_row(c.time_s, mass, f, c, nullptr));
  }
  out.info = {{"mode", "steady_state"}};
}

// Steady state with behaviour: every
// hour the animal chooses its place as in a transient run, given the body temperature of
// the previous hour, and its body temperature is the steady state at that place at the
// start of the hour. The hydration stays at hydration_initial and the soil uptake
// is the equilibrium one. Row k is the place chosen at hour k.
void run_steady_state_with_behaviour(const Parameters& p, PlaceConditions& places, SimulationResult& out) {
  const Animal animal(p, p.standard_mass_g);
  Behaviour behaviour(p, animal, places);
  const std::vector<double>& knots = places.times();
  const double body_mass_kg = p.hydration_initial * animal.standard_mass_kg();
  const double equilibrium = std::numeric_limits<double>::infinity();
  out.columns = flux_column_names(true);
  Place place = behaviour.default_place();
  double temperature_core_C = p.temperature_initial_C;
  double contact_start = knots.front();
  double hours_surface = 0.0, hours_retreat = 0.0, hours_water = 0.0, hours_active = 0.0;
  long place_changes = 0;
  for (size_t k = 0; k < knots.size(); ++k) {
    const double t = knots[k];
    const double next = k + 1 < knots.size() ? knots[k + 1] : t + (k > 0 ? t - knots[k - 1] : 3600.0);
    if (temperature_core_C <= -998.0) {
      temperature_core_C = places.at(place.microhabitat, place.shade_percent, t).temperature_air_C;
    }
    try {
      const Place chosen = behaviour.choose(k, t, next, temperature_core_C, body_mass_kg, place, t - contact_start);
      if (!same_place(chosen, place)) {
        if (!same_soil(chosen, place)) contact_start = t;
        if (k > 0) ++place_changes;
        place = chosen;
      }
      const Conditions c = places.at(place.microhabitat, place.shade_percent, t);
      const Fluxes f = animal.steady_state(c, p.hydration_initial, equilibrium, place.posture);
      temperature_core_C = f.temperature_core_C;
      const bool active = behaviour.active(place, temperature_core_C, body_mass_kg);
      const double hours = (next - t) / 3600.0;
      hours_by_kind(place.microhabitat.kind, hours_surface, hours_retreat, hours_water) += hours;
      if (active) hours_active += hours;
      const BehaviourOutput where{&place, places.climate().depths_cm[place.microhabitat.node], active};
      out.rows.push_back(flux_row(t, p.standard_mass_g, f, c, nullptr, missing_value, missing_value, &where));
    } catch (const std::exception& error) {
      throw std::runtime_error(std::string(error.what()) + " (steady state, at t = " + format_number(t) + " s)");
    }
  }
  out.info = {{"mode", "steady_state"},
              {"hours_surface", format_number(hours_surface)},
              {"hours_retreat", format_number(hours_retreat)},
              {"hours_water", format_number(hours_water)},
              {"hours_active", format_number(hours_active)},
              {"place_changes", std::to_string(place_changes)},
              {"predictions", std::to_string(behaviour.predictions())}};
}

void run_core_from_skin(const Parameters& p, const EnvironmentTable& environment,
                           SimulationResult& out) {
  out.columns = {"time_s", "standard_mass_g", "temperature_skin_C", "temperature_substrate_C",
              "temperature_core_C"};
  for (size_t i = 0; i < environment.rows(); ++i) {
    const Conditions& c = environment.row(i);
    if (std::isnan(c.temperature_skin_C)) {
      throw std::runtime_error("core_from_skin mode needs temperature_skin_C in every row");
    }
    const double mass = row_or_default(c.standard_mass_g, p.standard_mass_g);
    const double hydration = row_or_default(c.hydration, p.hydration_initial);
    const Animal animal(p, mass);
    out.rows.push_back({c.time_s, mass, c.temperature_skin_C, c.temperature_substrate_C,
             animal.core_from_skin(c, c.temperature_skin_C, hydration, animal.default_posture())});
  }
  out.info = {{"mode", "core_from_skin"}};
}

void run_geometry(const Parameters& p, const EnvironmentTable* environment,
                  SimulationResult& out) {
  out.columns = {"standard_mass_g", "area_total_cm2", "area_contact_cm2", "area_exposed_cm2",
              "area_core_cm2", "convection_length_cm", "silhouette_zenith0_cm2",
              "silhouette_normal_cm2", "silhouette_parallel_cm2", "volume_cm3",
              "core_to_skin_W_K", "substrate_to_core_W_K"};
  std::vector<double> masses;
  if (environment) {
    for (size_t i = 0; i < environment->rows(); ++i) {
      masses.push_back(row_or_default(environment->row(i).standard_mass_g, p.standard_mass_g));
    }
  } else {
    masses.push_back(p.standard_mass_g);
  }
  const double cm2 = 1.0 / square_metres_per_square_centimetre;
  for (double mass : masses) {
    const ModelOptions o = resolve_options(p);
    const BodyGeometry g = compute_body_geometry(p, o, mass);
    out.rows.push_back({mass, g.total_area * cm2, g.contact_area * cm2, g.exposed_area * cm2,
             g.core_area * cm2, g.characteristic_length / metres_per_centimetre,
             silhouette_area(p, o, g, 0.0) * cm2, g.silhouette_normal * cm2,
             g.silhouette_parallel * cm2, g.volume * 1e6, g.core_to_skin_conductance,
             substrate_to_core_conductance(p, o, g, p.substrate_conductivity_W_m_K)});
  }
  out.info = {{"mode", "geometry"}};
}

}  // namespace

SimulationResult run_simulation(const Parameters& parameters, const EnvironmentTable* environment) {
  SimulationResult result;
  const std::string& mode = parameters.mode;
  if (mode == "geometry") {
    run_geometry(parameters, environment, result);
    return result;
  }
  if (environment == nullptr) throw std::invalid_argument("mode " + mode + " needs an environment");
  if (mode == "transient") {
    TransientEnvironment from_table;
    from_table.table = environment;
    run_transient(parameters, from_table, result);
  } else if (mode == "steady_state") {
    run_steady_state(parameters, *environment, result);
  } else if (mode == "core_from_skin") {
    run_core_from_skin(parameters, *environment, result);
  } else {
    throw std::invalid_argument("unknown mode: " + mode);
  }
  return result;
}

SimulationResult run_simulation(const Parameters& parameters, const Microclimate& microclimate) {
  if (parameters.mode != "transient" && parameters.mode != "steady_state") {
    throw std::invalid_argument("a run from a microclimate (with behaviour) must be in transient or steady_state mode");
  }
  SimulationResult result;
  PlaceConditions places(microclimate);
  if (parameters.mode == "steady_state") {
    run_steady_state_with_behaviour(parameters, places, result);
    return result;
  }
  TransientEnvironment from_places;
  from_places.places = &places;
  run_transient(parameters, from_places, result);
  return result;
}

}  // namespace ectophys
