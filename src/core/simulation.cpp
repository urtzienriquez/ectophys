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
#include "frog_model.h"
#include "options.h"

namespace frog {

namespace {

const double missing_value = std::numeric_limits<double>::quiet_NaN();

std::string format_number(double value) {
  std::ostringstream out;
  out.precision(10);
  out << value;
  return out.str();
}

// The output columns, in order: each line gives the name of a column and its value, so
// that names and values cannot get out of step. `column` is called once per column.
// Where the animal is and whether it is active, for the outputs of runs with behaviour.
struct BehaviourOutput {
  const Place* place;
  double retreat_depth_cm;  // of the soil node, in a retreat
  bool active;
};

template <class Column>
void flux_columns(double time_s, double standard_mass_g, const Fluxes& f, const Conditions& c,
                  const std::vector<double>* state, double rehydration_events,
                  double cumulative_rehydration_g, const BehaviourOutput* behaviour, Column column) {
  const double g_per_min = 1000.0 * seconds_per_minute;  // kg/s -> g/min
  const AbsorbedRadiation& q = f.surface.radiation;
  auto cumulative = [&](int index) { return state ? (*state)[index] * 1000.0 : missing_value; };
  column("time_s", time_s);
  column("standard_mass_g", standard_mass_g);
  column("core_temperature_C", f.core_temperature_C);
  column("surface_temperature_C", f.surface_temperature_C);
  column("body_mass_g", f.body_mass_g);
  column("hydration_level", f.hydration_level);
  column("water_potential_J_kg", f.water_potential_J_kg);
  column("skin_relative_humidity_percent", f.surface.skin_relative_humidity);
  column("absorbed_radiation_W", q.total);
  column("direct_solar_W", q.direct_solar);
  column("scattered_solar_W", q.scattered_solar);
  column("reflected_solar_W", q.reflected_solar);
  column("sky_thermal_W", q.thermal_from_sky);
  column("ground_thermal_W", q.thermal_from_ground);
  column("emitted_radiation_W", f.surface.emitted);
  column("convection_W", f.surface.convected);
  column("evaporative_heat_W", f.surface.evaporative_heat);
  column("core_to_surface_W", f.core_to_surface);
  column("substrate_to_core_W", f.substrate_to_core);
  column("metabolic_heat_W", f.metabolic_heat);
  column("respiratory_heat_W", f.respiratory_heat);
  column("evaporation_g_min", f.evaporation * g_per_min);
  column("ocular_evaporation_g_min", f.ocular_water * g_per_min);
  column("respiratory_water_g_min", f.respiratory_water * g_per_min);
  column("soil_uptake_g_min", f.soil_uptake * g_per_min);
  column("soil_uptake_equilibrium_g_min", f.soil_uptake_equilibrium * g_per_min);
  column("soil_conductivity_kg_s_m3", f.soil_conductivity);
  column("soil_diffusivity_m2_s", f.soil_diffusivity);
  column("urination_g_min", f.urination * g_per_min);
  column("storage_g_min", f.storage * g_per_min);
  column("cumulative_evaporation_g", cumulative(cumulative_evaporation_state));
  column("cumulative_ocular_evaporation_g", cumulative(cumulative_ocular_state));
  column("cumulative_respiratory_water_g", cumulative(cumulative_respiratory_state));
  column("cumulative_soil_uptake_g", cumulative(cumulative_soil_uptake_state));
  column("cumulative_urination_g", cumulative(cumulative_urination_state));
  column("rehydration_events", rehydration_events);
  column("cumulative_rehydration_g", cumulative_rehydration_g);
  column("heat_transfer_coefficient_W_m2_K", f.surface.convection.heat_transfer_coefficient);
  column("mass_transfer_coefficient_m_s", f.surface.convection.mass_transfer_coefficient);
  column("reynolds_number", f.surface.convection.reynolds_number);
  column("time_constant_min", f.time_constant_s / seconds_per_minute);
  column("air_temperature_C", c.air_temperature_C);
  column("relative_humidity_percent", c.relative_humidity_percent);
  column("wind_speed_m_s", c.wind_speed_m_s);
  column("substrate_temperature_C", c.substrate_temperature_C);
  if (!behaviour) return;
  const Place& place = *behaviour->place;
  const bool retreat = place.microhabitat.kind == MicrohabitatKind::retreat;
  column("shade_percent", retreat ? missing_value : place.shade_percent);
  column("retreat_depth_cm", retreat ? behaviour->retreat_depth_cm : missing_value);
  column("retreat_under_shade", retreat ? (place.microhabitat.shaded_ground ? 1.0 : 0.0) : missing_value);
  // as NicheMapR's POSTURE: 1 normal to the sun, 2 parallel, 0 in between
  const SunPosture orientation = place.posture.orientation;
  column("sun_orientation", orientation == SunPosture::normal_to_sun ? 1.0 : orientation == SunPosture::parallel_to_sun ? 2.0 : 0.0);
  column("water_conserving_posture", place.posture.water_conserving ? 1.0 : 0.0);
  column("active", behaviour->active ? 1.0 : 0.0);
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
                             double cumulative_rehydration_g = missing_value,
                             const BehaviourOutput* behaviour = nullptr) {
  std::vector<double> values;
  values.reserve(64);
  flux_columns(time_s, standard_mass_g, f, c, state, rehydration_events, cumulative_rehydration_g,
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
  const FrogModel model(p, p.standard_mass_g);
  std::unique_ptr<Behaviour> behaviour;
  if (environment.places) behaviour.reset(new Behaviour(p, model, *environment.places));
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
  if (!behaviour) place.posture = model.default_posture();
  double contact_start = start;  // with behaviour: when the animal came onto its soil
  auto conditions_at = [&](double t) {
    return behaviour ? environment.places->at(place.microhabitat, place.shade_percent, t)
                     : environment.table->at(t);
  };
  auto contact_time = [&](const Conditions& c, double t) {
    return behaviour ? t - contact_start : t - row_or_default(c.soil_contact_start_s, start);
  };
  std::vector<double> state(number_of_states, 0.0);
  const Conditions first = conditions_at(start);
  state[core_temperature_state] =
      p.initial_core_temperature_C <= -998.0 ? first.air_temperature_C : p.initial_core_temperature_C;
  state[body_mass_state] = p.initial_hydration_level * model.standard_mass_kg();

  SolverOptions options;
  options.relative_tolerance = p.relative_tolerance;
  options.maximum_step = p.maximum_step_s;
  options.absolute_tolerance.assign(number_of_states, model.standard_mass_kg() * 1e-9);
  options.absolute_tolerance[core_temperature_state] = p.temperature_tolerance_C;

  out.columns = flux_column_names(behaviour != nullptr);
  // each solve of the surface balance starts from the T_s of the previous evaluation
  double surface_temperature_C = std::numeric_limits<double>::quiet_NaN();
  DerivativeFunction rhs = [&](double t, const std::vector<double>& y, std::vector<double>& dydt) {
    const Conditions c = conditions_at(t);
    model.derivatives(c, contact_time(c, t), y, place.posture, dydt, surface_temperature_C);
  };
  StopFunction lethal_dehydration = [&](const std::vector<double>& y) {
    return y[body_mass_state] / model.standard_mass_kg() - p.lethal_hydration_level;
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
    const Fluxes f = model.fluxes(c, contact_time(c, t), y[core_temperature_state], y[body_mass_state],
                                  place.posture);
    if (!behaviour) {
      out.rows.push_back(flux_row(t, p.standard_mass_g, f, c, &y, events, rehydration_water_kg * 1000.0));
      return;
    }
    const BehaviourOutput where{&place, environment.places->climate().depths_cm[place.microhabitat.node],
                                behaviour->active(place, y[core_temperature_state], y[body_mass_state])};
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
    rehydration_water_kg += model.standard_mass_kg() - y[body_mass_state];
    y[body_mass_state] = model.standard_mass_kg();
    integrator.set_state(y);
    return true;
  };

  // behaviour: at the start of every hour (knot) the animal chooses where to be
  double hours_at_surface = 0.0, hours_in_retreat = 0.0, hours_active = 0.0;
  long place_changes = 0;
  auto decide = [&](size_t knot) {
    if (!behaviour || knot + 1 >= knots.size()) return;
    const std::vector<double>& y = integrator.state();
    const double t = knots[knot], hours = (knots[knot + 1] - t) / 3600.0;
    const Place next = behaviour->choose(knot, t, knots[knot + 1], y[core_temperature_state],
                                         y[body_mass_state], place, t - contact_start);
    (next.microhabitat.kind == MicrohabitatKind::surface ? hours_at_surface : hours_in_retreat) += hours;
    if (behaviour->active(next, y[core_temperature_state], y[body_mass_state])) hours_active += hours;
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
              {"rehydration_water_g", format_number(rehydration_water_kg * 1000.0)},
              {"rehydration_times_s", times.str()},
              {"accepted_steps", std::to_string(accepted)},
              {"rejected_steps", std::to_string(rejected)}};
  if (behaviour) {
    out.info.push_back({"hours_at_surface", format_number(hours_at_surface)});
    out.info.push_back({"hours_in_retreat", format_number(hours_in_retreat)});
    out.info.push_back({"hours_active", format_number(hours_active)});
    out.info.push_back({"place_changes", std::to_string(place_changes)});
    out.info.push_back({"behaviour_predictions", std::to_string(behaviour->predictions())});
  }
}

void run_steady_state(const Parameters& p, const EnvironmentTable& environment,
                      SimulationResult& out) {
  out.columns = flux_column_names();
  for (size_t i = 0; i < environment.rows(); ++i) {
    const Conditions& c = environment.row(i);
    const double mass = row_or_default(c.standard_mass_g, p.standard_mass_g);
    const double hydration = row_or_default(c.hydration_level, p.initial_hydration_level);
    const FrogModel model(p, mass);
    const double contact_time = std::isnan(c.soil_contact_start_s)
                                    ? std::numeric_limits<double>::infinity()
                                    : c.time_s - c.soil_contact_start_s;
    const Fluxes f = model.steady_state(c, hydration, contact_time, model.default_posture());
    out.rows.push_back(flux_row(c.time_s, mass, f, c, nullptr));
  }
  out.info = {{"mode", "steady_state"}};
}

// Steady state with behaviour (as NicheMapR's ectotherm model with transient = 0): every
// hour the animal chooses its place as in a transient run, given the body temperature of
// the previous hour, and its body temperature is the steady state at that place at the
// start of the hour. The hydration stays at initial_hydration_level and the soil uptake
// is the equilibrium one. Row k is the place chosen at hour k.
void run_steady_state_with_behaviour(const Parameters& p, PlaceConditions& places, SimulationResult& out) {
  const FrogModel model(p, p.standard_mass_g);
  Behaviour behaviour(p, model, places);
  const std::vector<double>& knots = places.times();
  const double body_mass_kg = p.initial_hydration_level * model.standard_mass_kg();
  const double equilibrium = std::numeric_limits<double>::infinity();
  out.columns = flux_column_names(true);
  Place place = behaviour.default_place();
  double core_temperature_C = p.initial_core_temperature_C;
  double contact_start = knots.front();
  double hours_at_surface = 0.0, hours_in_retreat = 0.0, hours_active = 0.0;
  long place_changes = 0;
  for (size_t k = 0; k < knots.size(); ++k) {
    const double t = knots[k];
    const double next = k + 1 < knots.size() ? knots[k + 1] : t + (k > 0 ? t - knots[k - 1] : 3600.0);
    if (core_temperature_C <= -998.0) {
      core_temperature_C = places.at(place.microhabitat, place.shade_percent, t).air_temperature_C;
    }
    try {
      const Place chosen = behaviour.choose(k, t, next, core_temperature_C, body_mass_kg, place, t - contact_start);
      if (!same_place(chosen, place)) {
        if (!same_soil(chosen, place)) contact_start = t;
        if (k > 0) ++place_changes;
        place = chosen;
      }
      const Conditions c = places.at(place.microhabitat, place.shade_percent, t);
      const Fluxes f = model.steady_state(c, p.initial_hydration_level, equilibrium, place.posture);
      core_temperature_C = f.core_temperature_C;
      const bool active = behaviour.active(place, core_temperature_C, body_mass_kg);
      const double hours = (next - t) / 3600.0;
      (place.microhabitat.kind == MicrohabitatKind::surface ? hours_at_surface : hours_in_retreat) += hours;
      if (active) hours_active += hours;
      const BehaviourOutput where{&place, places.climate().depths_cm[place.microhabitat.node], active};
      out.rows.push_back(flux_row(t, p.standard_mass_g, f, c, nullptr, missing_value, missing_value, &where));
    } catch (const std::exception& error) {
      throw std::runtime_error(std::string(error.what()) + " (steady state, at t = " + format_number(t) + " s)");
    }
  }
  out.info = {{"mode", "steady_state"},
              {"hours_at_surface", format_number(hours_at_surface)},
              {"hours_in_retreat", format_number(hours_in_retreat)},
              {"hours_active", format_number(hours_active)},
              {"place_changes", std::to_string(place_changes)},
              {"behaviour_predictions", std::to_string(behaviour.predictions())}};
}

void run_core_from_surface(const Parameters& p, const EnvironmentTable& environment,
                           SimulationResult& out) {
  out.columns = {"time_s", "standard_mass_g", "surface_temperature_C", "substrate_temperature_C",
              "core_temperature_C"};
  for (size_t i = 0; i < environment.rows(); ++i) {
    const Conditions& c = environment.row(i);
    if (std::isnan(c.surface_temperature_C)) {
      throw std::runtime_error("core_from_surface mode needs surface_temperature_C in every row");
    }
    const double mass = row_or_default(c.standard_mass_g, p.standard_mass_g);
    const double hydration = row_or_default(c.hydration_level, p.initial_hydration_level);
    const FrogModel model(p, mass);
    out.rows.push_back({c.time_s, mass, c.surface_temperature_C, c.substrate_temperature_C,
             model.core_from_surface(c, c.surface_temperature_C, hydration, model.default_posture())});
  }
  out.info = {{"mode", "core_from_surface"}};
}

void run_geometry(const Parameters& p, const EnvironmentTable* environment,
                  SimulationResult& out) {
  out.columns = {"standard_mass_g", "total_area_cm2", "contact_area_cm2", "exposed_area_cm2",
              "core_area_cm2", "characteristic_length_cm", "silhouette_area_zenith0_cm2",
              "silhouette_area_normal_cm2", "silhouette_area_parallel_cm2", "volume_cm3",
              "core_to_surface_conductance_W_K", "substrate_to_core_conductance_W_K"};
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
             g.silhouette_parallel * cm2, g.volume * 1e6, g.core_to_surface_conductance,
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
  } else if (mode == "core_from_surface") {
    run_core_from_surface(parameters, *environment, result);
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

}  // namespace frog
