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
#include "../deb/energy_budget.h"
#include "../numerics/ode_solver.h"
#include "../physics/conduction.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"
#include "animal.h"
#include "life_cycle.h"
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

// The energy budget, for the outputs of runs with the DEB model: the state at the time of
// a row, and what happened over the interval that ended there (totals over `seconds` of
// real time, 0 at the start), including whether the animal foraged.
struct DebOutput {
  const EnergyBudget* budget;
  const DebState* state;
  const DebStep* step;
  double seconds;
  bool foraging;
};

// The columns of the energy budget (DebOutput): state, wet masses, and the mean powers
// and mass fluxes of the interval that ended at the row.
template <class Column>
void deb_columns(const DebOutput& d, Column column) {
  const EnergyBudget& budget = *d.budget;
  const DebState& s = *d.state;
  const DebStep& x = *d.step;
  const Parameters& p = budget.parameters();
  const MassBalance& m = budget.mass_balance();
  const DebMasses w = budget.masses(s);
  const double volume = s.length_cm * s.length_cm * s.length_cm;
  const double per_s = d.seconds > 0.0 ? 1.0 / d.seconds : missing_value;  // totals -> rates
  const double per_min = per_s * seconds_per_minute;
  const double millilitres_per_mol = 22414.0;  // ideal gas at 0 C and 101.325 kPa
  column("stage", budget.stage(s));
  column("structure_cm3", volume);
  column("length_mm", s.length_cm / p.deb_del_M * 10.0);  // physical length L / delta_M
  column("reserve_J", s.reserve_J);
  column("reserve_scaled", volume > 0.0 ? s.reserve_J / (budget.reserve_density_max_J_cm3() * volume) : missing_value);
  column("maturity_J", s.maturity_J);
  column("reproduction_J", s.reproduction_J);
  column("stomach_J", s.stomach_J);
  column("eggs", s.eggs);
  column("clutches", s.clutches);
  if (budget.continuous_reproduction()) column("reproduction_released_J", s.reproduction_released_J);
  column("mass_structure_g", w.structure_g);
  column("mass_reserve_g", w.reserve_g);
  column("mass_reproduction_g", w.reproduction_g);
  column("mass_stomach_g", w.stomach_g);
  column("hazard_per_d", s.hazard_per_d);
  column("survival", s.survival);
  column("foraging", d.foraging ? 1.0 : 0.0);
  // the powers (W) and mass fluxes (per minute) of the last interval
  column("assimilation_W", x.assimilation_J * per_s);
  column("mobilisation_W", x.mobilisation_J * per_s);
  column("somatic_maintenance_W", x.somatic_maintenance_J * per_s);
  column("maturity_maintenance_W", x.maturity_maintenance_J * per_s);
  column("growth_W", x.growth_J * per_s);
  column("allocation_W", x.allocation_J * per_s);
  column("oxygen_ml_min", -x.mass.oxygen_mol * millilitres_per_mol * per_min);
  column("carbon_dioxide_ml_min", x.mass.carbon_dioxide_mol * millilitres_per_mol * per_min);
  column("water_metabolic_g_min", x.mass.water_mol * 18.01528 * per_min);
  column("food_eaten_g_min", x.food_eaten_J / p.deb_mu_X * m.molar_mass_food / p.deb_d_X * per_min);
  column("food_processed_dry_g_min", -x.mass.food_mol * m.molar_mass_food * per_min);  // dry food assimilated
  column("faeces_dry_g_min", x.mass.faeces_mol * m.molar_mass_faeces * per_min);
  column("nitrogen_waste_g_min", x.mass.nitrogen_waste_mol * m.molar_mass_nitrogen_waste * per_min);
}

// Drinking (physiology/drinking.h), for the outputs: the water drunk since the start (g;
// NaN at steady state, where the hydration is fixed).
struct DrinkingOutput {
  double total_g;
};

// Where the animal is in its life cycle: its stage (1 embryo, 2 larva, 3 juvenile, 4 adult;
// with the energy budget) and its period (0 none, 1 the first, ...; with periods).
struct LifeOutput {
  bool stages, periods;  // which columns there are
  double stage, period;
};

// The output columns, in order: each line gives the name of a column and its value, so
// that names and values cannot get out of step. `column` is called once per column.
// The columns of the other nodes of the body (Tracy 1982), when any stage has them: the
// shell, blood flow to the shell or skin, and the limbs.
struct NodeColumns {
  bool shell = false, blood = false, limbs = false;
};
void add_node_columns(const Parameters& s, NodeColumns& n) {
  n.shell = n.shell || s.thermal_layers == "core_shell";
  n.blood = n.blood || s.blood_flow_heating_g_kg_s > 0.0 || s.blood_flow_cooling_g_kg_s > 0.0;
  n.limbs = n.limbs || s.appendages == "limbs";
}
NodeColumns node_columns(const LifeCycle& cycle) {
  NodeColumns n;
  for (size_t i = 0; i < cycle.sets(); ++i) add_node_columns(cycle.set(i), n);
  return n;
}

template <class Column>
void flux_columns(double time_s, double standard_mass_g, const Fluxes& f, const Conditions& c,
                  const std::vector<double>* state, double rehydration_events,
                  double rehydration_g, const BehaviourOutput* behaviour, const DebOutput* deb,
                  const LifeOutput* life, const DrinkingOutput* drinking, const NodeColumns* nodes, Column column) {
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
  if (nodes && nodes->shell) {
    // the shell: T_sh, the heat from the core (tissue and blood) and the blood's part
    column("temperature_shell_C", f.temperature_shell_C);
    column("core_to_shell_W", f.core_to_shell_W);
  }
  if (nodes && (nodes->shell || nodes->blood)) column(nodes->shell ? "blood_to_shell_W" : "blood_to_skin_W", f.blood_to_shell_W);
  if (nodes && nodes->limbs) {
    // the limbs: T_l, the heat from the core (tissue and blood), the blood's part, and the
    // terms of the energy balance of their surface
    column("temperature_limbs_C", f.temperature_limbs_C);
    column("core_to_limbs_W", f.core_to_limbs_W);
    column("blood_to_limbs_W", f.blood_to_limbs_W);
    column("limbs_radiation_absorbed_W", f.limbs.radiation_absorbed_W);
    column("limbs_longwave_emitted_W", f.limbs.longwave_emitted_W);
    column("limbs_convection_W", f.limbs.convection_W);
    column("limbs_evaporation_W", f.limbs.evaporation_W);
    column("limbs_water_to_skin_W", f.limbs.water_to_skin_W);
    column("limbs_evaporation_g_min", f.limbs.evaporation_kg_s * 1000.0 * seconds_per_minute);
  }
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
  if (drinking) {
    // the water to drink where the animal is (0-1), the rate it drinks and what it drank
    column("drinking_water_available", c.drinking_water_available);
    column("drinking_g_min", f.drinking_kg_s * g_per_min);
    column("drinking_g", drinking->total_g);
  }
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
  if (deb) {
    column("temperature_correction", f.temperature_correction);
    column("food_water_g_min", f.food_water_kg_s * g_per_min);
    deb_columns(*deb, column);
  }
  if (life && life->stages) column("life_stage", life->stage);
  if (life && life->periods) column("period", life->period);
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
  // the body state, its index in body_states with 0 the usual body (R gives its name)
  column("body_state", static_cast<double>(place.posture.body_state));
  column("active", behaviour->active ? 1.0 : 0.0);
  column("in_water", in_water ? 1.0 : 0.0);
  column("water_depth_fraction", in_water ? place.water_depth_fraction : missing_value);
  column("temperature_water_C", in_water ? c.temperature_water_C : missing_value);
}

std::vector<std::string> flux_column_names(bool with_behaviour = false, const DebOutput* deb = nullptr,
                                           const LifeOutput* life = nullptr, bool with_drinking = false,
                                           const NodeColumns* nodes = nullptr) {
  std::vector<std::string> names;
  const Place place;
  const BehaviourOutput behaviour{&place, 0.0, false};
  const DrinkingOutput drinking{0.0};
  flux_columns(0.0, 0.0, Fluxes{}, Conditions{}, nullptr, 0.0, 0.0, with_behaviour ? &behaviour : nullptr, deb, life,
               with_drinking ? &drinking : nullptr, nodes, [&](const char* name, double) { names.push_back(name); });
  return names;
}

std::vector<double> flux_row(double time_s, double standard_mass_g, const Fluxes& f,
                             const Conditions& c, const std::vector<double>* state,
                             double rehydration_events = missing_value,
                             double rehydration_g = missing_value,
                             const BehaviourOutput* behaviour = nullptr,
                             const DebOutput* deb = nullptr, const LifeOutput* life = nullptr,
                             const DrinkingOutput* drinking = nullptr, const NodeColumns* nodes = nullptr) {
  std::vector<double> values;
  values.reserve(100);
  flux_columns(time_s, standard_mass_g, f, c, state, rehydration_events, rehydration_g,
               behaviour, deb, life, drinking, nodes, [&](const char*, double value) { values.push_back(value); });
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

// Whether the animal forages: in a kind of place where it can (foraging_places), within
// its voluntary temperatures and above its voluntary minimum hydration, and not satiated.
PlaceKind place_kind(MicrohabitatKind kind) {
  return kind == MicrohabitatKind::surface ? PlaceKind::surface
         : kind == MicrohabitatKind::retreat ? PlaceKind::retreat
                                             : PlaceKind::water;
}

// The food density of the hour where the animal is: that of the place in the conditions
// (hourly), else the environment condition of the kind of place, else deb_X.
double food_density(const Parameters& p, const Conditions& c, MicrohabitatKind kind) {
  if (!std::isnan(c.deb_X)) return c.deb_X;
  const double place = kind == MicrohabitatKind::surface   ? p.deb_X_surface
                       : kind == MicrohabitatKind::retreat ? p.deb_X_retreat
                                                           : p.deb_X_water;
  return place >= 0.0 ? place : p.deb_X;
}

bool forages(const Parameters& p, const ModelOptions& o, MicrohabitatKind kind, double temperature_core_C,
             double hydration, bool satiated) {
  const bool can = has(o.foraging_places, place_kind(kind));
  return can && !satiated && temperature_core_C >= p.temperature_voluntary_min_C &&
         temperature_core_C <= p.temperature_voluntary_max_C && hydration >= p.hydration_voluntary_min;
}

// The metabolism of the energy budget for an animal (Animal::set_energy_budget_metabolism)
// from the rates of the budget at T_ref (per physiological day): heat, oxygen (as the
// metabolic heat it supports, 20.1 J/ml O2 at 22414 ml/mol) and the water (g) of the food
// processed (wet less dry), of metabolism, of faeces and of urine. The water of the food
// becomes body water when the food is processed, as in NicheMapR: until then it is in the
// stomach, whose wet mass is part of the standard mass.
void use_energy_budget_rates(const Parameters& p, const EnergyBudget& budget, const DebStep& rates, Animal& animal) {
  const MassBalance& m = budget.mass_balance();
  const double oxygen_W = -rates.mass.oxygen_mol * 22414.0 * 20.1;
  const double food_dry_g = -rates.mass.food_mol * m.molar_mass_food;
  const double faeces_dry_g = rates.mass.faeces_mol * m.molar_mass_faeces;
  const double urine_dry_g = rates.mass.nitrogen_waste_mol * m.molar_mass_nitrogen_waste;
  const double water_g = food_dry_g * (1.0 / p.deb_d_X - 1.0) + rates.mass.water_mol * 18.01528 -
                         faeces_dry_g * p.deb_faeces_water / (1.0 - p.deb_faeces_water) -
                         urine_dry_g * p.deb_urine_water / (1.0 - p.deb_urine_water);
  // the respiratory quotient of the budget, CO2 produced / O2 consumed (the parameter when
  // no oxygen is consumed)
  const double quotient = rates.mass.oxygen_mol < 0.0 ? rates.mass.carbon_dioxide_mol / -rates.mass.oxygen_mol
                                                      : p.respiratory_quotient;
  animal.set_energy_budget_metabolism(rates.mass.heat_J / seconds_per_day, oxygen_W / seconds_per_day,
                                      water_g * kilograms_per_gram / seconds_per_day, quotient);
}

// Drinking (physiology/drinking.h): whether any stage or period of a life cycle drinks,
// and drinks at a rate (then the water drunk is one more state of the integration).
bool drinks(const LifeCycle& cycle, bool at_rate_only = false) {
  for (size_t i = 0; i < cycle.sets(); ++i) {
    const std::string& how = cycle.set(i).drinking;
    if (at_rate_only ? how == "rate" : how != "none") return true;
  }
  return false;
}

// the vector of a column of the table when every row gives it (else empty)
std::vector<double> table_column(const EnvironmentTable& table, double Conditions::*member, bool every_row = true) {
  std::vector<double> values;
  bool any = false;
  for (size_t i = 0; i < table.rows(); ++i) {
    const double value = table.row(i).*member;
    if (std::isnan(value) && every_row) return {};
    any = any || !std::isnan(value);
    values.push_back(value);
  }
  return any ? values : std::vector<double>{};
}

// The water to drink of every row of a table (its usual place: the surface by the patterns
// of drinking_water, the water 1, a retreat 0), the ground being the substrate.
std::vector<double> table_drinking_water(const Parameters& p, const EnvironmentTable& table) {
  const MicrohabitatKind kind = microhabitat_kind(p.microhabitat);
  if (kind != MicrohabitatKind::surface) return std::vector<double>(table.rows(), kind == MicrohabitatKind::water ? 1.0 : 0.0);
  DrinkingWeather w;
  w.time_s = table.times();
  w.rainfall_mm = table_column(table, &Conditions::rainfall_mm);
  w.dew_mm_h = table_column(table, &Conditions::dew_mm_h);
  w.temperature_ground_C = table_column(table, &Conditions::temperature_substrate_C);
  w.temperature_air_C = table_column(table, &Conditions::temperature_air_C);
  w.humidity_air_percent = table_column(table, &Conditions::humidity_air_percent);
  w.available = table_column(table, &Conditions::drinking_water_available, false);
  return drinking_water_by_hour(p, resolve_options(p), w);
}

// The water to drink at the surface of every hour of a microclimate (the ground: the soil
// surface under minimum shade).
std::vector<double> surface_drinking_water(const Parameters& p, const Microclimate& m) {
  DrinkingWeather w;
  for (size_t i = 0; i < m.hours(); ++i) w.time_s.push_back(static_cast<double>(i) * 3600.0);
  w.rainfall_mm = m.rainfall_mm;
  w.dew_mm_h = m.dew_mm_h;
  if (!m.open_soil.temperature_C.empty()) w.temperature_ground_C = m.open_soil.temperature_C[0];
  w.temperature_air_C = m.open.temperature_air_C;
  w.humidity_air_percent = m.open.humidity_air_percent;
  w.available = m.drinking_water_available;
  return drinking_water_by_hour(p, resolve_options(p), w);
}

// The animals of a life cycle (life_cycle.h), built once: one Animal (and, with a
// microclimate, one Behaviour) per distinct parameter set, and the set of the current hour.
// A life cycle that does not change has one animal.
class LifeAnimals {
 public:
  LifeAnimals(const LifeCycle& cycle, PlaceConditions* places, const EnergyBudget* budget, const DebState& state)
      : cycle_(cycle), changes_(ectophys::changes(cycle)) {
    for (size_t i = 0; i < cycle.sets(); ++i) {
      size_t same = animals_.size();
      for (size_t j = 0; j < i && changes_; ++j) {
        if (first_difference(cycle.set(i), cycle.set(j), [](const std::string&) { return true; }).empty()) {
          same = animal_of_set_[j];
          break;
        }
      }
      if (!changes_ && i > 0) same = 0;
      animal_of_set_.push_back(same);
      if (same < animals_.size()) continue;
      const Parameters& p = cycle.set(i);
      animals_.emplace_back(new Animal(p, budget ? budget->masses(state).total_g : p.standard_mass_g));
      if (budget) animals_.back()->use_energy_budget(budget);
      if (places) behaviours_.emplace_back(new Behaviour(p, *animals_.back(), *places));
      parameters_.push_back(&p);
    }
    select(0, budget, &state);
  }
  bool changes() const { return changes_; }
  Animal* animal() { return animals_[current_].get(); }
  Behaviour* behaviour() { return behaviours_.empty() ? nullptr : behaviours_[current_].get(); }
  const Parameters* parameters() const { return parameters_[current_]; }
  // the outputs of the hour: stage and period
  LifeOutput output(const EnergyBudget* budget, const DebState& state) const {
    const bool stages = budget != nullptr && changes_;
    return LifeOutput{stages, !cycle_.periods.empty(),
                      stages ? static_cast<double>(life_stage(*budget, state)) + 1.0 : missing_value,
                      set_ >= stage_count ? static_cast<double>(set_ - stage_count + 1) : 0.0};
  }
  // the set of an hour; true when the animal changed
  bool select(size_t hour, const EnergyBudget* budget, const DebState* state) {
    set_ = select_set(cycle_, hour, budget, state);
    const size_t next = animal_of_set_[set_];
    if (next == current_) return false;
    current_ = next;
    return true;
  }

 private:
  const LifeCycle& cycle_;
  bool changes_;
  std::vector<size_t> animal_of_set_;  // per parameter set
  std::vector<std::unique_ptr<Animal>> animals_;
  std::vector<std::unique_ptr<Behaviour>> behaviours_;
  std::vector<const Parameters*> parameters_;
  size_t current_ = 0, set_ = 0;
};

// The environment of a transient run: a table, or the places of a microclimate among
// which behaviour chooses every hour.
struct RunEnvironment {
  const EnvironmentTable* table = nullptr;
  PlaceConditions* places = nullptr;
};

void run_transient(const LifeCycle& cycle, RunEnvironment environment, SimulationResult& out) {
  // the settings and the energy budget are those of every stage and period
  const Parameters& p = cycle.stages[0];
  // the energy budget (deb) sets the standard mass, which grows, the metabolism and the stage
  std::unique_ptr<EnergyBudget> budget;
  DebState deb_state;
  if (p.deb) {
    budget.reset(new EnergyBudget(p));
    deb_state = budget->initial_state();
  }
  // the animal of the hour (its stage or period) and its parameters (q)
  LifeAnimals life(cycle, environment.places, budget.get(), deb_state);
  Animal* animal = life.animal();
  Behaviour* behaviour = life.behaviour();
  const Parameters* q = life.parameters();
  long animal_changes = 0;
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
  if (!behaviour) place.posture = animal->default_posture();
  double contact_start = start;  // with behaviour: when the animal came onto its soil
  auto conditions_at = [&](double t) {
    return behaviour ? environment.places->conditions_at(place.microhabitat, position(place), t)
                     : environment.table->at(t);
  };
  auto contact_time = [&](const Conditions& c, double t) {
    return behaviour ? t - contact_start : t - row_or_default(c.soil_contact_start_s, start);
  };
  // the initial state: T_c(0) = temperature_initial_C (-999: the first air temperature),
  // m(0) = hydration_initial W, and no water exchanged yet
  // (with the DEB model one more state: the physiological time since the last update; and
  // drinking at a rate, one more: the water drunk)
  const bool drinking = drinks(cycle), drinking_at_rate = drinks(cycle, true);
  const long drinking_state = drinking_at_rate ? static_cast<long>(number_of_states) + (budget ? 1 : 0) : -1;
  animal->set_drinking_state(drinking_state);
  // the shell and the limbs (when any stage has them): one more state each, their
  // temperatures, starting at the initial core temperature
  const NodeColumns node_layout = node_columns(cycle);
  size_t states = number_of_states + (budget ? 1 : 0) + (drinking_at_rate ? 1 : 0);
  const long shell_state = node_layout.shell ? static_cast<long>(states++) : -1;
  const long limbs_state = node_layout.limbs ? static_cast<long>(states++) : -1;
  animal->set_node_states(shell_state, limbs_state);
  std::vector<double> state(states, 0.0);
  const Conditions first = conditions_at(start);
  state[temperature_core_state] =
      p.temperature_initial_C <= -998.0 ? first.temperature_air_C : p.temperature_initial_C;
  state[body_mass_state] = p.hydration_initial * animal->standard_mass_kg();
  if (shell_state >= 0) state[shell_state] = state[temperature_core_state];
  if (limbs_state >= 0) state[limbs_state] = state[temperature_core_state];

  SolverOptions options;
  options.method = animal->options().solver;
  // the states the rates depend on: the temperatures and the body mass (the others are
  // totals since the start)
  options.coupled_states = {temperature_core_state, body_mass_state};
  if (shell_state >= 0) options.coupled_states.push_back(static_cast<size_t>(shell_state));
  if (limbs_state >= 0) options.coupled_states.push_back(static_cast<size_t>(limbs_state));
  options.maximum_step = p.solver_step_max_s;
  // the temperatures: solver_tolerance (relative) and solver_tolerance_C (absolute), as
  // NicheMapR's transient model; the body mass, the water totals since the start and the
  // physiological time: solver_tolerance_water (relative, and absolute as a fraction of the
  // standard mass: the totals start at 0, where a relative tolerance alone would ask for
  // every digit).
  options.relative_tolerance.assign(states, p.solver_tolerance_water);
  options.absolute_tolerance.assign(states, p.solver_tolerance_water * animal->standard_mass_kg());
  if (budget) options.absolute_tolerance[deb_time_state] = 1.0e-8;  // d
  for (long node : {static_cast<long>(temperature_core_state), shell_state, limbs_state}) {
    if (node < 0) continue;
    options.relative_tolerance[node] = p.solver_tolerance;
    options.absolute_tolerance[node] = p.solver_tolerance_C;
  }

  // the energy budget over the last hour, for the outputs
  DebStep deb_step;
  double deb_seconds = 0.0, deb_time = start;
  bool foraging = false;  // in the hour that ends at the next knot
  double food_f = 1.0;    // and the scaled functional response there (plan_energy_budget)
  double deb_temperature_C = p.temperature_initial_C;  // and the body temperature at its start (kappa(T), romoli)
  const DebOutput deb_output{budget.get(), &deb_state, &deb_step, 0.0, false};
  const LifeOutput life_output = life.output(budget.get(), deb_state);
  const NodeColumns nodes = node_columns(cycle);
  out.columns = flux_column_names(behaviour != nullptr, budget ? &deb_output : nullptr, &life_output, drinking, &nodes);
  // each solve of the skin balance (Eq. 6) starts from the T_s of the previous evaluation
  SkinGuess skin_guess;
  DerivativeFunction rhs = [&](double t, const std::vector<double>& y, std::vector<double>& dydt) {
    const Conditions c = conditions_at(t);
    animal->derivatives(c, contact_time(c, t), y, place.posture, dydt, skin_guess);
  };
  // the event of lethal dehydration, where m / W - hydration_lethal crosses zero
  // and of full hydration: the body cannot hold more water than its standard mass. Drinking
  // and urination switch there, and a long step could carry the body past it, so where
  // 1 - m / W crosses a little below zero the step stops (located as lethal dehydration)
  // and the body is set to full hydration, m = W
  const double overfull = 1.0e-9;
  StopFunction lethal_or_full = [&](const std::vector<double>& y) {
    const double hydration = y[body_mass_state] / animal->standard_mass_kg();
    return std::min(hydration - q->hydration_lethal, 1.0 + overfull - hydration);
  };
  // "rehydrate": at lethal dehydration the body mass is reset to the standard mass and
  // the run continues; the events and the water added are reported
  const bool rehydrate = p.on_lethal_dehydration == "rehydrate";
  if (!rehydrate && p.on_lethal_dehydration != "stop") {
    throw std::invalid_argument("on_lethal_dehydration must be stop or rehydrate");
  }
  int events = 0;
  long full_events = 0;
  double rehydration_water_kg = 0.0;
  std::vector<double> event_times;
  // drinking: thirsty in the coming hour, and the water drunk in refills
  bool thirsty = false;
  long refills = 0;
  double refill_kg = 0.0;
  auto drunk_g = [&](const std::vector<double>& y) {
    return 1000.0 * ((drinking_state >= 0 ? y[drinking_state] : 0.0) + refill_kg);
  };
  auto record = [&](double t, const std::vector<double>& y) {
    const Conditions c = conditions_at(t);
    const Fluxes f = animal->fluxes(c, contact_time(c, t), y[temperature_core_state], y[body_mass_state],
                                  place.posture, true, SkinGuess{}, animal->nodes_in(y));
    const double standard_mass_g = animal->standard_mass_kg() / kilograms_per_gram;
    const DebOutput deb{budget.get(), &deb_state, &deb_step, deb_seconds, foraging};
    const DebOutput* with_deb = budget ? &deb : nullptr;
    const LifeOutput where_in_life = life.output(budget.get(), deb_state);
    const DrinkingOutput drank{drunk_g(y)};
    const DrinkingOutput* with_drinking = drinking ? &drank : nullptr;
    if (!behaviour) {
      out.rows.push_back(flux_row(t, standard_mass_g, f, c, &y, events, rehydration_water_kg * 1000.0, nullptr,
                                  with_deb, &where_in_life, with_drinking, &nodes));
      return;
    }
    const BehaviourOutput where{&place, environment.places->climate().depths_cm[place.microhabitat.node],
                                behaviour->active(place, y[temperature_core_state], y[body_mass_state])};
    out.rows.push_back(flux_row(t, standard_mass_g, f, c, &y, events, rehydration_water_kg * 1000.0, &where,
                                with_deb, &where_in_life, with_drinking, &nodes));
  };

  const IntegrationTargets targets = integration_targets(output_times, knots, start);
  options.time_tolerance = targets.time_tolerance;
  OdeIntegrator integrator(rhs, lethal_or_full, state, start, options);
  bool stopped = false;
  double stop_time = 0.0;
  std::string stop_reason = "none";
  // At lethal dehydration: rehydrate and continue (returns true), or stop the run with a
  // last output at the event.
  auto continue_after_event = [&] {
    const double t = integrator.time();
    if (integrator.state()[body_mass_state] > animal->standard_mass_kg()) {  // full hydration
      std::vector<double> y = integrator.state();
      y[body_mass_state] = animal->standard_mass_kg();
      ++full_events;
      integrator.set_state(y);
      return true;
    }
    if (!rehydrate) {
      record(t, integrator.state());
      stopped = true;
      stop_time = t;
      stop_reason = "lethal dehydration";
      return false;
    }
    std::vector<double> y = integrator.state();
    ++events;
    event_times.push_back(t);
    rehydration_water_kg += animal->standard_mass_kg() - y[body_mass_state];
    y[body_mass_state] = animal->standard_mass_kg();
    integrator.set_state(y);
    return true;
  };

  // behaviour: at the start of every hour (knot) the animal chooses where to be
  double hours_surface = 0.0, hours_retreat = 0.0, hours_water = 0.0, hours_active = 0.0, hours_dry_bed = 0.0;
  bool on_dry_bed = false;
  auto in_dry_pond = [&](const Place& where, size_t hour) {
    return where.microhabitat.kind == MicrohabitatKind::water && !environment.places->climate().water_present(hour);
  };
  long place_changes = 0;
  // with the DEB stomach, whether the animal is satiated (it does not forage)
  auto satiated = [&] {
    if (!budget || !p.deb_gut) return false;
    const double volume = deb_state.length_cm * deb_state.length_cm * deb_state.length_cm;
    return deb_state.stomach_J >= p.deb_stomach_satiation * p.deb_E_sm * volume;
  };
  auto decide = [&](size_t knot) {
    if (!behaviour || knot + 1 >= knots.size()) return true;
    behaviour->set_satiated(satiated());
    const std::vector<double>& y = integrator.state();
    const double t = knots[knot], hours = (knots[knot + 1] - t) / 3600.0;
    Place next = behaviour->choose(knot, t, knots[knot + 1], y[temperature_core_state],
                                   y[body_mass_state], place, t - contact_start, animal->nodes_in(y));
    // an animal in the water when the pond is dry: it dies (stop), or waits on the dry bed
    // until the water returns
    const bool dry = !environment.places->climate().water_present(knot);
    if (in_dry_pond(next, knot)) {
      if (animal->options().on_dry_pond == OnDryPond::stop) {
        record(t, y);
        stopped = true;
        stop_time = t;
        stop_reason = "dry pond";
        return false;
      }
      next = behaviour->dry_bed();
      on_dry_bed = true;
    } else if (!dry || !same_place(next, behaviour->dry_bed())) {
      on_dry_bed = false;
    }
    if (on_dry_bed) hours_dry_bed += hours;
    hours_by_kind(next.microhabitat.kind, hours_surface, hours_retreat, hours_water) += hours;
    if (behaviour->active(next, y[temperature_core_state], y[body_mass_state])) hours_active += hours;
    if (same_place(next, place)) return true;
    if (!same_soil(next, place)) contact_start = t;
    place = next;
    ++place_changes;
    integrator.set_state(y);  // the derivatives change with the place,
    integrator.restart_step();  // and so may the time scale
    return true;
  };
  // The energy budget, every hour (knot). update_energy_budget(t): the budget advances by
  // the physiological time of the hour (the integrated c_T), with the foraging decided at
  // its start; a clutch ready is laid if the body temperature is in the voluntary range;
  // the standard mass becomes the new wet mass (the hydration m / W is kept); an animal
  // whose reserve density fell below 0.1 dies of starvation (returns false).
  auto update_energy_budget = [&](double t) {
    std::vector<double> y = integrator.state();
    deb_seconds = t - deb_time;
    deb_step = budget->advance(deb_state, y[deb_time_state], foraging,
                               y[deb_time_state] / std::max(deb_seconds / seconds_per_day, 1.0e-30), food_f,
                               deb_temperature_C);
    deb_time = t;
    const double core = y[temperature_core_state];
    // a clutch is laid where the animal can spawn (spawning_places), in its voluntary temperatures
    const MicrohabitatKind where = behaviour ? place.microhabitat.kind : microhabitat_kind(q->microhabitat);
    if (core >= q->temperature_voluntary_min_C && core <= q->temperature_voluntary_max_C &&
        has(animal->options().spawning_places, place_kind(where))) {
      budget->spawn(deb_state);
    }
    const double standard_mass_kg = budget->masses(deb_state).total_g * kilograms_per_gram;
    y[body_mass_state] *= standard_mass_kg / animal->standard_mass_kg();
    animal->set_standard_mass(standard_mass_kg / kilograms_per_gram);
    y[deb_time_state] = 0.0;
    integrator.set_state(y);
    if (!deb_state.starved) return true;
    record(t, integrator.state());
    stopped = true;
    stop_time = t;
    stop_reason = "starvation";
    return false;
  };
  // plan_energy_budget(): for the coming hour, whether the animal forages (forages(): where
  // it is, its temperature and hydration, satiation), and the metabolic heat and oxygen
  // consumption at T_ref from the rates of the budget
  auto plan_energy_budget = [&] {
    const std::vector<double>& y = integrator.state();
    const double core = y[temperature_core_state];
    // where the animal is: its place (behaviour) or the microhabitat of the parameters
    const MicrohabitatKind kind = behaviour ? place.microhabitat.kind : microhabitat_kind(q->microhabitat);
    foraging = forages(*q, animal->options(), kind, core, y[body_mass_state] / animal->standard_mass_kg(), satiated());
    // the food of the hour where the animal is: f = deb_f X / (X + K)
    food_f = functional_response(*q, food_density(*q, conditions_at(integrator.time()), kind));
    deb_temperature_C = core;
    use_energy_budget_rates(p, *budget, budget->rates(deb_state, foraging, food_f, core), *animal);
    integrator.set_state(y);  // the derivatives changed
  };

  // At a knot: the animal of the hour (its stage, set by the energy budget, or its period).
  // When it changes, the new animal has the same hydration m / W (with the budget's
  // standard mass) and the behaviour keeps its state.
  auto change_animal = [&](size_t knot) {
    if (!life.changes() || !life.select(knot, budget.get(), &deb_state)) return;
    std::vector<double> y = integrator.state();
    const double hydration = y[body_mass_state] / animal->standard_mass_kg();
    Animal* next = life.animal();
    if (budget) next->set_standard_mass(budget->masses(deb_state).total_g);
    next->set_drinking_state(drinking_state);
    next->set_node_states(shell_state, limbs_state);
    // a node the last stage did not have starts at the core temperature
    if (shell_state >= 0 && next->has_shell() && !animal->has_shell()) y[shell_state] = y[temperature_core_state];
    if (limbs_state >= 0 && next->has_limbs() && !animal->has_limbs()) y[limbs_state] = y[temperature_core_state];
    y[body_mass_state] = hydration * next->standard_mass_kg();
    if (behaviour) life.behaviour()->carry_over(*behaviour);
    // the posture of the new animal: with behaviour, the same orientation and body state
    // (by name); without, its own usual posture
    place.posture = behaviour ? next->posture_like(place.posture, *animal) : next->default_posture();
    animal = next;
    behaviour = life.behaviour();
    q = life.parameters();
    ++animal_changes;
    integrator.set_state(y);
    integrator.restart_step();
  };

  // Drinking, at every hour (knot): plan_drinking(), before the choice of place, whether the
  // animal is thirsty (drinking_thirsty()) and so drinks in the coming hour at a rate
  // (the predictions of the choice then include it); refill(t), after it, a thirsty animal
  // that refills drinks a fraction a of its deficit at once, m -> m + a (W - m), where it is
  auto plan_drinking = [&] {
    if (!drinking) return;
    std::vector<double> y = integrator.state();
    const Drinking how = animal->options().drinking;
    thirsty = how != Drinking::none &&
              drinking_thirsty(*q, thirsty, y[body_mass_state] / animal->standard_mass_kg(), y[temperature_core_state]);
    const bool at_rate = thirsty && how == Drinking::rate;
    if (at_rate == animal->drinking()) return;
    animal->set_drinking(at_rate);
    integrator.set_state(y);  // the derivatives changed
  };
  auto refill = [&](double t) {
    if (!drinking || !thirsty || animal->options().drinking != Drinking::refill) return;
    const double available = conditions_at(t).drinking_water_available;
    std::vector<double> y = integrator.state();
    const double drunk = available > 0.0 ? available * std::max(animal->standard_mass_kg() - y[body_mass_state], 0.0) : 0.0;
    if (!(drunk > 0.0)) return;
    y[body_mass_state] += drunk;
    refill_kg += drunk;
    ++refills;
    integrator.set_state(y);
    integrator.restart_step();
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
    while (running && integrator.advance_to(start) == OdeIntegrator::Outcome::event) {
      running = continue_after_event();
    }
    if (running && budget) plan_energy_budget();  // for the first output, then for the first hour
    if (running && targets.start_is_output) record(start, integrator.state());
    if (running) plan_drinking();
    if (running) running = decide(0);
    if (running) refill(start);
    if (running && budget) plan_energy_budget();
    for (size_t i = 0; running && i < targets.times.size(); ++i) {
      const double target = targets.times[i];
      while (running && integrator.advance_to(target) == OdeIntegrator::Outcome::event) {
        running = continue_after_event();
      }
      const long knot = behaviour || budget || life.changes() || drinking ? knot_of(target) : -1;
      if (running && budget && knot >= 0) running = update_energy_budget(target);
      if (running && targets.is_output[i]) record(target, integrator.state());
      if (running && knot >= 0) change_animal(static_cast<size_t>(knot));
      if (running && knot >= 0) plan_drinking();
      if (running && knot >= 0) running = decide(static_cast<size_t>(knot));
      if (running && knot >= 0) refill(target);
      if (running && budget && knot >= 0) plan_energy_budget();
    }
  } catch (const std::exception& error) {
    throw std::runtime_error(std::string(error.what()) + " (transient run, at t = " +
                             format_number(integrator.time()) + " s)");
  }
  const long accepted = integrator.accepted_steps(), rejected = integrator.rejected_steps();
  const long evaluations = integrator.evaluations(), rosenbrock_steps = integrator.rosenbrock_steps();

  std::ostringstream times;
  for (size_t i = 0; i < event_times.size(); ++i) times << (i ? ";" : "") << event_times[i];
  out.stopped_early = stopped;
  out.stop_time_s = stopped ? stop_time : 0.0;
  out.stop_reason = stop_reason;
  out.info = {{"mode", "transient"},
              {"stopped_early", stopped ? "true" : "false"},
              {"stop_time_s", stopped ? format_number(stop_time) : "NA"},
              {"stop_reason", out.stop_reason},
              {"rehydration_events", std::to_string(events)},
              {"rehydration_g", format_number(rehydration_water_kg * 1000.0)},
              {"rehydration_times_s", times.str()},
              {"steps_accepted", std::to_string(accepted)},
              {"steps_rejected", std::to_string(rejected)},
              {"evaluations", std::to_string(evaluations)},
              {"full_hydration_events", std::to_string(full_events)},
              {"steps_rosenbrock", std::to_string(rosenbrock_steps)}};
  if (life.changes()) out.info.push_back({"animal_changes", std::to_string(animal_changes)});
  if (drinking) {
    out.info.push_back({"drinking_g", format_number(drunk_g(integrator.state()))});
    out.info.push_back({"drinking_refills", std::to_string(refills)});
  }
  if (budget) {
    out.info.push_back({"deb_E_0", format_number(budget->egg_reserve_J())});
    out.info.push_back({"deb_eggs", format_number(deb_state.eggs)});
    out.info.push_back({"deb_clutches", format_number(deb_state.clutches)});
    if (budget->continuous_reproduction()) {
      out.info.push_back({"deb_reproduction_released_J", format_number(deb_state.reproduction_released_J)});
    }
  }
  if (behaviour) {
    out.info.push_back({"hours_surface", format_number(hours_surface)});
    out.info.push_back({"hours_retreat", format_number(hours_retreat)});
    out.info.push_back({"hours_water", format_number(hours_water)});
    out.info.push_back({"hours_active", format_number(hours_active)});
    out.info.push_back({"place_changes", std::to_string(place_changes)});
    out.info.push_back({"predictions", std::to_string(behaviour->predictions())});
    if (environment.places->climate().has_water()) out.info.push_back({"hours_dry_bed", format_number(hours_dry_bed)});
  }
}

// Mode given: the body temperature of every row is given (temperature_core_C), for example
// measured. With the weather columns, the heat and water fluxes of each row at that
// temperature (at the hydration of the row, or hydration_initial); with the DEB model, the
// energy budget through the rows. Row i's temperature_core_C and foraging (0 or 1) hold
// until row i + 1; the DEB columns of a row are the state at its time and what happened
// over the interval that ended there. At least one of the two is needed.
void run_given(const Parameters& p, const EnvironmentTable& environment, SimulationResult& out) {
  const size_t rows = environment.rows();
  size_t with_weather = 0;
  for (size_t i = 0; i < rows; ++i) {
    const Conditions& c = environment.row(i);
    if (std::isnan(c.temperature_core_C)) throw std::invalid_argument("mode given needs temperature_core_C in every row");
    if (c.foraging != 0.0 && c.foraging != 1.0) throw std::invalid_argument("foraging must be 0 (no) or 1 (yes)");
    if (i > 0 && !(c.time_s > environment.row(i - 1).time_s)) throw std::invalid_argument("time_s must increase");
    if (!std::isnan(c.temperature_air_C) && !std::isnan(c.humidity_air_percent) && !std::isnan(c.wind_speed_m_s)) {
      ++with_weather;
    }
  }
  if (with_weather != 0 && with_weather != rows) {
    throw std::invalid_argument("mode given: the weather columns (temperature_air_C, humidity_air_percent, wind_speed_m_s) must be in every row or in none");
  }
  const bool fluxes = with_weather == rows;
  if (!fluxes && !p.deb) {
    throw std::invalid_argument("mode given computes the heat and water fluxes at the given body temperature (needs the weather columns) or the energy budget (deb = std or romoli)");
  }
  std::unique_ptr<EnergyBudget> budget;
  DebState s;
  if (p.deb) {
    budget.reset(new EnergyBudget(p));
    s = budget->initial_state();
  }
  std::unique_ptr<Animal> animal;
  if (fluxes) {
    if (budget && budget->stage(s) == 0) {
      throw std::invalid_argument("mode given with the weather columns starts the DEB model at birth or later; without them it also runs eggs");
    }
    animal.reset(new Animal(p, budget ? budget->masses(s).total_g : p.standard_mass_g));
    if (budget) animal->use_energy_budget(budget.get());
  }
  DebStep step;
  double seconds = 0.0;
  bool foraging = environment.row(0).foraging == 1.0;  // over the interval that ended at the row
  // and the scaled functional response there, of the food of the row (or the parameters)
  const MicrohabitatKind given_place = microhabitat_kind(p.microhabitat);
  double food_f = functional_response(p, food_density(p, environment.row(0), given_place));
  // without the weather: the time, the body temperature, the mass and metabolism, and the
  // energy budget
  auto budget_columns = [&](const Conditions& c, auto column) {
    const double correction = budget->temperature_correction(c.temperature_core_C);
    column("time_s", c.time_s);
    column("temperature_core_C", c.temperature_core_C);
    column("temperature_correction", correction);
    column("standard_mass_g", budget->masses(s).total_g);
    column("metabolism_W",
           budget->rates(s, foraging, food_f, c.temperature_core_C).mass.heat_J / seconds_per_day * correction);
    deb_columns(DebOutput{budget.get(), &s, &step, seconds, foraging}, column);
  };
  const DebOutput deb_output{budget.get(), &s, &step, 0.0, false};
  // drinking (at a rate, in the fluxes): thirsty at the hydration of the row
  const bool drinking = fluxes && p.drinking != "none";
  const DrinkingOutput drank{missing_value};
  if (fluxes) {
    NodeColumns nodes;
    add_node_columns(p, nodes);
    out.columns = flux_column_names(false, budget ? &deb_output : nullptr, nullptr, drinking, &nodes);
  } else {
    budget_columns(Conditions{}, [&](const char* name, double) { out.columns.push_back(name); });
  }
  const double contact_equilibrium = std::numeric_limits<double>::infinity();
  bool stopped = false;
  for (size_t i = 0; i < rows; ++i) {
    const Conditions& c = environment.row(i);
    if (i > 0) {
      const Conditions& previous = environment.row(i - 1);
      seconds = c.time_s - previous.time_s;
      foraging = previous.foraging == 1.0;
      food_f = functional_response(p, food_density(p, previous, given_place));
      if (budget) {
        const double correction = budget->temperature_correction(previous.temperature_core_C);
        step = budget->advance(s, correction * seconds / seconds_per_day, foraging, correction, food_f,
                               previous.temperature_core_C);
        if (previous.temperature_core_C >= p.temperature_voluntary_min_C &&
            previous.temperature_core_C <= p.temperature_voluntary_max_C) {
          budget->spawn(s);
        }
      }
    }
    std::vector<double> row;
    if (fluxes) {
      if (budget) {
        animal->set_standard_mass(budget->masses(s).total_g);
        use_energy_budget_rates(p, *budget, budget->rates(s, foraging, food_f, c.temperature_core_C), *animal);
      } else {
        const double mass = row_or_default(c.standard_mass_g, p.standard_mass_g);
        if (mass * kilograms_per_gram != animal->standard_mass_kg()) animal->set_standard_mass(mass);
      }
      const double hydration = row_or_default(c.hydration, p.hydration_initial);
      const double contact = std::isnan(c.soil_contact_start_s) ? contact_equilibrium : c.time_s - c.soil_contact_start_s;
      if (drinking) {
        animal->set_drinking(animal->options().drinking == Drinking::rate &&
                             drinking_thirsty(p, false, hydration, c.temperature_core_C));
      }
      const Fluxes f = animal->fluxes(c, contact, c.temperature_core_C, hydration * animal->standard_mass_kg(),
                                      animal->default_posture());
      const DebOutput deb{budget.get(), &s, &step, seconds, foraging};
      NodeColumns nodes;
      add_node_columns(p, nodes);
      row = flux_row(c.time_s, animal->standard_mass_kg() / kilograms_per_gram, f, c, nullptr, missing_value,
                     missing_value, nullptr, budget ? &deb : nullptr, nullptr, drinking ? &drank : nullptr, &nodes);
    } else {
      budget_columns(c, [&](const char*, double value) { row.push_back(value); });
    }
    out.rows.push_back(row);
    if (budget && s.starved) {
      stopped = true;
      out.stopped_early = true;
      out.stop_time_s = c.time_s;
      out.stop_reason = "starvation";
      break;
    }
  }
  out.info = {{"mode", "given"}};
  if (budget) {
    out.info.push_back({"stopped_early", stopped ? "true" : "false"});
    out.info.push_back({"stop_time_s", stopped ? format_number(out.stop_time_s) : "NA"});
    out.info.push_back({"stop_reason", stopped ? "starvation" : "none"});
    out.info.push_back({"deb_E_0", format_number(budget->egg_reserve_J())});
    out.info.push_back({"deb_eggs", format_number(s.eggs)});
    out.info.push_back({"deb_clutches", format_number(s.clutches)});
    if (budget->continuous_reproduction()) {
      out.info.push_back({"deb_reproduction_released_J", format_number(s.reproduction_released_J)});
    }
  }
}

// Mode steady_state: the body temperature of every row (hour) is the steady state of Eq. 7
// at fixed hydration. From a table, each row is a case of its own, with the mass and
// hydration of the row if it gives them; from a microclimate, the animal chooses its place
// every hour as in a transient run (behaviour), from the body temperature of the previous
// hour, and the soil uptake is the equilibrium one. With the DEB model the rows are a time
// series (as in NicheMapR's ectotherm model): after the steady state of a row, the energy
// budget advances to the next row at that body temperature, foraging or not (forages()); the metabolism of a row is that of the rates of the budget at
// its time. The DEB columns of a row are the state at its time and what happened over the
// interval that ended there, as in a transient run.
void run_steady_state(const LifeCycle& cycle, RunEnvironment environment, SimulationResult& out) {
  // the settings and the energy budget are those of every stage and period
  const Parameters& p = cycle.stages[0];
  PlaceConditions* places = environment.places;
  const EnvironmentTable* table = environment.table;
  std::unique_ptr<EnergyBudget> budget;
  DebState deb_state;
  if (p.deb) {
    budget.reset(new EnergyBudget(p));
    deb_state = budget->initial_state();
  }
  // the animal of the hour (its stage or period) and its parameters (q)
  LifeAnimals life(cycle, places, budget.get(), deb_state);
  Animal* animal = life.animal();
  Behaviour* behaviour = life.behaviour();
  const Parameters* q = life.parameters();
  long animal_changes = 0;
  const std::vector<double> times = places ? places->times() : table->times();
  if (budget) {
    for (size_t k = 1; k < times.size(); ++k) {
      if (!(times[k] > times[k - 1])) throw std::invalid_argument("with the DEB model the rows are a time series: time_s must increase");
    }
  }
  DebStep deb_step;
  double deb_seconds = 0.0;
  bool foraging = false;  // over the interval that ended at the row
  double food_f = budget ? budget->constant_food_f() : 1.0;  // and the scaled functional response there
  const DebOutput deb_output{budget.get(), &deb_state, &deb_step, 0.0, false};
  const LifeOutput life_output = life.output(budget.get(), deb_state);
  // drinking: at steady state the hydration is fixed, so the animal drinks (at a rate, in the
  // outputs and the predictions of behaviour) when that hydration makes it thirsty
  const bool drinking = drinks(cycle);
  const DrinkingOutput drank{missing_value};
  const DrinkingOutput* with_drinking = drinking ? &drank : nullptr;
  auto plan_drinking = [&](double hydration, double temperature_C) {
    if (!drinking) return;
    const Drinking how = animal->options().drinking;
    animal->set_drinking(how == Drinking::rate && drinking_thirsty(*q, false, hydration, temperature_C));
  };
  const NodeColumns nodes = node_columns(cycle);
  out.columns = flux_column_names(behaviour != nullptr, budget ? &deb_output : nullptr, &life_output, drinking, &nodes);
  Place place = behaviour ? behaviour->default_place() : Place{};
  if (!behaviour) place.posture = animal->default_posture();
  double temperature_core_C = p.temperature_initial_C;
  double contact_start = times.front();
  double hours_surface = 0.0, hours_retreat = 0.0, hours_water = 0.0, hours_active = 0.0, hours_dry_bed = 0.0;
  bool on_dry_bed = false;
  long place_changes = 0;
  std::string stop_reason = "none";  // starvation, or a dry pond
  double stop_time = 0.0;
  const double equilibrium = std::numeric_limits<double>::infinity();
  for (size_t k = 0; k < times.size(); ++k) {
    const double t = times[k];
    const double next = k + 1 < times.size() ? times[k + 1] : t + (k > 0 ? t - times[k - 1] : 3600.0);
    try {
      // the animal of the hour: its stage (set by the energy budget) or its period
      if (life.changes() && life.select(k, budget.get(), &deb_state)) {
        Behaviour* previous = behaviour;
        const Animal* previous_animal = animal;
        animal = life.animal();
        behaviour = life.behaviour();
        // the posture of the new animal, as in the transient run
        place.posture = behaviour ? animal->posture_like(place.posture, *previous_animal) : animal->default_posture();
        q = life.parameters();
        if (budget) animal->set_standard_mass(budget->masses(deb_state).total_g);
        if (behaviour && previous) behaviour->carry_over(*previous);
        ++animal_changes;
      }
      // with the DEB stomach, whether the animal is satiated (it does not forage)
      bool satiated = false;
      if (budget) {
        if (p.deb_gut) {
          const double volume = deb_state.length_cm * deb_state.length_cm * deb_state.length_cm;
          satiated = deb_state.stomach_J >= p.deb_stomach_satiation * p.deb_E_sm * volume;
        }
        // at the body temperature of the last hour (kappa(T), romoli)
        use_energy_budget_rates(p, *budget, budget->rates(deb_state, foraging, food_f, temperature_core_C), *animal);
      }
      Conditions c;
      double hydration = p.hydration_initial, contact = equilibrium;
      double standard_mass_g = budget ? animal->standard_mass_kg() / kilograms_per_gram : q->standard_mass_g;
      if (behaviour) {
        if (temperature_core_C <= -998.0) {
          temperature_core_C = places->conditions_at(place.microhabitat, position(place), t).temperature_air_C;
        }
        behaviour->set_satiated(satiated);
        plan_drinking(hydration, temperature_core_C);
        Place chosen = behaviour->choose(k, t, next, temperature_core_C, hydration * animal->standard_mass_kg(),
                                         place, t - contact_start);
        // an animal in the water when the pond is dry: it dies (stop), or waits on the dry
        // bed until the water returns
        const bool dry = !places->climate().water_present(k);
        if (chosen.microhabitat.kind == MicrohabitatKind::water && dry) {
          if (animal->options().on_dry_pond == OnDryPond::stop) {
            stop_reason = "dry pond";
            stop_time = t;
            break;
          }
          chosen = behaviour->dry_bed();
          on_dry_bed = true;
        } else if (!dry || !same_place(chosen, behaviour->dry_bed())) {
          on_dry_bed = false;
        }
        if (on_dry_bed) hours_dry_bed += (next - t) / 3600.0;
        if (!same_place(chosen, place)) {
          if (!same_soil(chosen, place)) contact_start = t;
          if (k > 0) ++place_changes;
          place = chosen;
        }
        c = places->conditions_at(place.microhabitat, position(place), t);
      } else {
        c = table->row(k);
        hydration = row_or_default(c.hydration, p.hydration_initial);
        if (!budget) {
          standard_mass_g = row_or_default(c.standard_mass_g, q->standard_mass_g);
          if (standard_mass_g * kilograms_per_gram != animal->standard_mass_kg()) animal->set_standard_mass(standard_mass_g);
        }
        if (!std::isnan(c.soil_contact_start_s)) contact = c.time_s - c.soil_contact_start_s;
        plan_drinking(hydration, temperature_core_C);
      }
      // searched from the steady state of the hour before
      const Fluxes f = animal->steady_state(c, hydration, contact, place.posture,
                                            temperature_core_C <= -998.0 ? missing_value : temperature_core_C);
      temperature_core_C = f.temperature_core_C;
      const double body_mass_kg = hydration * animal->standard_mass_kg();
      const bool active = behaviour ? behaviour->active(place, temperature_core_C, body_mass_kg)
                                    : temperature_core_C >= q->temperature_voluntary_min_C &&
                                          temperature_core_C <= q->temperature_voluntary_max_C &&
                                          hydration >= q->hydration_voluntary_min;
      const DebOutput deb{budget.get(), &deb_state, &deb_step, deb_seconds, foraging};
      const LifeOutput where_in_life = life.output(budget.get(), deb_state);
      if (behaviour) {
        const double hours = (next - t) / 3600.0;
        hours_by_kind(place.microhabitat.kind, hours_surface, hours_retreat, hours_water) += hours;
        if (active) hours_active += hours;
        const BehaviourOutput where{&place, places->climate().depths_cm[place.microhabitat.node], active};
        out.rows.push_back(flux_row(t, standard_mass_g, f, c, nullptr, missing_value, missing_value, &where,
                                    budget ? &deb : nullptr, &where_in_life, with_drinking, &nodes));
      } else {
        out.rows.push_back(flux_row(c.time_s, standard_mass_g, f, c, nullptr, missing_value, missing_value, nullptr,
                                    budget ? &deb : nullptr, &where_in_life, with_drinking, &nodes));
      }
      if (budget) {
        // the interval to the next row at the steady-state body temperature, then the new mass
        const MicrohabitatKind kind = behaviour ? place.microhabitat.kind : microhabitat_kind(q->microhabitat);
        foraging = forages(*q, animal->options(), kind, temperature_core_C, hydration, satiated);
        // the food of the hour where the animal is: f = deb_f X / (X + K)
        food_f = functional_response(*q, food_density(*q, c, kind));
        deb_seconds = next - t;
        deb_step = budget->advance(deb_state, f.temperature_correction * deb_seconds / seconds_per_day, foraging,
                                   f.temperature_correction, food_f, temperature_core_C);
        const MicrohabitatKind where = behaviour ? place.microhabitat.kind : microhabitat_kind(q->microhabitat);
        if (temperature_core_C >= q->temperature_voluntary_min_C && temperature_core_C <= q->temperature_voluntary_max_C &&
            has(animal->options().spawning_places, place_kind(where))) {
          budget->spawn(deb_state);
        }
        animal->set_standard_mass(budget->masses(deb_state).total_g);
        if (deb_state.starved) {
          stop_reason = "starvation";
          stop_time = next;
          break;
        }
      }
    } catch (const std::exception& error) {
      throw std::runtime_error(std::string(error.what()) + " (steady state, at t = " + format_number(t) + " s)");
    }
  }
  const bool stopped = stop_reason != "none";
  out.stopped_early = stopped;
  out.stop_time_s = stop_time;
  out.stop_reason = stop_reason;
  out.info = {{"mode", "steady_state"}};
  if (behaviour) {
    out.info.push_back({"hours_surface", format_number(hours_surface)});
    out.info.push_back({"hours_retreat", format_number(hours_retreat)});
    out.info.push_back({"hours_water", format_number(hours_water)});
    out.info.push_back({"hours_active", format_number(hours_active)});
    out.info.push_back({"place_changes", std::to_string(place_changes)});
    out.info.push_back({"predictions", std::to_string(behaviour->predictions())});
    if (places->climate().has_water()) out.info.push_back({"hours_dry_bed", format_number(hours_dry_bed)});
  }
  if (budget || stopped) {
    out.info.push_back({"stopped_early", stopped ? "true" : "false"});
    out.info.push_back({"stop_time_s", stopped ? format_number(stop_time) : "NA"});
    out.info.push_back({"stop_reason", out.stop_reason});
  }
  if (life.changes()) out.info.push_back({"animal_changes", std::to_string(animal_changes)});
  if (budget) {
    out.info.push_back({"deb_E_0", format_number(budget->egg_reserve_J())});
    out.info.push_back({"deb_eggs", format_number(deb_state.eggs)});
    out.info.push_back({"deb_clutches", format_number(deb_state.clutches)});
    if (budget->continuous_reproduction()) {
      out.info.push_back({"deb_reproduction_released_J", format_number(deb_state.reproduction_released_J)});
    }
  }
}

}  // namespace

SimulationResult run_simulation(const LifeCycle& cycle, const EnvironmentTable* environment) {
  if (environment == nullptr) throw std::invalid_argument("a run needs an environment");
  check_life_cycle(cycle, environment->rows());
  // drinking: the water to drink of every row, found once
  std::unique_ptr<EnvironmentTable> with_drinking;
  if (drinks(cycle)) {
    with_drinking.reset(new EnvironmentTable(*environment));
    with_drinking->set_drinking_water_available(table_drinking_water(cycle.stages[0], *environment));
    environment = with_drinking.get();
  }
  SimulationResult result;
  const std::string& mode = cycle.stages[0].mode;
  RunEnvironment from_table;
  from_table.table = environment;
  if (mode == "transient") {
    run_transient(cycle, from_table, result);
  } else if (mode == "steady_state") {
    run_steady_state(cycle, from_table, result);
  } else if (mode == "given") {
    if (changes(cycle)) throw std::invalid_argument("mode given runs one animal: no stages or periods");
    run_given(cycle.stages[0], *environment, result);
  } else {
    throw std::invalid_argument("mode must be transient, steady_state or given: " + mode);
  }
  return result;
}

SimulationResult run_simulation(const LifeCycle& cycle, const Microclimate& microclimate) {
  const Parameters& parameters = cycle.stages[0];
  if (parameters.mode != "transient" && parameters.mode != "steady_state") {
    throw std::invalid_argument("a run from a microclimate must be in mode transient or steady_state");
  }
  check_life_cycle(cycle, microclimate.hours());
  SimulationResult result;
  PlaceConditions places(microclimate, resolve_options(parameters).water_profile);
  // drinking: the water to drink at the surface of every hour, found once
  if (drinks(cycle)) places.set_drinking_water(surface_drinking_water(parameters, microclimate));
  RunEnvironment from_places;
  from_places.places = &places;
  if (parameters.mode == "steady_state") {
    run_steady_state(cycle, from_places, result);
  } else {
    run_transient(cycle, from_places, result);
  }
  return result;
}

SimulationResult run_simulation(const Parameters& parameters, const EnvironmentTable* environment) {
  return run_simulation(single_animal(parameters), environment);
}

SimulationResult run_simulation(const Parameters& parameters, const Microclimate& microclimate) {
  return run_simulation(single_animal(parameters), microclimate);
}

SimulationResult body_geometry(const Parameters& p, const std::vector<double>& standard_masses_g) {
  SimulationResult out;
  out.columns = {"standard_mass_g", "area_total_cm2", "area_contact_cm2", "area_exposed_cm2",
                 "area_core_cm2", "convection_length_cm", "silhouette_zenith0_cm2",
                 "silhouette_normal_cm2", "silhouette_parallel_cm2", "volume_cm3",
                 "core_to_skin_W_K", "substrate_to_core_W_K"};
  const ModelOptions o = resolve_options(p);
  const double cm2 = 1.0 / square_metres_per_square_centimetre;
  for (double mass : standard_masses_g) {
    const BodyGeometry g = compute_body_geometry(p, o, mass);
    out.rows.push_back({mass, g.total_area * cm2, g.contact_area * cm2, g.exposed_area * cm2,
                        g.core_area * cm2, g.characteristic_length / metres_per_centimetre,
                        silhouette_area(p, o, g, 0.0) * cm2, g.silhouette_normal * cm2,
                        g.silhouette_parallel * cm2, g.volume * 1e6, g.core_to_skin_conductance,
                        substrate_to_core_conductance(p, o, g, p.substrate_conductivity_W_m_K)});
  }
  out.info = {{"calculation", "body_geometry"}};
  return out;
}

SimulationResult core_from_skin(const Parameters& p, const EnvironmentTable& environment) {
  SimulationResult out;
  out.columns = {"time_s", "standard_mass_g", "temperature_skin_C", "temperature_substrate_C", "temperature_core_C"};
  for (size_t i = 0; i < environment.rows(); ++i) {
    const Conditions& c = environment.row(i);
    if (std::isnan(c.temperature_skin_C)) throw std::invalid_argument("core_from_skin needs temperature_skin_C in every row");
    const double mass = row_or_default(c.standard_mass_g, p.standard_mass_g);
    const double hydration = row_or_default(c.hydration, p.hydration_initial);
    const Animal animal(p, mass);
    out.rows.push_back({c.time_s, mass, c.temperature_skin_C, c.temperature_substrate_C,
                        animal.core_from_skin(c, c.temperature_skin_C, hydration, animal.default_posture())});
  }
  out.info = {{"calculation", "core_from_skin"}};
  return out;
}

}  // namespace ectophys
