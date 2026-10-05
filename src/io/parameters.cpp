#include "parameters.h"

#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <stdexcept>

namespace frog {

namespace {

std::string trim(const std::string& text) {
  const size_t first = text.find_first_not_of(" \t\r\n");
  if (first == std::string::npos) return "";
  const size_t last = text.find_last_not_of(" \t\r\n");
  return text.substr(first, last - first + 1);
}

double to_number(const std::string& key, const std::string& value) {
  try {
    size_t used = 0;
    const double number = std::stod(value, &used);
    if (trim(value.substr(used)).empty()) return number;
  } catch (...) {
  }
  throw std::invalid_argument("parameter " + key + ": not a number: " + value);
}

bool to_bool(const std::string& key, const std::string& value) {
  if (value == "true" || value == "TRUE" || value == "1" || value == "yes") return true;
  if (value == "false" || value == "FALSE" || value == "0" || value == "no") return false;
  throw std::invalid_argument("parameter " + key + ": not true/false: " + value);
}

std::vector<double> to_numbers(const std::string& key, const std::string& value) {
  std::vector<double> numbers;
  std::stringstream stream(value);
  std::string item;
  while (std::getline(stream, item, ',')) numbers.push_back(to_number(key, trim(item)));
  return numbers;
}

std::string join(const std::vector<double>& values) {
  std::ostringstream out;
  out.precision(10);
  for (size_t i = 0; i < values.size(); ++i) out << (i ? ", " : "") << values[i];
  return out.str();
}

struct Entry {
  std::string name;
  std::string group;
  std::string description;
  std::function<void(Parameters&, const std::string&, const std::string&)> set;
  std::function<std::string(const Parameters&)> get;
};

std::string number_text(double value) {
  std::ostringstream out;
  out.precision(10);
  out << value;
  return out.str();
}

#define NUMBER(name, group, text)                                                           \
  Entry{#name, group, text,                                                                 \
        [](Parameters& p, const std::string& k, const std::string& v) { p.name = to_number(k, v); }, \
        [](const Parameters& p) { return number_text(p.name); }}
#define FLAG(name, group, text)                                                             \
  Entry{#name, group, text,                                                                 \
        [](Parameters& p, const std::string& k, const std::string& v) { p.name = to_bool(k, v); }, \
        [](const Parameters& p) { return std::string(p.name ? "true" : "false"); }}
#define TEXT(name, group, text)                                                             \
  Entry{#name, group, text,                                                                 \
        [](Parameters& p, const std::string&, const std::string& v) { p.name = v; },       \
        [](const Parameters& p) { return p.name; }}
#define NUMBERS(name, group, text)                                                          \
  Entry{#name, group, text,                                                                 \
        [](Parameters& p, const std::string& k, const std::string& v) { p.name = to_numbers(k, v); }, \
        [](const Parameters& p) { return join(p.name); }}

// Every parameter, in a documented order. The defaults are Tracy's (1976) leopard frog.
const std::vector<Entry>& entries() {
  static const std::vector<Entry> list = {
      // run control
      TEXT(mode, "run", "transient, steady_state, core_from_surface or geometry"),
      NUMBER(output_interval_s, "run", "output interval (s); 0 = at the environment times"),
      NUMBER(initial_core_temperature_C, "run", "initial core temperature (C); -999 = air temperature at the start"),
      NUMBER(initial_hydration_level, "run", "initial body mass / standard mass"),
      TEXT(on_lethal_dehydration, "run", "stop, or rehydrate (reset to full hydration, count the event and continue)"),
      NUMBER(relative_tolerance, "run", "relative tolerance of the ODE integrator"),
      NUMBER(temperature_tolerance_C, "run", "absolute tolerance of the core temperature in the ODE integrator (C)"),
      NUMBER(maximum_step_s, "run", "maximum integration step (s)"),
      // size and shape
      NUMBER(standard_mass_g, "shape", "standard (fully hydrated) mass W (g)"),
      TEXT(shape, "shape", "tracy_frog, lizard, cylinder, ellipsoid or custom_allometry"),
      NUMBER(body_density_kg_m3, "shape", "body density (kg/m3)"),
      NUMBER(shape_ratio_b, "shape", "cylinder length/radius ratio; ellipsoid b/a (NicheMapR shape_b)"),
      NUMBER(shape_ratio_c, "shape", "ellipsoid c/a (NicheMapR shape_c)"),
      NUMBERS(custom_area_coefficients, "shape", "custom_allometry: a, b of area_cm2 = a W^b for total, contact, normal and parallel silhouette areas"),
      NUMBER(contact_area_fraction, "shape", "contact area / total area, all shapes but tracy_frog (NicheMapR pct_cond / 100)"),
      TEXT(sun_posture, "shape", "silhouette (all shapes but tracy_frog with frog_silhouette = zenith): normal_to_sun, parallel_to_sun or average"),
      FLAG(water_conserving_posture, "shape", "take the water-conserving posture (smaller exposed area)"),
      NUMBER(water_conserving_exposed_fraction, "shape", "water-conserving posture: exposed area / that of the normal posture (1 = no change)"),
      NUMBER(water_conserving_contact_fraction, "shape", "water-conserving posture: contact area / that of the normal posture (1 = no change)"),
      NUMBER(characteristic_length_m, "shape", "convection length (m); 0 = that of the shape"),
      NUMBER(total_area_coefficient, "shape", "tracy_frog: A_s + A_v = coefficient W^exponent cm2 (Eq. 9)"),
      NUMBER(total_area_exponent, "shape", "tracy_frog: exponent of Eq. 9"),
      NUMBER(contact_area_coefficient, "shape", "tracy_frog: A_v = coefficient W^exponent cm2 (Eq. 8)"),
      NUMBER(contact_area_exponent, "shape", "tracy_frog: exponent of Eq. 8"),
      NUMBER(snout_vent_coefficient, "shape", "tracy_frog: L_sv = coefficient W^exponent cm (Eq. 10)"),
      NUMBER(snout_vent_exponent, "shape", "tracy_frog: exponent of Eq. 10"),
      NUMBERS(silhouette_polynomial, "shape", "tracy_frog: silhouette percent of total area, c0..c4 of a polynomial in zenith angle (Eq. 11)"),
      TEXT(frog_silhouette, "shape", "tracy_frog: zenith (Eq. 11 at the zenith angle) or nichemapr (Eq. 11 at 0 deg normal to the sun, at 90 deg parallel, their mean on average)"),
      // internal conduction and heat storage
      TEXT(internal_conduction, "conduction", "tracy_hemisphere (Eqs. 6, 7) or uniform_heat_generation (NicheMapR)"),
      NUMBER(tissue_conductivity_W_m_K, "conduction", "tissue thermal conductivity k_t (W/(m K))"),
      NUMBER(surface_to_volume_correction, "conduction", "tracy_hemisphere: surface to volume correction J"),
      NUMBER(core_area_coefficient, "conduction", "tracy_hemisphere: A_c = coefficient W^exponent cm2 (fitted to Tracy's Table 3)"),
      NUMBER(core_area_exponent, "conduction", "tracy_hemisphere: exponent of A_c"),
      NUMBER(substrate_conductivity_W_m_K, "conduction", "uniform_heat_generation: substrate thermal conductivity (W/(m K)); environment column overrides"),
      NUMBER(substrate_conduction_depth_m, "conduction", "uniform_heat_generation: depth of substrate conduction (m)"),
      NUMBER(specific_heat_J_kg_K, "conduction", "specific heat of the body (J/(kg K))"),
      // radiation
      NUMBER(solar_absorptivity, "radiation", "solar absorptivity"),
      NUMBER(longwave_absorptivity, "radiation", "thermal (long-wave) absorptivity"),
      NUMBER(longwave_emissivity, "radiation", "thermal emissivity"),
      NUMBER(view_factor, "radiation", "view factor F of the exposed surface to the environment"),
      // convection
      TEXT(convection, "convection", "tracy_frog (Eqs. 14, 15) or nichemapr (by shape)"),
      NUMBER(convection_enhancement, "convection", "multiplier of the forced-convection coefficients"),
      FLAG(free_convection_floor, "convection", "tracy_frog: free convection as a lower bound (still air)"),
      NUMBER(reynolds_transition, "convection", "tracy_frog: Reynolds number between the two correlations"),
      NUMBER(sherwood_a_low, "convection", "tracy_frog: Sh = a Re^b, a for low Re"),
      NUMBER(sherwood_b_low, "convection", "tracy_frog: b for low Re"),
      NUMBER(sherwood_a_high, "convection", "tracy_frog: a for high Re"),
      NUMBER(sherwood_b_high, "convection", "tracy_frog: b for high Re"),
      NUMBER(nusselt_c_low, "convection", "tracy_frog: Nu = c Re^d, c for low Re"),
      NUMBER(nusselt_d_low, "convection", "tracy_frog: d for low Re"),
      NUMBER(nusselt_c_high, "convection", "tracy_frog: c for high Re"),
      NUMBER(nusselt_d_high, "convection", "tracy_frog: d for high Re"),
      // evaporation
      NUMBER(skin_wet_fraction, "evaporation", "fraction of the exposed skin evaporating as free water"),
      NUMBER(skin_vapour_resistance_s_m, "evaporation", "skin resistance to vapour, in series with the boundary layer (s/m)"),
      TEXT(skin_humidity, "evaporation", "water_potential (Kelvin equation, NicheMapR) or saturated (Tracy)"),
      TEXT(skin_vapour_below_zero, "evaporation", "skin below 0 C: skin_temperature (vapour over ice) or at_zero_C (as NicheMapR for a live animal)"),
      NUMBER(eye_area_fraction, "evaporation", "eye area / total area (NicheMapR pct_eyes / 100)"),
      NUMBER(eyes_open_min_temperature_C, "evaporation", "eyes open (evaporate) above this core temperature (C)"),
      NUMBER(eyes_open_max_temperature_C, "evaporation", "eyes open below this core temperature (C)"),
      // metabolism and respiration
      FLAG(include_metabolism, "metabolism", "include metabolic heat"),
      NUMBER(metabolic_coefficient, "metabolism", "NicheMapR M_1: O2 (ml/h) = M_1 mass_g^M_2 10^(M_3 T)"),
      NUMBER(metabolic_mass_exponent, "metabolism", "NicheMapR M_2"),
      NUMBER(metabolic_temperature_coefficient, "metabolism", "NicheMapR M_3"),
      FLAG(include_respiration, "metabolism", "include respiratory water and heat loss"),
      NUMBER(oxygen_extraction_efficiency_percent, "metabolism", "oxygen extraction efficiency (%)"),
      NUMBER(respiratory_quotient, "metabolism", "respiratory quotient"),
      // water
      TEXT(water_potential_model, "water", "polynomial (Tracy Eq. 19) or specific_hydration (NicheMapR)"),
      NUMBERS(water_potential_polynomial, "water", "polynomial: suction (bar) = c0 + c1 h + c2 h^2 + c3 h^3, h = hydration (%)"),
      NUMBER(water_potential_full_hydration_J_kg, "water", "specific_hydration: water potential at full hydration (J/kg)"),
      NUMBER(specific_hydration_per_J_kg, "water", "specific_hydration: s, d(psi) = d(m) / (s m) (1/(J/kg))"),
      NUMBER(hydraulic_conductance_warm, "water", "skin hydraulic conductance K_frog at warm core temperature (kg/(m2 s J/kg)); 0 = no liquid uptake"),
      NUMBER(hydraulic_conductance_cold, "water", "K_frog at cold core temperature"),
      NUMBER(hydraulic_conductance_warm_temperature_C, "water", "core temperature (C) at and above which the warm K_frog applies"),
      NUMBER(hydraulic_conductance_cold_temperature_C, "water", "core temperature (C) at and below which the cold K_frog applies"),
      TEXT(soil_contact_radius, "water", "disk (pi r0^2 = A_v, reproduces Tracy) or printed (Eq. 2 as printed)"),
      TEXT(soil_hydraulics, "water", "campbell (NicheMapR) or skin_limited"),
      NUMBER(soil_air_entry_potential_J_kg, "water", "campbell: air-entry potential (J/kg)"),
      NUMBER(soil_campbell_b, "water", "campbell: b"),
      NUMBER(soil_saturated_conductivity_kg_s_m3, "water", "campbell: saturated conductivity (kg s/m3)"),
      NUMBER(soil_bulk_density_Mg_m3, "water", "campbell: bulk density (Mg/m3)"),
      NUMBER(soil_mineral_density_Mg_m3, "water", "campbell: mineral density (Mg/m3)"),
      FLAG(allow_urination, "water", "void excess water once fully hydrated (Tracy)"),
      NUMBER(lethal_hydration_level, "water", "lethal body mass / standard mass"),
      // behaviour
      TEXT(microhabitat, "behaviour", "where the animal is without a reason to move: surface, retreat_open_<d>cm or retreat_shade_<d>cm"),
      NUMBER(shade_percent, "behaviour", "shade at the surface without a reason to move (%)"),
      FLAG(thermoregulation, "behaviour", "move to keep the body temperature in the target range (needs a microclimate)"),
      NUMBER(preferred_temperature_C, "behaviour", "preferred body temperature T_pref (C)"),
      NUMBER(voluntary_minimum_temperature_C, "behaviour", "voluntary minimum body temperature (C)"),
      NUMBER(voluntary_maximum_temperature_C, "behaviour", "voluntary maximum body temperature (C)"),
      NUMBER(thermoregulation_precision, "behaviour", "1 = as close to T_pref as possible, 0 = move only at the voluntary limits"),
      FLAG(hydroregulation, "behaviour", "move to keep the hydration above the voluntary minimum (needs a microclimate)"),
      NUMBER(voluntary_minimum_hydration, "behaviour", "voluntary minimum body mass / standard mass"),
      NUMBER(resume_hydration, "behaviour", "after falling below the minimum, regulate until this body mass / standard mass"),
      TEXT(regulation_priority, "behaviour", "need satisfied first when not both can be: hydration or temperature"),
      NUMBERS(retreat_depths_cm, "behaviour", "soil depths of the retreats the animal can use (cm); empty = none"),
      TEXT(retreat_ground, "behaviour", "retreats under open or shaded ground, or both"),
      TEXT(behaviour_rules, "behaviour", "ectophys (target range, predicted options) or nichemapr (NicheMapR's thermoregulation)"),
      FLAG(active_by_day, "behaviour", "can be at the surface by day (NicheMapR diurn)"),
      FLAG(active_at_twilight, "behaviour", "can be at the surface at twilight (NicheMapR crepus; nichemapr rules: alone, at every hour, as NicheMapR)"),
      FLAG(active_at_night, "behaviour", "can be at the surface at night (NicheMapR nocturn)"),
      NUMBER(basking_minimum_temperature_C, "behaviour", "nichemapr rules: below it the animal leaves the surface (T_B_min, C)"),
      NUMBER(emergence_minimum_temperature_C, "behaviour", "nichemapr rules: an animal in a colder burrow stays there (T_RB_min, C)"),
      NUMBER(critical_minimum_temperature_C, "behaviour", "nichemapr rules: critical minimum, lower limit of the burrow soil (CT_min, C)"),
      NUMBER(critical_maximum_temperature_C, "behaviour", "nichemapr rules: critical maximum; burrow soil below CT_max - (CT_max - VT_max)/2 (C)"),
      NUMBER(shade_step_percent, "behaviour", "nichemapr rules: steps in which shade is added (delta_shade, %)")};
  return list;
}

#undef NUMBER
#undef FLAG
#undef TEXT
#undef NUMBERS

const Entry* find_entry(const std::string& key) {
  for (const Entry& entry : entries()) {
    if (entry.name == key) return &entry;
  }
  return nullptr;
}

}  // namespace

void set_parameter(Parameters& parameters, const std::string& key, const std::string& value) {
  const Entry* entry = find_entry(key);
  if (entry == nullptr) throw std::invalid_argument("unknown parameter: " + key);
  entry->set(parameters, key, value);
}

void read_parameter_file(const std::string& path, Parameters& parameters) {
  std::ifstream file(path);
  if (!file) throw std::runtime_error("cannot open parameter file: " + path);
  std::string line;
  int line_number = 0;
  while (std::getline(file, line)) {
    ++line_number;
    const size_t comment = line.find('#');
    if (comment != std::string::npos) line = line.substr(0, comment);
    line = trim(line);
    if (line.empty()) continue;
    const size_t equals = line.find('=');
    if (equals == std::string::npos) {
      throw std::runtime_error(path + ":" + std::to_string(line_number) + ": expected key = value");
    }
    set_parameter(parameters, trim(line.substr(0, equals)), trim(line.substr(equals + 1)));
  }
}

std::string describe_parameters(const Parameters& parameters) {
  std::ostringstream out;
  for (const Entry& entry : entries()) {
    out << entry.name << " = " << entry.get(parameters) << "\n";
  }
  return out.str();
}

std::string parameter_table(const Parameters& parameters) {
  std::ostringstream out;
  out << "name\tgroup\tdefault\tdescription\n";
  for (const Entry& entry : entries()) {
    out << entry.name << "\t" << entry.group << "\t" << entry.get(parameters) << "\t"
        << entry.description << "\n";
  }
  return out.str();
}

}  // namespace frog
