// R interface: the model compiled into R with Rcpp::sourceCpp (see R/tracy_model.R).
// Results are returned to R in memory; no files are written. This file is not part of
// the command-line program (the Makefile leaves it out).
//

// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>

#include <map>
#include <sstream>
#include <string>
#include <vector>

// sourceCpp compiles the .cpp file of every local header included (and of the headers
// those include), so these headers bring in the whole model
#include "../behaviour/behaviour.h"
#include "../body/geometry.h"
#include "../core/frog_model.h"
#include "../core/options.h"
#include "../core/simulation.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "../microhabitats/microhabitats.h"
#include "../numerics/ode_solver.h"
#include "../numerics/root_finding.h"
#include "../physics/air_properties.h"
#include "../physics/conduction.h"
#include "../physics/convection.h"
#include "../physics/evaporation.h"
#include "../physics/radiation.h"
#include "../physics/soil_water_uptake.h"
#include "../physics/surface_balance.h"
#include "../physiology/metabolism_respiration.h"
#include "../physiology/water_potential.h"

namespace {

std::vector<double> numbers_or_empty(const Rcpp::List& list, const char* name) {
  if (!list.containsElementNamed(name) || Rf_isNull(list[name])) return {};
  return Rcpp::as<std::vector<double>>(list[name]);
}

// a matrix with one row per hour and one column per soil node, as [node][hour]
std::vector<std::vector<double>> nodes_or_empty(const Rcpp::List& list, const char* name) {
  if (!list.containsElementNamed(name) || Rf_isNull(list[name])) return {};
  const Rcpp::NumericMatrix matrix = list[name];
  std::vector<std::vector<double>> nodes(matrix.ncol());
  for (int j = 0; j < matrix.ncol(); ++j) {
    nodes[j].resize(matrix.nrow());
    for (int i = 0; i < matrix.nrow(); ++i) nodes[j][i] = matrix(i, j);
  }
  return nodes;
}

frog::Microclimate microclimate_from_list(const Rcpp::List& list) {
  frog::Microclimate m;
  m.minimum_shade_percent = numbers_or_empty(list, "minimum_shade_percent");
  m.maximum_shade_percent = numbers_or_empty(list, "maximum_shade_percent");
  m.global_solar_W_m2 = numbers_or_empty(list, "global_solar_W_m2");
  m.zenith_angle_deg = numbers_or_empty(list, "zenith_angle_deg");
  m.elevation_m = Rcpp::as<double>(list["elevation_m"]);
  m.ground_reflectivity = Rcpp::as<double>(list["ground_reflectivity"]);
  m.diffuse_fraction = Rcpp::as<double>(list["diffuse_fraction"]);
  m.depths_cm = numbers_or_empty(list, "depths_cm");
  for (const char* side : {"open", "shaded"}) {
    const std::string prefix = std::string(side) + "_";
    frog::SurfaceWeather& weather = prefix == "open_" ? m.open : m.shaded;
    frog::SoilProfile& soil = prefix == "open_" ? m.open_soil : m.shaded_soil;
    weather.air_temperature_C = numbers_or_empty(list, (prefix + "air_temperature_C").c_str());
    weather.relative_humidity_percent = numbers_or_empty(list, (prefix + "relative_humidity_percent").c_str());
    weather.wind_speed_m_s = numbers_or_empty(list, (prefix + "wind_speed_m_s").c_str());
    weather.sky_temperature_C = numbers_or_empty(list, (prefix + "sky_temperature_C").c_str());
    soil.temperature_C = nodes_or_empty(list, (prefix + "soil_temperature_C").c_str());
    soil.air_relative_humidity_percent = nodes_or_empty(list, (prefix + "soil_air_relative_humidity_percent").c_str());
    soil.water_potential_J_kg = nodes_or_empty(list, (prefix + "soil_water_potential_J_kg").c_str());
    soil.thermal_conductivity_W_m_K = nodes_or_empty(list, (prefix + "soil_thermal_conductivity_W_m_K").c_str());
  }
  return m;
}

}  // namespace

// Runs the model. `parameters` is a named character vector of parameter values (as
// written by the command-line interface, e.g. "60" or "0.1, 0.2"); `environment` a named
// list of numeric columns (NULL in geometry mode), or `microclimate` (a list prepared by
// R/tracy_model.R from NicheMapR) for a transient run with behaviour. Returns
// list(output = <list of columns>, info = <named character vector>).
// [[Rcpp::export]]
Rcpp::List model_run_cpp(Rcpp::CharacterVector parameters, Rcpp::Nullable<Rcpp::List> environment,
                         Rcpp::Nullable<Rcpp::List> microclimate = R_NilValue) {
  try {
    frog::Parameters p;
    Rcpp::CharacterVector names = parameters.names();
    for (R_xlen_t i = 0; i < parameters.size(); ++i) {
      frog::set_parameter(p, Rcpp::as<std::string>(names[i]), Rcpp::as<std::string>(parameters[i]));
    }

    frog::SimulationResult result;
    if (!microclimate.isNull()) {
      result = frog::run_simulation(p, microclimate_from_list(Rcpp::List(microclimate.get())));
    } else if (environment.isNull()) {
      result = frog::run_simulation(p, nullptr);
    } else {
      Rcpp::List columns(environment.get());
      Rcpp::CharacterVector column_names = columns.names();
      std::map<std::string, std::vector<double>> data;
      for (R_xlen_t i = 0; i < columns.size(); ++i) {
        SEXP column = columns[i];
        if (!Rf_isNumeric(column) && !Rf_isLogical(column)) continue;  // dates, text: ignored
        data[Rcpp::as<std::string>(column_names[i])] = Rcpp::as<std::vector<double>>(column);
      }
      const frog::EnvironmentTable table(data, p.mode == "transient");
      result = frog::run_simulation(p, &table);
    }

    // rows -> columns
    Rcpp::List output(result.columns.size());
    for (size_t j = 0; j < result.columns.size(); ++j) {
      Rcpp::NumericVector values(result.rows.size());
      for (size_t i = 0; i < result.rows.size(); ++i) values[i] = result.rows[i][j];
      output[j] = values;
    }
    output.names() = Rcpp::wrap(result.columns);

    Rcpp::CharacterVector info(result.info.size());
    Rcpp::CharacterVector info_names(result.info.size());
    for (size_t i = 0; i < result.info.size(); ++i) {
      info[i] = result.info[i].second;
      info_names[i] = result.info[i].first;
    }
    info.names() = info_names;
    return Rcpp::List::create(Rcpp::Named("output") = output, Rcpp::Named("info") = info);
  } catch (const std::exception& error) {
    Rcpp::stop(std::string("ectophys: ") + error.what());
  }
}


// The environment table of a microhabitat ("surface", "retreat_open_<d>cm" or
// "retreat_shade_<d>cm") built from a microclimate (a list prepared by
// R/tracy_model.R from the output of NicheMapR). surface_node is the soil node of the
// substrate at the surface (0 = surface). Returns list(columns = <named list>,
// soil_node = <0-based node of the substrate>).
// [[Rcpp::export]]
Rcpp::List microhabitat_environment_cpp(Rcpp::List microclimate, std::string microhabitat,
                                        double shade_percent, int surface_node) {
  try {
    const frog::Microclimate climate = microclimate_from_list(microclimate);
    const frog::MicrohabitatPlace place =
        frog::parse_microhabitat(microhabitat, climate, static_cast<size_t>(surface_node));
    const auto columns = frog::microhabitat_environment(climate, place, shade_percent);
    Rcpp::List output(columns.size());
    Rcpp::CharacterVector names(columns.size());
    for (size_t j = 0; j < columns.size(); ++j) {
      output[j] = Rcpp::wrap(columns[j].second);
      names[j] = columns[j].first;
    }
    output.names() = names;
    return Rcpp::List::create(Rcpp::Named("columns") = output,
                              Rcpp::Named("soil_node") = static_cast<int>(place.node));
  } catch (const std::exception& error) {
    Rcpp::stop(std::string("ectophys: ") + error.what());
  }
}

// The options behaviour considers at one hour of a microclimate, for an animal with a
// given core temperature and body mass in a given place; returns list(options = <columns>,
// chosen = <row of the chosen option, 1-based>).
// [[Rcpp::export]]
Rcpp::List explain_behaviour_cpp(Rcpp::CharacterVector parameters, Rcpp::List microclimate, int hour,
                                 double core_temperature_C, double body_mass_kg, std::string microhabitat,
                                 double shade_percent, double time_since_contact_s) {
  try {
    frog::Parameters p;
    Rcpp::CharacterVector names = parameters.names();
    for (R_xlen_t i = 0; i < parameters.size(); ++i) {
      frog::set_parameter(p, Rcpp::as<std::string>(names[i]), Rcpp::as<std::string>(parameters[i]));
    }
    const frog::Microclimate climate = microclimate_from_list(microclimate);
    frog::PlaceConditions places(climate);
    const frog::FrogModel model(p, p.standard_mass_g);
    frog::Behaviour behaviour(p, model, places);
    frog::Place current;
    current.microhabitat = frog::parse_microhabitat(microhabitat, climate);
    current.shade_percent = shade_percent;
    current.posture = model.default_posture();
    std::vector<frog::Behaviour::Option> log;
    behaviour.log_options(&log);
    const std::vector<double>& times = places.times();
    if (hour < 0 || hour + 1 >= static_cast<int>(times.size())) Rcpp::stop("hour outside the microclimate");
    const frog::Place chosen = behaviour.choose(hour, times[hour], times[hour + 1], core_temperature_C,
                                                body_mass_kg, current, time_since_contact_s);
    const size_t n = log.size();
    Rcpp::CharacterVector place_name(n);
    Rcpp::NumericVector shade(n), orientation(n), water_conserving(n), temperature(n), hydration(n),
        thermal(n), hydric(n);
    int chosen_row = NA_INTEGER;
    for (size_t i = 0; i < n; ++i) {
      const frog::Behaviour::Option& o = log[i];
      const bool retreat = o.place.microhabitat.kind == frog::MicrohabitatKind::retreat;
      std::ostringstream label;
      if (retreat) {
        label << "retreat_" << (o.place.microhabitat.shaded_ground ? "shade_" : "open_")
              << climate.depths_cm[o.place.microhabitat.node] << "cm";
      } else {
        label << "surface";
      }
      place_name[i] = label.str();
      shade[i] = retreat ? NA_REAL : o.place.shade_percent;
      const frog::SunPosture s = o.place.posture.orientation;
      orientation[i] = s == frog::SunPosture::normal_to_sun ? 1 : s == frog::SunPosture::parallel_to_sun ? 2 : 0;
      water_conserving[i] = o.place.posture.water_conserving ? 1 : 0;
      temperature[i] = o.temperature_C;
      hydration[i] = o.hydration;
      thermal[i] = o.thermal_shortfall;
      hydric[i] = o.hydric_shortfall;
      if (frog::same_place(o.place, chosen)) chosen_row = static_cast<int>(i) + 1;
    }
    Rcpp::List options = Rcpp::List::create(
        Rcpp::Named("microhabitat") = place_name, Rcpp::Named("shade_percent") = shade,
        Rcpp::Named("sun_orientation") = orientation, Rcpp::Named("water_conserving_posture") = water_conserving,
        Rcpp::Named("predicted_temperature_C") = temperature, Rcpp::Named("predicted_hydration") = hydration,
        Rcpp::Named("thermal_shortfall_C") = thermal, Rcpp::Named("hydric_shortfall") = hydric);
    return Rcpp::List::create(Rcpp::Named("options") = options, Rcpp::Named("chosen") = chosen_row);
  } catch (const std::exception& error) {
    Rcpp::stop(std::string("ectophys: ") + error.what());
  }
}

// Every parameter with its group, default and description.
// [[Rcpp::export]]
Rcpp::DataFrame model_parameter_table_cpp() {
  std::istringstream table(frog::parameter_table(frog::Parameters()));
  std::string line;
  std::getline(table, line);  // header
  std::vector<std::string> name, group, value, description;
  while (std::getline(table, line)) {
    std::istringstream fields(line);
    std::string a, b, c, d;
    std::getline(fields, a, '\t');
    std::getline(fields, b, '\t');
    std::getline(fields, c, '\t');
    std::getline(fields, d);
    name.push_back(a);
    group.push_back(b);
    value.push_back(c);
    description.push_back(d);
  }
  return Rcpp::DataFrame::create(Rcpp::Named("name") = name, Rcpp::Named("group") = group,
                                 Rcpp::Named("default") = value,
                                 Rcpp::Named("description") = description,
                                 Rcpp::Named("stringsAsFactors") = false);
}
