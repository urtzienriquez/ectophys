#include "microhabitats.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "../physics/air_properties.h"
#include "../physics/constants.h"

namespace ectophys {

namespace {

// black-body radiation, sigma T^4 (W/m2)
double blackbody_W_m2(double temperature_C) {
  return stefan_boltzmann_constant * std::pow(temperature_C + kelvin_offset, 4.0);
}

bool has(const std::vector<double>& values) { return !values.empty(); }
bool has(const std::vector<std::vector<double>>& values, size_t node) {
  return node < values.size() && !values[node].empty();
}

const SoilProfile& soil_under(const Microclimate& climate, bool shaded_ground) {
  if (!shaded_ground) return climate.open_soil;
  if (climate.shaded_soil.temperature_C.empty()) {
    throw std::invalid_argument("a retreat under shaded ground needs a microclimate run with shade");
  }
  return climate.shaded_soil;
}

}  // namespace

Microhabitat parse_microhabitat(const std::string& name, const Microclimate& climate,
                                     size_t surface_node) {
  Microhabitat place;
  if (name == "surface") {
    place.kind = MicrohabitatKind::surface;
    place.node = surface_node;
    return place;
  }
  if (name == "water") {
    if (climate.temperature_water_C.empty()) {
      throw std::invalid_argument("microhabitat water needs the water temperature in the microclimate");
    }
    place.kind = MicrohabitatKind::water;
    place.node = 0;
    return place;
  }
  const std::string open = "retreat_open_", shade = "retreat_shade_";
  const bool is_open = name.compare(0, open.size(), open) == 0;
  const bool is_shade = name.compare(0, shade.size(), shade) == 0;
  const size_t length = name.size();
  if ((is_open || is_shade) && length > 2 && name.compare(length - 2, 2, "cm") == 0) {
    const size_t start = is_open ? open.size() : shade.size();
    const double depth = std::stod(name.substr(start, length - 2 - start));
    for (size_t node = 0; node < climate.depths_cm.size(); ++node) {
      if (std::fabs(climate.depths_cm[node] - depth) < 1e-9) {
        place.kind = MicrohabitatKind::retreat;
        place.node = node;
        place.shaded_ground = is_shade;
        return place;
      }
    }
    throw std::invalid_argument("microhabitat " + name + ": no soil node at that depth");
  }
  throw std::invalid_argument("microhabitat must be surface, water, retreat_open_<depth>cm or "
                              "retreat_shade_<depth>cm, not " + name);
}

EnvironmentRow surface_row(const Microclimate& m, size_t i, double shade, size_t node) {
  const double minimum = m.shade_min_percent[i], maximum = m.shade_max_percent[i];
  if (shade < minimum - 1e-9 || shade > maximum + 1e-9) {
    throw std::invalid_argument("shade must be between the microclimate's minimum and maximum shade");
  }
  // weight of the minimum-shade outputs: w = (s_max - s) / (s_max - s_min); every
  // variable x is interpolated linearly, x = w x_open + (1 - w) x_shaded (as NicheMapR)
  const double weight = maximum > minimum ? (maximum - shade) / (maximum - minimum) : 1.0;
  auto mix = [&](const std::vector<double>& open, const std::vector<double>& shaded) {
    return has(shaded) ? weight * open[i] + (1.0 - weight) * shaded[i] : open[i];
  };
  auto mix_soil = [&](const std::vector<std::vector<double>>& open,
                      const std::vector<std::vector<double>>& shaded) {
    return has(shaded, node) ? weight * open[node][i] + (1.0 - weight) * shaded[node][i]
                             : open[node][i];
  };
  // global radiation split into the direct beam on a surface normal to the sun,
  // S = SOLR (1 - d) / cos(z) (at most 1367 W/m2, zero with the sun at or below the
  // horizon), and scattered skylight, s = SOLR d; both reduced by the shade, x (1 - s/100);
  // the sky radiates as a black body at the sky temperature, sigma T_sky^4
  const double zenith = std::min(m.zenith_deg[i], 90.0);
  const double cos_zenith = std::cos(zenith * pi / 180.0);
  const double solar = m.solar_global_W_m2[i];
  const double direct_normal = zenith < 90.0 && cos_zenith > 0.0 ? solar * (1.0 - m.diffuse_fraction) / cos_zenith : 0.0;
  const double open_sky = 1.0 - shade / 100.0;

  EnvironmentRow row = {
      {"time_s", static_cast<double>(i) * 3600.0},
      {"temperature_air_C", mix(m.open.temperature_air_C, m.shaded.temperature_air_C)},
      {"humidity_air_percent",
       std::min(std::max(mix(m.open.humidity_air_percent, m.shaded.humidity_air_percent), 0.0), 100.0)},
      {"wind_speed_m_s", std::max(mix(m.open.wind_speed_m_s, m.shaded.wind_speed_m_s), 0.01)},
      {"temperature_substrate_C", mix_soil(m.open_soil.temperature_C, m.shaded_soil.temperature_C)},
      {"pressure_Pa", pressure_at_elevation(m.elevation_m)},
      {"solar_direct_W_m2", std::min(direct_normal, 1367.0) * open_sky},
      {"solar_scattered_W_m2", solar * m.diffuse_fraction * open_sky},
      {"zenith_deg", zenith},
      {"longwave_sky_W_m2", blackbody_W_m2(mix(m.open.temperature_sky_C, m.shaded.temperature_sky_C))},
      {"ground_reflectivity", m.ground_reflectivity}};
  if (has(m.open_soil.water_potential_J_kg, node)) {
    row.push_back({"soil_water_potential_J_kg",
                   mix_soil(m.open_soil.water_potential_J_kg, m.shaded_soil.water_potential_J_kg)});
  }
  if (has(m.open_soil.thermal_conductivity_W_m_K, node)) {
    row.push_back({"substrate_conductivity_W_m_K",
                   mix_soil(m.open_soil.thermal_conductivity_W_m_K, m.shaded_soil.thermal_conductivity_W_m_K)});
  }
  return row;
}

EnvironmentRow retreat_row(const Microclimate& m, size_t i, size_t node, bool shaded_ground) {
  const SoilProfile& soil = soil_under(m, shaded_ground);
  const double temperature = soil.temperature_C[node][i];
  const double soil_radiation = blackbody_W_m2(temperature);
  const double humidity = has(soil.air_humidity_percent, node)
                              ? std::min(std::max(soil.air_humidity_percent[node][i], 0.0), 100.0)
                              : 100.0;
  EnvironmentRow row = {
      {"time_s", static_cast<double>(i) * 3600.0},
      {"temperature_air_C", temperature},
      {"humidity_air_percent", humidity},
      {"wind_speed_m_s", 0.01},  // still air (the minimum wind speed at the surface)
      {"temperature_substrate_C", temperature},
      {"pressure_Pa", pressure_at_elevation(m.elevation_m)},
      {"solar_direct_W_m2", 0.0},
      {"solar_scattered_W_m2", 0.0},
      {"zenith_deg", 90.0},
      {"longwave_sky_W_m2", soil_radiation},  // enclosed by soil at its temperature
      {"longwave_ground_W_m2", soil_radiation},
      {"ground_reflectivity", m.ground_reflectivity}};
  if (has(soil.water_potential_J_kg, node)) {
    row.push_back({"soil_water_potential_J_kg", soil.water_potential_J_kg[node][i]});
  }
  if (has(soil.thermal_conductivity_W_m_K, node)) {
    row.push_back({"substrate_conductivity_W_m_K", soil.thermal_conductivity_W_m_K[node][i]});
  }
  return row;
}

EnvironmentRow water_row(const Microclimate& m, size_t i) {
  if (m.temperature_water_C.size() != m.hours()) {
    throw std::invalid_argument("the microclimate has no water temperature for every hour");
  }
  const double water = m.temperature_water_C[i];
  // above the water: the air, sky and sun of the surface at minimum shade
  EnvironmentRow row = surface_row(m, i, m.shade_min_percent[i], 0);
  for (auto& value : row) {
    const std::string name = value.first;
    if (name == "temperature_substrate_C") value.second = water;  // the bottom and the water around
    if (name == "soil_water_potential_J_kg") value.second = 0.0;  // free water
    if (name == "substrate_conductivity_W_m_K") value.second = 0.6;
  }
  bool has_potential = false, has_conductivity = false;
  for (const auto& value : row) {
    has_potential = has_potential || std::string(value.first) == "soil_water_potential_J_kg";
    has_conductivity = has_conductivity || std::string(value.first) == "substrate_conductivity_W_m_K";
  }
  if (!has_potential) row.push_back({"soil_water_potential_J_kg", 0.0});
  if (!has_conductivity) row.push_back({"substrate_conductivity_W_m_K", 0.6});  // water, W / (m K)
  row.push_back({"temperature_water_C", water});
  return row;
}

static EnvironmentRow place_row(const Microclimate& m, const Microhabitat& place, double shade_percent, size_t i) {
  switch (place.kind) {
    case MicrohabitatKind::surface: return surface_row(m, i, shade_percent, place.node);
    case MicrohabitatKind::retreat: return retreat_row(m, i, place.node, place.shaded_ground);
    case MicrohabitatKind::water: return water_row(m, i);
  }
  throw std::logic_error("unknown microhabitat");
}

std::vector<std::pair<std::string, std::vector<double>>> microhabitat_environment(
    const Microclimate& climate, const Microhabitat& place, double shade_percent) {
  std::vector<std::pair<std::string, std::vector<double>>> columns;
  for (size_t i = 0; i < climate.hours(); ++i) {
    const EnvironmentRow row = place_row(climate, place, shade_percent, i);
    if (i == 0) {
      for (const auto& value : row) columns.push_back({value.first, {}});
    }
    for (size_t j = 0; j < row.size(); ++j) columns[j].second.push_back(row[j].second);
  }
  return columns;
}

PlaceConditions::PlaceConditions(const Microclimate& climate) : climate_(climate) {
  for (size_t i = 0; i < climate.hours(); ++i) times_.push_back(static_cast<double>(i) * 3600.0);
}

Conditions PlaceConditions::row(const Microhabitat& place, double shade_percent, size_t hour) const {
  return conditions_from_row(place_row(climate_, place, shade_percent, hour));
}

Conditions PlaceConditions::conditions_at(const Microhabitat& place, double shade_percent,
                                          double time_s) const {
  const TimeInterval interval = find_time_interval(times_, time_s);
  if (interval.position != TimeInterval::Position::between) return row(place, shade_percent, interval.upper);
  return interpolate_conditions(row(place, shade_percent, interval.upper - 1),
                                row(place, shade_percent, interval.upper), time_s);
}

Conditions PlaceConditions::at(const Microhabitat& place, double shade_percent, double time_s) {
  const TimeInterval interval = find_time_interval(times_, time_s);
  if (interval.position != TimeInterval::Position::between) return row(place, shade_percent, interval.upper);
  auto same = [&](const Interval& kept) {
    return kept.valid && kept.upper == interval.upper && kept.place.kind == place.kind &&
           kept.place.node == place.node && kept.place.shaded_ground == place.shaded_ground &&
           (place.kind != MicrohabitatKind::surface || kept.shade_percent == shade_percent);
  };
  for (const Interval& kept : recent_) {
    if (same(kept)) return interpolate_conditions(kept.start, kept.end, time_s);
  }
  Interval& kept = recent_[next_];
  next_ = 1 - next_;
  kept.valid = true;
  kept.place = place;
  kept.shade_percent = shade_percent;
  kept.upper = interval.upper;
  kept.start = row(place, shade_percent, interval.upper - 1);
  kept.end = row(place, shade_percent, interval.upper);
  return interpolate_conditions(kept.start, kept.end, time_s);
}

}  // namespace ectophys
