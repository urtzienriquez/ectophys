#include "microhabitats.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "../physics/air_properties.h"
#include "../physics/constants.h"

namespace frog {

namespace {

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

MicrohabitatPlace parse_microhabitat(const std::string& name, const Microclimate& climate,
                                     size_t surface_node) {
  MicrohabitatPlace place;
  if (name == "surface") {
    place.kind = MicrohabitatKind::surface;
    place.node = surface_node;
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
  throw std::invalid_argument("microhabitat must be surface, retreat_open_<depth>cm or "
                              "retreat_shade_<depth>cm, not " + name);
}

EnvironmentRow surface_row(const Microclimate& m, size_t i, double shade, size_t node) {
  const double minimum = m.minimum_shade_percent[i], maximum = m.maximum_shade_percent[i];
  if (shade < minimum - 1e-9 || shade > maximum + 1e-9) {
    throw std::invalid_argument("shade must be between the microclimate's minimum and maximum shade");
  }
  // weight of the minimum-shade outputs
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
  // horizon, as NicheMapR SOLAR.f), and scattered skylight, s = SOLR d
  const double zenith = std::min(m.zenith_angle_deg[i], 90.0);
  const double cos_zenith = std::cos(zenith * pi / 180.0);
  const double solar = m.global_solar_W_m2[i];
  const double direct_normal = zenith < 90.0 && cos_zenith > 0.0 ? solar * (1.0 - m.diffuse_fraction) / cos_zenith : 0.0;
  const double open_sky = 1.0 - shade / 100.0;

  EnvironmentRow row = {
      {"time_s", static_cast<double>(i) * 3600.0},
      {"air_temperature_C", mix(m.open.air_temperature_C, m.shaded.air_temperature_C)},
      {"relative_humidity_percent",
       std::min(std::max(mix(m.open.relative_humidity_percent, m.shaded.relative_humidity_percent), 0.0), 100.0)},
      {"wind_speed_m_s", std::max(mix(m.open.wind_speed_m_s, m.shaded.wind_speed_m_s), 0.01)},
      {"substrate_temperature_C", mix_soil(m.open_soil.temperature_C, m.shaded_soil.temperature_C)},
      {"pressure_Pa", pressure_at_elevation(m.elevation_m)},
      {"direct_solar_W_m2", std::min(direct_normal, 1367.0) * open_sky},
      {"scattered_solar_W_m2", solar * m.diffuse_fraction * open_sky},
      {"zenith_angle_deg", zenith},
      {"sky_longwave_W_m2", blackbody_W_m2(mix(m.open.sky_temperature_C, m.shaded.sky_temperature_C))},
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
  const double humidity = has(soil.air_relative_humidity_percent, node)
                              ? std::min(std::max(soil.air_relative_humidity_percent[node][i], 0.0), 100.0)
                              : 100.0;
  EnvironmentRow row = {
      {"time_s", static_cast<double>(i) * 3600.0},
      {"air_temperature_C", temperature},
      {"relative_humidity_percent", humidity},
      {"wind_speed_m_s", 0.01},  // still air (the minimum wind speed at the surface)
      {"substrate_temperature_C", temperature},
      {"pressure_Pa", pressure_at_elevation(m.elevation_m)},
      {"direct_solar_W_m2", 0.0},
      {"scattered_solar_W_m2", 0.0},
      {"zenith_angle_deg", 90.0},
      {"sky_longwave_W_m2", soil_radiation},  // enclosed by soil at its temperature
      {"ground_longwave_W_m2", soil_radiation},
      {"ground_reflectivity", m.ground_reflectivity}};
  if (has(soil.water_potential_J_kg, node)) {
    row.push_back({"soil_water_potential_J_kg", soil.water_potential_J_kg[node][i]});
  }
  if (has(soil.thermal_conductivity_W_m_K, node)) {
    row.push_back({"substrate_conductivity_W_m_K", soil.thermal_conductivity_W_m_K[node][i]});
  }
  return row;
}

std::vector<std::pair<std::string, std::vector<double>>> microhabitat_environment(
    const Microclimate& climate, const MicrohabitatPlace& place, double shade_percent) {
  std::vector<std::pair<std::string, std::vector<double>>> columns;
  for (size_t i = 0; i < climate.hours(); ++i) {
    const EnvironmentRow row =
        place.kind == MicrohabitatKind::surface
            ? surface_row(climate, i, shade_percent, place.node)
            : retreat_row(climate, i, place.node, place.shaded_ground);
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

Conditions PlaceConditions::row(const MicrohabitatPlace& place, double shade_percent, size_t hour) const {
  return conditions_from_row(place.kind == MicrohabitatKind::surface
                                 ? surface_row(climate_, hour, shade_percent, place.node)
                                 : retreat_row(climate_, hour, place.node, place.shaded_ground));
}

Conditions PlaceConditions::conditions_at(const MicrohabitatPlace& place, double shade_percent,
                                          double time_s) const {
  const TimeInterval interval = find_time_interval(times_, time_s);
  if (interval.position != TimeInterval::Position::between) return row(place, shade_percent, interval.upper);
  return interpolate_conditions(row(place, shade_percent, interval.upper - 1),
                                row(place, shade_percent, interval.upper), time_s);
}

Conditions PlaceConditions::at(const MicrohabitatPlace& place, double shade_percent, double time_s) {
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

}  // namespace frog
