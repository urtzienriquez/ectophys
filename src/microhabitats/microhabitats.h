// The places an animal can be at a site, and their environment, built from the hourly
// microclimate of NicheMapR (micro_global and the other micro_* functions):
//   surface                the soil surface at any shade between the minimum and maximum
//                          shade of the microclimate: air, wind, sky, soil surface and soil
//                          water are interpolated between the minimum- and maximum-shade
//                          outputs, as NicheMapR does, and the solar radiation is reduced by
//                          the shade
//   retreat_open_<d>cm     a retreat (burrow) at the soil node of depth d cm under open
//   retreat_shade_<d>cm    ground (minimum shade) or under shaded ground (maximum shade): air
//                          and substrate at the soil temperature of the node, the humidity of
//                          the soil air, still air, and the thermal radiation of the
//                          surrounding soil (no sun)
// Each function returns the environment of one hour (one row of the environment table),
// so that the same code builds whole tables and the environment of the hour chosen by
// behaviour.

#ifndef ECTOPHYS_MICROHABITATS_MICROHABITATS_H
#define ECTOPHYS_MICROHABITATS_MICROHABITATS_H

#include <string>
#include <utility>
#include <vector>

#include "../io/environment.h"

namespace frog {

// Hourly conditions above the surface at one shade level (NicheMapR metout or shadmet).
struct SurfaceWeather {
  std::vector<double> air_temperature_C;          // TALOC
  std::vector<double> relative_humidity_percent;  // RHLOC
  std::vector<double> wind_speed_m_s;             // VLOC
  std::vector<double> sky_temperature_C;          // TSKYC
};

// Hourly soil profile under one shade level, [node][hour] (NicheMapR soil, humid, soilpot,
// tcond or their shaded versions). Water potential and conductivity may be empty.
struct SoilProfile {
  std::vector<std::vector<double>> temperature_C;
  std::vector<std::vector<double>> air_relative_humidity_percent;
  std::vector<std::vector<double>> water_potential_J_kg;
  std::vector<std::vector<double>> thermal_conductivity_W_m_K;
};

struct Microclimate {
  std::vector<double> minimum_shade_percent;  // per hour
  std::vector<double> maximum_shade_percent;  // per hour
  std::vector<double> global_solar_W_m2;      // SOLR, unshaded horizontal plane
  std::vector<double> zenith_angle_deg;       // ZEN
  double elevation_m = 0.0;
  double ground_reflectivity = 0.2;
  double diffuse_fraction = 0.15;             // of the global solar radiation
  std::vector<double> depths_cm;              // of the soil nodes
  SurfaceWeather open, shaded;                // shaded is empty without a shade run
  SoilProfile open_soil, shaded_soil;
  size_t hours() const { return global_solar_W_m2.size(); }
};

enum class MicrohabitatKind { surface, retreat };

struct MicrohabitatPlace {
  MicrohabitatKind kind = MicrohabitatKind::surface;
  size_t node = 0;            // soil node: of the substrate at the surface, of the retreat
  bool shaded_ground = false; // retreats: under the maximum shade
};
// "surface" (with the substrate at soil node `surface_node`, 0 = the surface) or
// "retreat_open_<d>cm" / "retreat_shade_<d>cm" for a depth d of the microclimate.
MicrohabitatPlace parse_microhabitat(const std::string& name, const Microclimate& climate,
                                     size_t surface_node = 0);

// One environment row: column names and values, in the order of the environment table.
using EnvironmentRow = std::vector<std::pair<const char*, double>>;
EnvironmentRow surface_row(const Microclimate& climate, size_t hour, double shade_percent,
                           size_t substrate_node);
EnvironmentRow retreat_row(const Microclimate& climate, size_t hour, size_t node,
                           bool shaded_ground);

// The whole environment table (columns by name, in order) of a place; shade_percent is
// used at the surface only.
std::vector<std::pair<std::string, std::vector<double>>> microhabitat_environment(
    const Microclimate& climate, const MicrohabitatPlace& place, double shade_percent);

// The conditions of a place through time, interpolated between the hourly rows as the
// environment table does (io/environment.h). at() keeps the rows of the two most recent
// hour intervals, because the integrator asks for the same hour many times; conditions_at()
// computes them every time (for predictions of other places).
class PlaceConditions {
 public:
  explicit PlaceConditions(const Microclimate& climate);
  const std::vector<double>& times() const { return times_; }
  const Microclimate& climate() const { return climate_; }
  Conditions at(const MicrohabitatPlace& place, double shade_percent, double time_s);
  Conditions conditions_at(const MicrohabitatPlace& place, double shade_percent, double time_s) const;
  Conditions row(const MicrohabitatPlace& place, double shade_percent, size_t hour) const;

 private:
  struct Interval {
    bool valid = false;
    MicrohabitatPlace place;
    double shade_percent = 0.0;
    size_t upper = 0;
    Conditions start, end;
  };
  const Microclimate& climate_;
  std::vector<double> times_;
  Interval recent_[2];
  int next_ = 0;
};

}  // namespace frog

#endif
