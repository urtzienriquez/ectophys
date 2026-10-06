// Environmental conditions (Tracy's independent variables, Table 2), read from a CSV
// file with one row per time (transient mode) or per case (steady-state modes).
//
// Columns (header names), SI units. Required: temperature_air_C,
// humidity_air_percent, wind_speed_m_s, and time_s in transient mode.
// Optional (default):
//   temperature_substrate_C        T_v (air temperature)
//   pressure_Pa                    (101325)
//   radiation_absorbed_W_m2        Q_abs per unit radiating area, as in Tracy's Tables
//                                  4, 5 and 7 (NA = compute Eq. 5 from the components)
//   solar_direct_W_m2              S, beam on a surface normal to the sun (0)
//   solar_scattered_W_m2           s, diffuse sky solar on a horizontal surface (0)
//   zenith_deg                     z, for the silhouette area of Eq. 11 (90)
//   longwave_sky_W_m2              R_s (NA = Brunt equation from air temperature and humidity)
//   longwave_ground_W_m2           R_g (NA = black body at the substrate temperature)
//   ground_reflectivity            r (0.2)
//   cover_fraction                 fraction of the sky hidden by cover; the cover radiates
//                                  as a black body at air temperature (0)
//   cover_transmissivity           t, fraction of S + s transmitted by the cover (0)
//   soil_water_potential_J_kg      Psi_soil (NA = no liquid exchange with the soil)
//   soil_conductivity_kg_s_m3      k_soil (NA = from the soil_hydraulics parameters;
//                                  Inf = soil never limits uptake)
//   soil_diffusivity_m2_s          D (NA = from the soil_hydraulics parameters;
//                                  0 = equilibrium flux of Eq. 2, no transient term)
//   soil_contact_start_s           start of contact with the current soil (start of run;
//                                  in steady_state mode the contact time is time_s minus
//                                  this, or infinite when it is NA)
//   substrate_conductivity_W_m_K   thermal conductivity of the substrate, used by
//                                  conduction = uniform_heat_generation (NA =
//                                  parameter substrate_conductivity_W_m_K)
//   standard_mass_g, hydration, temperature_skin_C: per-row overrides used by
//                                  the steady_state and core_from_skin modes (NA = unused)
//   temperature_water_C            in water (microhabitat "water"): the water temperature
//                                  (NA = out of water)

#ifndef ECTOPHYS_IO_ENVIRONMENT_H
#define ECTOPHYS_IO_ENVIRONMENT_H

#include <map>
#include <string>
#include <utility>
#include <vector>

namespace ectophys {

struct Conditions {
  double time_s;
  double temperature_air_C;
  double humidity_air_percent;
  double wind_speed_m_s;
  double temperature_substrate_C;
  double pressure_Pa;
  double radiation_absorbed_W_m2;
  double solar_direct_W_m2;
  double solar_scattered_W_m2;
  double zenith_deg;
  double longwave_sky_W_m2;
  double longwave_ground_W_m2;
  double ground_reflectivity;
  double cover_fraction;
  double cover_transmissivity;
  double soil_water_potential_J_kg;
  double soil_conductivity_kg_s_m3;
  double soil_diffusivity_m2_s;
  double soil_contact_start_s;
  double substrate_conductivity_W_m_K;
  double standard_mass_g;
  double hydration;
  double temperature_skin_C;
  // in water (microhabitat "water"): the water temperature; missing (NaN) out of water
  double temperature_water_C;
};

// Where a time falls in a list of increasing times: before or at the first (row 0), at or
// after the last (the last row), or between rows upper - 1 and upper (upper is the first
// row at or after the time).
struct TimeInterval {
  enum class Position { first_row, between, last_row };
  size_t upper;
  Position position;
};
TimeInterval find_time_interval(const std::vector<double>& times, double time_s);

// Linear interpolation between two rows (missing and infinite values are not
// interpolated: the nearer row is used), at time_s.
Conditions interpolate_conditions(const Conditions& a, const Conditions& b, double time_s);

// The conditions of one row given as (column name, value) pairs; columns not given or NaN
// take their defaults, as in the table.
Conditions conditions_from_row(const std::vector<std::pair<const char*, double>>& row);

class EnvironmentTable {
 public:
  EnvironmentTable(const std::string& csv_path, bool needs_time);
  // from named columns in memory (used by the R interface); same names and defaults
  EnvironmentTable(const std::map<std::string, std::vector<double>>& columns, bool needs_time);
  size_t rows() const { return rows_.size(); }
  const Conditions& row(size_t i) const { return rows_[i]; }
  // Linear interpolation in time (transient mode); outside the table the end rows are used.
  Conditions at(double time_s) const;
  std::vector<double> times() const;

 private:
  void build(const std::map<std::string, std::vector<double>>& columns, bool needs_time);
  std::vector<Conditions> rows_;
  std::vector<double> times_;  // time_s of every row, contiguous for the search in at()
};

}  // namespace ectophys

#endif
