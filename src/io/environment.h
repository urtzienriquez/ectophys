// Environmental conditions (Tracy's independent variables, Table 2), read from a CSV
// file with one row per time (transient mode) or per case (steady-state modes).
//
// Columns (header names), SI units. Required: temperature_air_C,
// humidity_air_percent, wind_speed_m_s, and time_s in transient mode.
// Optional (default). The substrate is what the ventral surface touches and the soil is
// what the skin takes water from: in water (from a microclimate) both are the water, at its
// temperature and conductivity and at the potential of free water, 0.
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
//   standard_mass_g, hydration: per-row values in mode steady_state (without the
//                                  DEB model), mode given and core_from_skin() (NA = parameters)
//   temperature_skin_C             core_from_skin(): the measured skin temperature
//   temperature_water_C            in water (microhabitat "water"): the water temperature
//                                  where the animal is (NA = out of water)
//   water_depth_fraction           in water: where the animal is, 0 at the surface (partly
//                                  emerged, submerged_fraction) to 1 at the bottom (0)
//   submersion_depth_m             in water: the depth of the animal below the water
//                                  surface, m (NA; from a microclimate, water_depth_fraction
//                                  times the pond depth), for water_light = attenuated
//   deb_X                          the food density of the hour (energy budget; NA = the
//                                  condition of the place, deb_X_surface, ..., or deb_X)
//   rainfall_mm, dew_mm_h          the rain of the hour (mm) and the dew fall (mm/h), for
//                                  the water to drink of drinking_water rain and dew (NA)
//   drinking_water_available       the water to drink, 0-1 (drinking_water given; NA). In a
//                                  run it is that of the hour where the animal is
//                                  (physiology/drinking.h): it holds over the hour that
//                                  starts at the row, and is not interpolated
//   temperature_core_C, foraging   mode given: the body temperature, and whether the animal
//                                  forages (1) or not (0) until the next row (1); with the
//                                  DEB model alone the weather columns are not needed

#ifndef ECTOPHYS_IO_ENVIRONMENT_H
#define ECTOPHYS_IO_ENVIRONMENT_H

#include <map>
#include <string>
#include <utility>
#include <vector>

namespace ectophys
{

struct Conditions
{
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
    double water_depth_fraction; // in water: 0 at the surface, 1 at the bottom
    double submersion_depth_m;   // in water: the depth below the water surface (NaN = not known)
    // the food density of the hour where the animal is (the energy budget); missing (NaN)
    // = the environment conditions deb_X_surface, deb_X_retreat, deb_X_water or deb_X
    double deb_X;
    // drinking (physiology/drinking.h): the rain and dew of the hour, and the water to drink
    // where the animal is (0-1)
    double rainfall_mm;
    double dew_mm_h;
    double drinking_water_available;
    // the day of the year (1-365, column doy; NaN = not given): the breeding season of the
    // energy budget
    double day_of_year;
    // mode given: the body temperature, and whether the animal forages (1) or not (0)
    double temperature_core_C;
    double foraging;
};

// Where a time falls in a list of increasing times: before or at the first (row 0), at or
// after the last (the last row), or between rows upper - 1 and upper (upper is the first
// row at or after the time).
struct TimeInterval
{
    enum class Position
    {
        first_row,
        between,
        last_row
    };
    size_t upper;
    Position position;
};
TimeInterval find_time_interval(const std::vector<double> &times, double time_s);

// Linear interpolation between two rows (missing and infinite values are not
// interpolated: the nearer row is used), at time_s.
Conditions interpolate_conditions(const Conditions &a, const Conditions &b, double time_s);

// The conditions of one row given as (column name, value) pairs; columns not given or NaN
// take their defaults, as in the table.
Conditions conditions_from_row(const std::vector<std::pair<const char *, double>> &row);

// The environment of a run as a table: one row of conditions per time, and the times
// again, contiguous for the search of conditions_at().
struct EnvironmentTable
{
    std::vector<Conditions> rows;
    std::vector<double> times;
};
// from a CSV file; needs_weather = false: the air temperature, humidity and wind are not
// required (mode given)
EnvironmentTable read_environment_table(const std::string &csv_path, bool needs_time, bool needs_weather = true);
// from named columns in memory (used by the R interface); same names and defaults
EnvironmentTable environment_table(const std::map<std::string, std::vector<double>> &columns, bool needs_time,
                                   bool needs_weather = true);
// Linear interpolation in time (transient mode); outside the table the end rows are used.
Conditions conditions_at(const EnvironmentTable &table, double time_s);

} // namespace ectophys

#endif
