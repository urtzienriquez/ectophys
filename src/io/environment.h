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

#include "../core/types.h"

#include <map>
#include <string>
#include <vector>

struct Conditions
{
    f64 time_s;
    f64 temperature_air_C;
    f64 humidity_air_percent;
    f64 wind_speed_m_s;
    f64 temperature_substrate_C;
    f64 pressure_Pa;
    f64 radiation_absorbed_W_m2;
    f64 solar_direct_W_m2;
    f64 solar_scattered_W_m2;
    f64 zenith_deg;
    f64 longwave_sky_W_m2;
    f64 longwave_ground_W_m2;
    f64 ground_reflectivity;
    f64 cover_fraction;
    f64 cover_transmissivity;
    f64 soil_water_potential_J_kg;
    f64 soil_conductivity_kg_s_m3;
    f64 soil_diffusivity_m2_s;
    f64 soil_contact_start_s;
    f64 substrate_conductivity_W_m_K;
    f64 standard_mass_g;
    f64 hydration;
    f64 temperature_skin_C;
    // in water (microhabitat "water"): the water temperature; missing (NaN) out of water
    f64 temperature_water_C;
    f64 water_depth_fraction; // in water: 0 at the surface, 1 at the bottom
    f64 submersion_depth_m;   // in water: the depth below the water surface (NaN = not known)
    // the food density of the hour where the animal is (the energy budget); missing (NaN)
    // = the environment conditions deb_X_surface, deb_X_retreat, deb_X_water or deb_X
    f64 deb_X;
    // drinking (physiology/drinking.h): the rain and dew of the hour, and the water to drink
    // where the animal is (0-1)
    f64 rainfall_mm;
    f64 dew_mm_h;
    f64 drinking_water_available;
    // the day of the year (1-365, column doy; NaN = not given): the breeding season of the
    // energy budget
    f64 day_of_year;
    // mode given: the body temperature, and whether the animal forages (1) or not (0)
    f64 temperature_core_C;
    f64 foraging;
};

// Where a time falls in a list of increasing times: before or at the first (row 0), at or
// after the last (the last row), or between rows upper - 1 and upper (upper is the first
// row at or after the time).
enum TimePosition : u32
{
    TimePosition_first_row,
    TimePosition_between,
    TimePosition_last_row,
    TimePosition_count
};
struct TimeInterval
{
    u64 upper;
    TimePosition position;
};
static TimeInterval find_time_interval(const std::vector<f64> *times, f64 time_s);

// Linear interpolation between two rows (missing and infinite values are not
// interpolated: the nearer row is used), at time_s.
static Conditions interpolate_conditions(const Conditions *a, const Conditions *b, f64 time_s);

// A value of an environment row, by the name of its column.
struct NamedValue
{
    const char *name;
    f64 value;
};
// A value of an environment row: the name of its column and the member of Conditions it sets,
// written once with COLUMN(member) (the column doy is the member day_of_year).
struct RowValue
{
    const char *name;
    f64 Conditions::*member;
    f64 value;
};
#define COLUMN(member) #member, &Conditions::member
// The conditions of one row; columns not given or NaN take their defaults, as in the table.
static Conditions conditions_from_row(const std::vector<RowValue> *row);

// The environment of a run as a table: one row of conditions per time, and the times
// again, contiguous for the search of conditions_at().
struct EnvironmentTable
{
    std::vector<Conditions> rows;
    std::vector<f64> times;
};
// from a CSV file; needs_weather = false: the air temperature, humidity and wind are not
// required (mode given)
inline EnvironmentTable read_environment_table(const char *csv_path_text, bool needs_time, bool needs_weather);
// from named columns in memory (used by the R interface); same names and defaults
static EnvironmentTable environment_table(const std::map<std::string, std::vector<f64>> *columns, bool needs_time,
                                          bool needs_weather);
// Linear interpolation in time (transient mode); outside the table the end rows are used.
static Conditions conditions_at(const EnvironmentTable *table, f64 time_s);

#endif
