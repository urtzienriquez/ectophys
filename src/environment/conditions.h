// Environmental conditions (Tracy's independent variables, Table 2) at one moment. A CSV file (or
// R) gives one row per time (transient mode) or per case (steady-state modes), columns named as
// the members, SI units. Required: temperature_air_C, humidity_air_percent, wind_speed_m_s (the
// air), and time_s in transient mode; the others below are optional, by group (default; NA often
// = worked out from other columns). In water (from a microclimate) the substrate and the soil
// are the water: its temperature, conductivity, potential 0.
//   ground     temperature_substrate_C        T_v (air temperature)
//   air        pressure_Pa                    (101325)
//   radiation  radiation_absorbed_W_m2        Q_abs per unit radiating area, as in Tracy's Tables 4, 5, 7
//                                             (NA = Eq. 5 from the components)
//              solar_direct_W_m2              S, beam on a surface normal to the sun (0)
//              solar_scattered_W_m2           s, diffuse sky solar on a horizontal surface (0)
//              zenith_deg                     z, for the silhouette of Eq. 11 (90)
//              longwave_sky_W_m2              R_s (NA = Brunt from air temperature and humidity)
//              longwave_ground_W_m2           R_g (NA = black body at the substrate temperature)
//              ground_reflectivity            r (0.2)
//              cover_fraction                 fraction of the sky hidden by cover, a black body at air
//                                             temperature (0)
//              cover_transmissivity           t, fraction of S + s through the cover (0)
//   soil       soil_water_potential_J_kg      Psi_soil (NA = no liquid exchange with the soil)
//              soil_conductivity_kg_s_m3      k_soil (NA = soil_hydraulics; Inf = never limits uptake)
//              soil_diffusivity_m2_s          D (NA = soil_hydraulics; 0 = equilibrium flux of Eq. 2)
//              soil_contact_start_s           start of contact with the soil (start of run; steady_state:
//                                             contact time = time_s minus this, infinite when NA)
//   ground     substrate_conductivity_W_m_K   uniform_heat_generation (NA = the parameter)
//   animal     standard_mass_g, hydration     per row in steady_state (without DEB), given and
//                                             core_from_skin() (NA = parameters)
//              temperature_skin_C             core_from_skin(): the measured skin temperature
//   water      temperature_water_C            the water temperature at the animal (NA = out of water)
//              water_depth_fraction           0 at the surface (partly emerged) to 1 at the bottom (0)
//              submersion_depth_m             depth below the surface, for water_light = attenuated
//                                             (NA; from a microclimate, water_depth_fraction x pond depth)
//   food       deb_X                          food density of the hour (NA = deb_X_surface, ..., or deb_X)
//   drink      rainfall_mm, dew_mm_h          rain of the hour (mm) and dew fall (mm/h), for drinking_water (NA)
//              drinking_water_available       water to drink, 0-1 (drinking_water given; NA); holds over the
//                                             hour that starts at the row, not interpolated
//   animal     temperature_core_C, foraging   mode given: body temperature, and foraging (1) or not (0) until
//                                             the next row (1); with DEB alone no weather columns are needed

#ifndef ECTOPHYS_ENVIRONMENT_CONDITIONS_H
#define ECTOPHYS_ENVIRONMENT_CONDITIONS_H

#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>

#include "../base/arena.h"
#include "../base/text.h"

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
    // in water: the water temperature; NaN out of water
    f64 temperature_water_C;
    f64 water_depth_fraction; // in water: 0 at the surface, 1 at the bottom
    f64 submersion_depth_m;   // in water: the depth below the water surface (NaN = not known)
    // food density of the hour (NaN = deb_X_surface, deb_X_retreat, deb_X_water or deb_X)
    f64 deb_X;
    // the rain and dew of the hour, and the water to drink where the animal is (0-1)
    f64 rainfall_mm;
    f64 dew_mm_h;
    f64 drinking_water_available;
    // 1-365, column doy (NaN = not given)
    f64 day_of_year;
    // mode given: the body temperature, and foraging (1) or not (0)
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
static TimeInterval find_time_interval(const Numbers *times, f64 time_s);

// Linear interpolation between two rows (missing and infinite values are not
// interpolated: the nearer row is used), at time_s.
static Conditions interpolate_conditions(const Conditions *a, const Conditions *b, f64 time_s);

// A column of an environment table; names and values in the arena of the call.
struct NamedColumn
{
    const char *name;
    F64List values;
};
struct NamedColumns
{
    NamedColumn columns[256];
    u64 count;
};
// the column of the name among those given (0: none)
static const NamedColumn *given_column(const NamedColumns *columns, const char *name)
{
    for (u64 i = 0; i < columns->count; ++i)
        if (same_text(columns->columns[i].name, name))
            return &columns->columns[i];
    return 0;
}
// the column of the name, added (empty) if it is not there yet (0 when there is no room; the
// name must outlive the columns)
static NamedColumn *named_column(NamedColumns *columns, const char *name)
{
    for (u64 i = 0; i < columns->count; ++i)
        if (same_text(columns->columns[i].name, name))
            return &columns->columns[i];
    if (columns->count == array_count(columns->columns))
    {
        fail("at most %d columns", (s32)array_count(columns->columns));
        return 0;
    }
    NamedColumn *column = &columns->columns[columns->count++];
    *column = {};
    column->name = name;
    return column;
}

struct NamedValue
{
    const char *name;
    f64 value;
};
// A value of an environment row and the member of Conditions it sets, written COLUMN(member)
// (column doy sets day_of_year).
struct RowValue
{
    const char *name;
    f64 Conditions::*member;
    f64 value;
};
#define COLUMN(member) #member, &Conditions::member
// One environment row: column names and values, in the order of the environment table.
struct EnvironmentRow
{
    RowValue values[48];
    u64 count;
};
static void append_value(EnvironmentRow *row, RowValue value)
{
    assert(row->count < array_count(row->values));
    row->values[row->count++] = value;
}
// The conditions of one row; columns not given or NaN take their defaults, as in the table.
static Conditions conditions_from_row(const EnvironmentRow *row);

// The environment of a run: one row of conditions per time, and the times again, contiguous for
// conditions_at(); in the arena it is made in.
struct EnvironmentTable
{
    Conditions *rows;
    u64 row_count;
    Numbers times;
};
// from a CSV file; needs_weather = false: the air temperature, humidity and wind are not
// required (mode given)
inline EnvironmentTable read_environment_table(const char *csv_path_text, bool needs_time, bool needs_weather,
                                               Arena *arena);
// from named columns in memory (used by the R interface); same names and defaults
static EnvironmentTable environment_table(const NamedColumns *columns, bool needs_time, bool needs_weather,
                                          Arena *arena);
// Linear interpolation in time (transient mode); outside the table the end rows are used.
static Conditions conditions_at(const EnvironmentTable *table, f64 time_s);
// A column of the table, in the arena; none if every_row and a row lacks it, or if no row
// gives it.
static Numbers table_column(const EnvironmentTable *table, f64 Conditions::*member, bool every_row, Arena *arena);

#endif
