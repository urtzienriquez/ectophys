// Environmental conditions (Tracy's independent variables, Table 2) at one moment. A CSV file (or
// R) gives one row per time (transient mode) or per case (steady-state modes), columns named as
// the members, SI units. Required: temperature_air_C, humidity_air_percent, wind_speed_m_s (the
// air), and time_s in transient mode; the others below are optional, by group (default; NA often
// = worked out from other columns). In water (from a microclimate) the substrate and the soil
// are the water: its temperature, conductivity, potential 0.
//   ground     temperature_substrate_C        T_v (air temperature)
//              temperature_ground_C           the ground surface, for its long-wave radiation (NA = the
//                                             substrate; from a microclimate, its soil surface)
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
//              soil_conductivity_kg_s_per_m3  k_soil (NA = soil_hydraulics; Inf = never limits uptake)
//              soil_diffusivity_m2_s          D (NA = soil_hydraulics; 0 = equilibrium flux of Eq. 2)
//              soil_air_entry_J_kg, ...       the soil of the place for soil_hydraulics = campbell:
//                                             soil_campbell_b, soil_saturated_conductivity_kg_s_per_m3,
//                                             soil_bulk_density_Mg_m3, soil_mineral_density_Mg_m3 (NA = the
//                                             parameters of the same names; from a microclimate, its soil
//                                             at the depth of the place)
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
//   food       deb_X                          food density of the hour wherever the animal is
//              deb_X_surface, deb_X_retreat,  and where the place is of that kind, before deb_X (NA, each:
//              deb_X_water                    the parameter of the same name; see food_density)
//   calendar   day_of_year, hour, date_s      the day of the year, the hour of the day and the date (seconds
//                                             since 1970-01-01 on the clock of the site), for the output and
//                                             the breeding season (NA = not given)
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
#include <math.h>

#include "../base/arena.h"
#include "../base/text.h"

// The columns, one per member of Conditions, in the order of the members: X(member, default,
// required), each column named as its member. The default is taken when the column is absent or
// NA (NaN: not given); a required column is needed by every run with the weather. The
// struct below and the column definitions (conditions.cpp) are both made from this list, so they
// cannot get out of step.
#define CONDITIONS_COLUMNS(X)                                                                                          \
    X(time_s, 0.0, false)                                                                                              \
    X(temperature_air_C, NAN, true)                                                                                    \
    X(humidity_air_percent, NAN, true)                                                                                 \
    X(wind_speed_m_s, NAN, true)                                                                                       \
    X(temperature_substrate_C, NAN, false)                                                                             \
    X(temperature_ground_C, NAN, false) /* the ground surface that radiates (NaN = the substrate) */                   \
    X(pressure_Pa, 101325.0, false)                                                                                    \
    X(radiation_absorbed_W_m2, NAN, false)                                                                             \
    X(solar_direct_W_m2, 0.0, false)                                                                                   \
    X(solar_scattered_W_m2, 0.0, false)                                                                                \
    X(zenith_deg, 90.0, false)                                                                                         \
    X(longwave_sky_W_m2, NAN, false)                                                                                   \
    X(longwave_ground_W_m2, NAN, false)                                                                                \
    X(ground_reflectivity, 0.2, false)                                                                                 \
    X(cover_fraction, 0.0, false)                                                                                      \
    X(cover_transmissivity, 0.0, false)                                                                                \
    X(soil_water_potential_J_kg, NAN, false)                                                                           \
    X(soil_conductivity_kg_s_per_m3, NAN, false)                                                                       \
    X(soil_diffusivity_m2_s, NAN, false)                                                                               \
    X(soil_air_entry_J_kg, NAN, false)                                                                                 \
    X(soil_campbell_b, NAN, false)                                                                                     \
    X(soil_saturated_conductivity_kg_s_per_m3, NAN, false)                                                             \
    X(soil_bulk_density_Mg_m3, NAN, false)                                                                             \
    X(soil_mineral_density_Mg_m3, NAN, false)                                                                          \
    X(soil_contact_start_s, NAN, false)                                                                                \
    X(substrate_conductivity_W_m_K, NAN, false)                                                                        \
    X(standard_mass_g, NAN, false)                                                                                     \
    X(hydration, NAN, false)                                                                                           \
    X(temperature_skin_C, NAN, false)                                                                                  \
    X(temperature_water_C, NAN, false)  /* in water: the water temperature; NaN out of water */                        \
    X(water_depth_fraction, 0.0, false) /* in water: 0 at the surface, 1 at the bottom */                              \
    X(submersion_depth_m, NAN, false)   /* in water: the depth below the water surface (NaN = not known) */            \
    X(deb_X, NAN, false)                /* food density of the hour, everywhere and at each kind of */                 \
    X(deb_X_surface, NAN, false)        /* place (deb_X_of_kind_conditions, microhabitats.cpp; NaN = */                \
    X(deb_X_retreat, NAN, false)        /* the parameters; see food_density) */                                        \
    X(deb_X_water, NAN, false)                                                                                         \
    X(rainfall_mm, NAN, false) /* the rain and dew of the hour, */                                                     \
    X(dew_mm_h, NAN, false)                                                                                            \
    X(drinking_water_available, NAN, false) /* and the water to drink where the animal is (0-1) */                     \
    X(day_of_year, NAN, false)              /* 1-365 (NaN = not given) */                                              \
    X(hour, NAN, false)                     /* of the day, 0-23, and the date: seconds since 1970-01-01 */             \
    X(date_s, NAN, false)                   /* on the clock of the site (NaN = not given) */                           \
    X(temperature_core_C, NAN, false)       /* mode given: the body temperature, */                                    \
    X(foraging, 1.0, false)                 /* and foraging (1) or not (0) */

#define CONDITIONS_MEMBER(member, default_value, required) f64 member;
struct Conditions
{
    CONDITIONS_COLUMNS(CONDITIONS_MEMBER)
};
#undef CONDITIONS_MEMBER

// Where a time falls in a list of increasing times: between rows upper - 1 and upper (upper is
// the first row at or after the time), or not between (upper is the row: the first when at or
// before it, the last when at or after it). *hint: the upper row of the last search, tried first
// with the row after it (times are mostly asked in order); a search updates it.
struct TimeInterval
{
    u64 upper;
    bool between;
};
static TimeInterval find_time_interval(const Numbers *times, f64 time_s, u64 *hint);

// The conditions with every column at its default (the start of the conditions of a place,
// microhabitats.cpp).
static Conditions default_conditions();
// Linear interpolation between two rows (missing and infinite values are not
// interpolated: the nearer row is used), at time_s.
static Conditions interpolate_conditions(const Conditions *a, const Conditions *b, f64 time_s);

// A column of an environment table; names and values in the arena of the call.
struct EnvironmentColumn
{
    const char *name;
    F64List list; // its values, one per row
};
struct EnvironmentColumns
{
    EnvironmentColumn columns[256];
    u64 count;
};
// the column of the name among those given (0: none)
static const EnvironmentColumn *given_column(const EnvironmentColumns *given, const char *name)
{
    for (u64 i = 0; i < given->count; ++i)
    {
        if (same_text(given->columns[i].name, name))
        {
            return &given->columns[i];
        }
    }
    return 0;
}
// the column of the name, added (empty) if it is not there yet (0 when there is no room; the
// name must outlive the columns)
static EnvironmentColumn *named_column(EnvironmentColumns *given, const char *name)
{
    for (u64 i = 0; i < given->count; ++i)
    {
        if (same_text(given->columns[i].name, name))
        {
            return &given->columns[i];
        }
    }
    if (given->count == array_count(given->columns))
    {
        fail("at most %d columns", (s32)array_count(given->columns));
        return 0;
    }
    EnvironmentColumn *column = &given->columns[given->count++];
    *column = {};
    column->name = name;
    return column;
}

struct NamedValue
{
    const char *name;
    f64 value;
};
// The conditions with every member missing, for a calculation that writes only some of them.
static Conditions missing_conditions();
// The columns of rows that have a value (not NaN) in at least one row, named as their columns and in
// the order of the column definitions, NaN where a row is missing; in the arena.
static EnvironmentColumns columns_with_values(const Conditions *rows, u64 row_count, Arena *arena);

// The environment of a run: one row of conditions per time, and the times again, contiguous for
// conditions_at(); in the arena it is made in.
struct EnvironmentTable
{
    Conditions *rows;
    u64 row_count;
    Numbers times;
};
// The numeric columns of a CSV file (a header of names, then rows of numbers; NA, NaN and Inf
// allowed, a missing trailing field NA) whose names keep() accepts (0: every column), in the
// arena; `what` names the file in the errors.
static EnvironmentColumns read_csv_columns(const char *csv_path, bool (*keep)(const char *name), const char *what,
                                           Arena *arena);
// from named columns (of a CSV file, read_csv_columns(), or given to the library); unknown
// columns are skipped; needs_weather = false: the air temperature, humidity and wind are not
// required (mode given)
static EnvironmentTable environment_table(const EnvironmentColumns *data, bool needs_time, bool needs_weather,
                                          Arena *arena);
// Linear interpolation in time (transient mode); outside the table the end rows are used.
static Conditions conditions_at(const EnvironmentTable *table, f64 time_s, u64 *time_hint);
// A column of the table, in the arena; none if every_row and a row lacks it, or if no row
// gives it.
static Numbers table_column(const EnvironmentTable *table, f64 Conditions::*conditions_member, bool every_row,
                            Arena *arena);

#endif
