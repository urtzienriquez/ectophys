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
#include <math.h>

#include "../base/arena.h"
#include "../base/text.h"

// a value not given
const f64 missing = NAN;

// The columns, one per member of Conditions, in the order of the members: X(member, default,
// required) for a column named as its member, NAMED("name", member, default, required) for one
// named otherwise. The default is taken when the column is absent or NA (missing = NaN, not
// given); a required column is needed by every run with the weather. The struct below and the
// column definitions (conditions.cpp) are both made from this list, so they cannot get out of step.
#define CONDITIONS_COLUMNS(X, NAMED)                                                                                   \
    X(time_s, 0.0, false)                                                                                              \
    X(temperature_air_C, missing, true)                                                                                \
    X(humidity_air_percent, missing, true)                                                                             \
    X(wind_speed_m_s, missing, true)                                                                                   \
    X(temperature_substrate_C, missing, false)                                                                         \
    X(pressure_Pa, 101325.0, false)                                                                                    \
    X(radiation_absorbed_W_m2, missing, false)                                                                         \
    X(solar_direct_W_m2, 0.0, false)                                                                                   \
    X(solar_scattered_W_m2, 0.0, false)                                                                                \
    X(zenith_deg, 90.0, false)                                                                                         \
    X(longwave_sky_W_m2, missing, false)                                                                               \
    X(longwave_ground_W_m2, missing, false)                                                                            \
    X(ground_reflectivity, 0.2, false)                                                                                 \
    X(cover_fraction, 0.0, false)                                                                                      \
    X(cover_transmissivity, 0.0, false)                                                                                \
    X(soil_water_potential_J_kg, missing, false)                                                                       \
    X(soil_conductivity_kg_s_m3, missing, false)                                                                       \
    X(soil_diffusivity_m2_s, missing, false)                                                                           \
    X(soil_contact_start_s, missing, false)                                                                            \
    X(substrate_conductivity_W_m_K, missing, false)                                                                    \
    X(standard_mass_g, missing, false)                                                                                 \
    X(hydration, missing, false)                                                                                       \
    X(temperature_skin_C, missing, false)                                                                              \
    X(temperature_water_C, missing, false) /* in water: the water temperature; NaN out of water */                     \
    X(water_depth_fraction, 0.0, false)    /* in water: 0 at the surface, 1 at the bottom */                           \
    X(submersion_depth_m, missing, false)  /* in water: the depth below the water surface (NaN = not known) */         \
    X(deb_X, missing, false)               /* food density of the hour (NaN = deb_X_surface, ..., or deb_X) */         \
    X(rainfall_mm, missing, false)         /* the rain and dew of the hour, */                                         \
    X(dew_mm_h, missing, false)                                                                                        \
    X(drinking_water_available, missing, false) /* and the water to drink where the animal is (0-1) */                 \
    NAMED("doy", day_of_year, missing, false)   /* 1-365 (NaN = not given) */                                          \
    X(temperature_core_C, missing, false)       /* mode given: the body temperature, */                                \
    X(foraging, 1.0, false)                     /* and foraging (1) or not (0) */

#define CONDITIONS_MEMBER(member, default_value, required) f64 member;
#define CONDITIONS_NAMED_MEMBER(name, member, default_value, required) f64 member;
struct Conditions
{
    CONDITIONS_COLUMNS(CONDITIONS_MEMBER, CONDITIONS_NAMED_MEMBER)
};
#undef CONDITIONS_MEMBER
#undef CONDITIONS_NAMED_MEMBER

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
        if (same_text(given->columns[i].name, name))
            return &given->columns[i];
    return 0;
}
// the column of the name, added (empty) if it is not there yet (0 when there is no room; the
// name must outlive the columns)
static EnvironmentColumn *named_column(EnvironmentColumns *given, const char *name)
{
    for (u64 i = 0; i < given->count; ++i)
        if (same_text(given->columns[i].name, name))
            return &given->columns[i];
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
// The conditions with every member at its default (that of its column definition).
static Conditions conditions_with_defaults();
// What is not given (NaN) takes its default, and a missing ground temperature the air's, as in
// an environment table.
static void fill_defaults(Conditions *conditions);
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
// from a CSV file; needs_weather = false: the air temperature, humidity and wind are not
// required (mode given)
inline EnvironmentTable read_environment_table(const char *csv_path, bool needs_time, bool needs_weather, Arena *arena);
// from named columns in memory (used by the R interface); same names and defaults
static EnvironmentTable environment_table(const EnvironmentColumns *data, bool needs_time, bool needs_weather,
                                          Arena *arena);
// Linear interpolation in time (transient mode); outside the table the end rows are used.
static Conditions conditions_at(const EnvironmentTable *table, f64 time_s);
// A column of the table, in the arena; none if every_row and a row lacks it, or if no row
// gives it.
static Numbers table_column(const EnvironmentTable *table, f64 Conditions::*conditions_member, bool every_row,
                            Arena *arena);

#endif
