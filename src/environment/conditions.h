// Environmental conditions at one moment (Tracy's independent variables, Table 2), one row per time
// or case. Columns and their meaning: docs/reference.md. In water the substrate and soil are the
// water: its temperature, conductivity, potential 0.

#ifndef ECTOPHYS_ENVIRONMENT_CONDITIONS_H
#define ECTOPHYS_ENVIRONMENT_CONDITIONS_H

// X(member, default, required): default when absent or NA; required by every run with weather.
// Generates Conditions and the column definitions (conditions.cpp).
#define CONDITIONS_COLUMNS(X)                                                                                          \
    X(time_s, 0.0, false)                                                                                              \
    X(temperature_air_C, NAN, true)                                                                                    \
    X(humidity_air_percent, NAN, true)                                                                                 \
    X(wind_speed_m_s, NAN, true)                                                                                       \
    X(temperature_substrate_C, NAN, false)                                                                             \
    X(temperature_ground_C, NAN, false)                                                                                \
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
    X(temperature_water_C, NAN, false)                                                                                 \
    X(water_depth_fraction, 0.0, false)                                                                                \
    X(submersion_depth_m, NAN, false)                                                                                  \
    X(deb_X, NAN, false)                                                                                               \
    X(deb_X_surface, NAN, false)                                                                                       \
    X(deb_X_retreat, NAN, false)                                                                                       \
    X(deb_X_water, NAN, false)                                                                                         \
    X(rainfall_mm, NAN, false)                                                                                         \
    X(dew_mm_h, NAN, false)                                                                                            \
    X(drinking_water_available, NAN, false)                                                                            \
    X(day_of_year, NAN, false)                                                                                         \
    X(hour, NAN, false)                                                                                                \
    X(date_s, NAN, false)                                                                                              \
    X(temperature_core_C, NAN, false)                                                                                  \
    X(foraging, 1.0, false)

#define CONDITIONS_MEMBER(member, default_value, required) f64 member;
struct Conditions
{
    CONDITIONS_COLUMNS(CONDITIONS_MEMBER)
};
#undef CONDITIONS_MEMBER

// between: time in (upper - 1, upper); else upper is the clamped end row. *hint (upper of the last
// search) and the next row are tried first, since times are mostly asked in order.
struct TimeInterval
{
    u64 upper;
    bool between;
};
static TimeInterval find_time_interval(const F64Array *times, f64 time_s, u64 *hint);

// Range check (NaN passes) where every route (table rows, microclimate hours) meets; the caller adds
// the row or hour to the error.
static bool check_conditions(const Conditions *conditions);
// Missing and infinite values are not interpolated: the nearer row's is used.
static Conditions interpolate_conditions(const Conditions *a, const Conditions *b, f64 time_s);
static f64 row_or_default(f64 row_value, f64 default_value);
// In water (temperature_water_C given) and below the surface (water_depth_fraction > 0).
static bool fully_under_water(const Conditions *conditions);
static Conditions default_conditions();

// Every member NaN, for a calculation that writes only some of them.
static Conditions missing_conditions();
// The columns that have a value in at least one row, in column order.
static NamedColumns columns_with_values(const Conditions *rows, u64 row_count, Arena *arena);

// One row of conditions per time; times_s repeats the times contiguously for conditions_at().
struct EnvironmentTable
{
    Conditions *rows;
    u64 row_count;
    F64Array times_s;
};
// Unknown columns are skipped. needs_weather = false (mode given): air temperature, humidity and
// wind are not required.
static EnvironmentTable environment_table(const NamedColumns *data, bool needs_time, bool needs_weather, Arena *arena);
// Linear interpolation in time; outside the table the end rows are used.
static Conditions conditions_at(const EnvironmentTable *table, f64 time_s, u64 *time_hint);
// Empty if no row gives it, or if every_row and a row lacks it.
static F64Array table_column(const EnvironmentTable *table, f64 Conditions::*conditions_member, bool every_row,
                             Arena *arena);

#endif
