#include "drinking.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>
#include <string.h>

#include "../physics/air_properties.h"
#include "../physics/constants.h"

const f64 full_hydration = 0.999; // a thirsty animal drinks until this hydration
const f64 taper_hydration = 0.01; // the drinking rate falls to 0 over the last 1%

static bool has_hourly_values(const F64Array *values, u64 hours)
{
    return values->count == hours;
}

// Water available at the surface each hour (0-1), in the arena.
static F64Array drinking_water_by_hour(const Parameters *pars, const ModelOptions *opts, const DrinkingWeather *weather,
                                       Arena *arena)
{
    const u64 hours = weather->time_s.count;
    f64 *available = push_array(arena, f64, hours);
    for (u64 i = 0; i < hours; ++i)
    {
        available[i] = 0.0;
    }
    for (u64 pattern_index = 0; pattern_index < opts->drinking_water.count; ++pattern_index)
    {
        u32 pattern = opts->drinking_water.values[pattern_index];
        switch ((DrinkingWater)pattern)
        {
            case DrinkingWater_always:
            {
                for (u64 i = 0; i < hours; ++i)
                {
                    available[i] = 1.0;
                }
                break;
            }
            case DrinkingWater_rain:
            {
                // rain in (t - drinking_rain_h, t] >= drinking_rain_mm > 0
                if (!has_hourly_values(&weather->rainfall_mm, hours))
                {
                    fail("drinking_water rain needs the rain of every hour (rainfall_mm)");
                    return {};
                }
                const f64 window_s = pars->drinking_rain_h * seconds_per_hour;
                f64 sum = 0.0;
                u64 first = 0;
                for (u64 i = 0; i < hours; ++i)
                {
                    sum += weather->rainfall_mm.values[i];
                    while (first < i && weather->time_s.values[first] <= weather->time_s.values[i] - window_s)
                    {
                        sum -= weather->rainfall_mm.values[first++];
                    }
                    if (sum > 1.0e-9 && sum >= pars->drinking_rain_mm)
                    {
                        available[i] = 1.0;
                    }
                }
                break;
            }
            case DrinkingWater_dew:
            {
                // dew fall > 0, or else e_air >= e_sat(T_ground); a = 1 until drinking_dew_h after
                const bool data = has_hourly_values(&weather->dew_mm_h, hours);
                if (!data && !(has_hourly_values(&weather->temperature_substrate_C, hours) &&
                               has_hourly_values(&weather->temperature_air_C, hours) &&
                               has_hourly_values(&weather->humidity_air_percent, hours)))
                {
                    fail("drinking_water dew needs the dew of every hour (dew_mm_h) or the ground "
                         "and air temperatures and humidity");
                    return {};
                }
                f64 last_dew_s = -1.0e300;
                for (u64 i = 0; i < hours; ++i)
                {
                    const bool dew = data ? weather->dew_mm_h.values[i] > 0.0
                                          : vapour_pressure_Pa(weather->temperature_air_C.values[i],
                                                               weather->humidity_air_percent.values[i]) >=
                                                saturation_vapour_pressure(weather->temperature_substrate_C.values[i]);
                    if (dew)
                    {
                        last_dew_s = weather->time_s.values[i];
                    }
                    if (weather->time_s.values[i] - last_dew_s <= pars->drinking_dew_h * seconds_per_hour)
                    {
                        available[i] = 1.0;
                    }
                }
                break;
            }
            case DrinkingWater_hours:
            {
                // the hour of the day (that of the environment, else floor(t / 3600) mod 24) in
                // drinking_hours, whole hours 0-23 (check_parameter_values)
                const bool hour_given = weather->hour.count == hours;
                for (u64 i = 0; i < hours; ++i)
                {
                    const f64 hour = hour_given && !isnan(weather->hour.values[i])
                                         ? weather->hour.values[i]
                                         : fmod(floor(weather->time_s.values[i] / seconds_per_hour + 1.0e-9), 24.0);
                    for (u64 drinking_hour_index = 0; drinking_hour_index < pars->drinking_hours.count;
                         ++drinking_hour_index)
                    {
                        f64 drinking_hour = pars->drinking_hours.values[drinking_hour_index];
                        if (drinking_hour == floor(hour)) // the whole hour (half-hour rows)
                        {
                            available[i] = 1.0;
                        }
                    }
                }
                break;
            }
            case DrinkingWater_given:
            {
                const bool hourly = has_hourly_values(&weather->drinking_water_available, hours);
                for (u64 i = 0; i < hours; ++i)
                {
                    // each value 0-1 where it is read (the parameter's range, check_conditions for the hours)
                    const f64 value = hourly && !isnan(weather->drinking_water_available.values[i])
                                          ? weather->drinking_water_available.values[i]
                                          : pars->drinking_water_available;
                    if (isnan(value))
                    {
                        fail("drinking_water given needs the water available (drinking_water_available, "
                             "0-1, one value or one per hour)");
                        return {};
                    }
                    available[i] = maximum(available[i], value);
                }
                break;
            }
            case DrinkingWater_count:
            {
                assert(false && "not a drinking_water value");
                break;
            }
        }
    }
    F64Array result = {available, hours};
    return result;
}

static bool is_thirsty(const Parameters *pars, bool was_thirsty, f64 hydration, f64 temperature_core_C)
{
    if (temperature_core_C < pars->temperature_critical_min_C)
    {
        return false;
    }
    return hydration < pars->drinking_hydration_start || (was_thirsty && hydration < full_hydration);
}

static f64 drinking_kg_s(const Parameters *pars, f64 available, f64 hydration, f64 standard_mass_kg)
{
    if (!(available > 0.0) || hydration >= 1.0)
    {
        return 0.0;
    }
    // m_d = a r W min(1, (1 - theta) / 0.01), r per hour
    return available * pars->drinking_rate_per_h / seconds_per_hour * standard_mass_kg *
           minimum(1.0, (1.0 - hydration) / taper_hydration);
}

static f64 refill_kg(f64 available, f64 standard_mass_kg, f64 body_mass_kg)
{
    return available * maximum(standard_mass_kg - body_mass_kg, 0.0);
}

static bool needs_surface_water(bool drinks, const ModelOptions *opts)
{
    return drinks || opts->wet_ground == WetGround_water_available;
}

static EnvironmentTable table_with_drinking_water(const Parameters *pars, const ModelOptions *opts,
                                                  const EnvironmentTable *table, Arena *arena)
{
    // at the surface: the place of the hour takes its share where a row reaches the animal
    // (drinking_water_in), as in a microclimate
    DrinkingWeather weather = {};
    weather.time_s = table->times_s;
    weather.hour = table_column(table, &Conditions::hour, false, arena);
    weather.rainfall_mm = table_column(table, &Conditions::rainfall_mm, true, arena);
    weather.dew_mm_h = table_column(table, &Conditions::dew_mm_h, true, arena);
    weather.temperature_substrate_C = table_column(table, &Conditions::temperature_substrate_C, true, arena);
    weather.temperature_air_C = table_column(table, &Conditions::temperature_air_C, true, arena);
    weather.humidity_air_percent = table_column(table, &Conditions::humidity_air_percent, true, arena);
    weather.drinking_water_available = table_column(table, &Conditions::drinking_water_available, false, arena);
    const F64Array available = drinking_water_by_hour(pars, opts, &weather, arena);
    if (failed())
    {
        return {};
    }
    EnvironmentTable with_water = *table;
    with_water.rows = push_array(arena, Conditions, table->row_count);
    memcpy(with_water.rows, table->rows, table->row_count * sizeof(Conditions));
    for (u64 i = 0; i < with_water.row_count; ++i)
    {
        with_water.rows[i].drinking_water_available = available.values[i];
    }
    return with_water;
}

static F64Array surface_drinking_water(const Parameters *pars, const ModelOptions *opts, const Habitat *habitat,
                                       Arena *arena)
{
    const Microclimate *climate = habitat->microclimate;
    DrinkingWeather weather = {};
    weather.time_s = habitat->times_s;
    weather.hour = climate->hour;
    weather.rainfall_mm = climate->rainfall_mm;
    weather.dew_mm_h = climate->dew_mm_h;
    const DepthTable *ground = &climate->open_soil.temperature_C;
    if (ground->depth_count > 0) // its first depth is the surface
    {
        weather.temperature_substrate_C.values = ground->values;
        weather.temperature_substrate_C.count = ground->hour_count;
    }
    weather.temperature_air_C = climate->open.temperature_air_C;
    weather.humidity_air_percent = climate->open.humidity_air_percent;
    weather.drinking_water_available = climate->drinking_water_available;
    return drinking_water_by_hour(pars, opts, &weather, arena);
}
