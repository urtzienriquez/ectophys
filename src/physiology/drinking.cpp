#include "drinking.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>

#include "../physics/air_properties.h"

const f64 full_hydration = 0.999; // a thirsty animal drinks until this hydration
const f64 taper_hydration = 0.01; // the drinking rate falls to 0 over the last 1%

static bool has_hourly_values(const Numbers *values, u64 hours)
{
    return values->count == hours;
}

static Numbers drinking_water_by_hour(const Parameters *pars, const ModelOptions *opts, const DrinkingWeather *weather,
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
                const f64 window_s = pars->drinking_rain_h * 3600.0;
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
                                          : weather->humidity_air_percent.values[i] / 100.0 *
                                                    saturation_vapour_pressure(weather->temperature_air_C.values[i]) >=
                                                saturation_vapour_pressure(weather->temperature_substrate_C.values[i]);
                    if (dew)
                    {
                        last_dew_s = weather->time_s.values[i];
                    }
                    if (weather->time_s.values[i] - last_dew_s <= pars->drinking_dew_h * 3600.0)
                    {
                        available[i] = 1.0;
                    }
                }
                break;
            }
            case DrinkingWater_hours:
            {
                // the hour of the day (that of the environment, else floor(t / 3600) mod 24) in
                // drinking_hours, whole hours 0-23
                for (u64 i = 0; i < pars->drinking_hours.count; ++i)
                {
                    const f64 drinking_hour = pars->drinking_hours.values[i];
                    if (!(drinking_hour >= 0.0 && drinking_hour <= 23.0 && drinking_hour == floor(drinking_hour)))
                    {
                        fail("drinking_hours must be whole hours of the day, 0-23: %g", drinking_hour);
                        return {};
                    }
                }
                const bool hour_given = weather->hour.count == hours;
                for (u64 i = 0; i < hours; ++i)
                {
                    const f64 hour = hour_given && !isnan(weather->hour.values[i])
                                         ? weather->hour.values[i]
                                         : fmod(floor(weather->time_s.values[i] / 3600.0 + 1.0e-9), 24.0);
                    for (u64 drinking_hour_index = 0; drinking_hour_index < pars->drinking_hours.count;
                         ++drinking_hour_index)
                    {
                        f64 drinking_hour = pars->drinking_hours.values[drinking_hour_index];
                        if (drinking_hour == hour)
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
                if (!hourly && !(pars->drinking_water_available >= 0.0))
                {
                    fail("drinking_water given needs the water available (drinking_water_available, "
                         "0-1, one value or one per hour)");
                    return {};
                }
                for (u64 i = 0; i < hours; ++i)
                {
                    const f64 value = hourly && !isnan(weather->drinking_water_available.values[i])
                                          ? weather->drinking_water_available.values[i]
                                          : pars->drinking_water_available;
                    if (!(value >= 0.0 && value <= 1.0))
                    {
                        fail("drinking_water_available must be between 0 and 1");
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
    Numbers result = {available, hours};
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
    return available * pars->drinking_rate_per_h / 3600.0 * standard_mass_kg *
           minimum(1.0, (1.0 - hydration) / taper_hydration);
}

static Numbers table_drinking_water(const Parameters *pars, const ModelOptions *opts, const EnvironmentTable *table,
                                    Arena *arena)
{
    const MicrohabitatKind kind = microhabitat_kind(pars->microhabitat);
    if (kind != MicrohabitatKind_surface)
    {
        f64 *values = push_array(arena, f64, table->row_count);
        for (u64 i = 0; i < table->row_count; ++i)
        {
            values[i] = drinking_water_in(kind, NAN); // not at the surface: the same every hour
        }
        Numbers available = {values, table->row_count};
        return available;
    }
    DrinkingWeather weather = {};
    weather.time_s = table->times;
    weather.hour = table_column(table, &Conditions::hour, false, arena);
    weather.rainfall_mm = table_column(table, &Conditions::rainfall_mm, true, arena);
    weather.dew_mm_h = table_column(table, &Conditions::dew_mm_h, true, arena);
    weather.temperature_substrate_C = table_column(table, &Conditions::temperature_substrate_C, true, arena);
    weather.temperature_air_C = table_column(table, &Conditions::temperature_air_C, true, arena);
    weather.humidity_air_percent = table_column(table, &Conditions::humidity_air_percent, true, arena);
    weather.drinking_water_available = table_column(table, &Conditions::drinking_water_available, false, arena);
    return drinking_water_by_hour(pars, opts, &weather, arena);
}

static Numbers surface_drinking_water(const Parameters *pars, const ModelOptions *opts, const Habitat *habitat,
                                      Arena *arena)
{
    const Microclimate *climate = habitat->microclimate;
    DrinkingWeather weather = {};
    weather.time_s = habitat->times;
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
