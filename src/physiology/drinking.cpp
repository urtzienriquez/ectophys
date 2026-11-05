#include "drinking.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <assert.h>
#include <math.h>

#include "../physics/air_properties.h"

const f64 full_hydration = 0.999; // a thirsty animal drinks until this hydration
const f64 taper_hydration = 0.01; // the drinking rate falls to 0 over the last 1%

static bool given(const Numbers *values, u64 hours)
{
    return values->count == hours;
}

static Numbers drinking_water_by_hour(const Parameters *p, const ModelOptions *o, const DrinkingWeather *w,
                                      Arena *arena)
{
    const u64 hours = w->time_s.count;
    f64 *available = push_array(arena, f64, hours);
    for (u64 i = 0; i < hours; ++i)
        available[i] = 0.0;
    for (u64 pattern_index = 0; pattern_index < o->drinking_water.count; ++pattern_index)
    {
        u32 pattern = o->drinking_water.values[pattern_index];
        switch ((DrinkingWater)pattern)
        {
            case DrinkingWater_always:
                for (u64 i = 0; i < hours; ++i)
                    available[i] = 1.0;
                break;
            case DrinkingWater_rain:
            {
                // rain in (t - drinking_rain_hours, t] >= drinking_rain_mm > 0
                if (!given(&w->rainfall_mm, hours))
                {
                    fail("drinking_water rain needs the rain of every hour (rainfall_mm)");
                    return {};
                }
                const f64 window_s = p->drinking_rain_hours * 3600.0;
                f64 sum = 0.0;
                u64 first = 0;
                for (u64 i = 0; i < hours; ++i)
                {
                    sum += w->rainfall_mm.values[i];
                    while (first < i && w->time_s.values[first] <= w->time_s.values[i] - window_s)
                        sum -= w->rainfall_mm.values[first++];
                    if (sum > 1.0e-9 && sum >= p->drinking_rain_mm)
                        available[i] = 1.0;
                }
                break;
            }
            case DrinkingWater_dew:
            {
                // dew fall > 0, or else e_air >= e_sat(T_ground); a = 1 until drinking_dew_hours after
                const bool data = given(&w->dew_mm_h, hours);
                if (!data && !(given(&w->temperature_ground_C, hours) && given(&w->temperature_air_C, hours) &&
                               given(&w->humidity_air_percent, hours)))
                {
                    fail("drinking_water dew needs the dew of every hour (dew_mm_h) or the ground "
                         "and air temperatures and humidity");
                    return {};
                }
                f64 last_dew_s = -1.0e300;
                for (u64 i = 0; i < hours; ++i)
                {
                    const bool dew = data ? w->dew_mm_h.values[i] > 0.0
                                          : w->humidity_air_percent.values[i] / 100.0 *
                                                    saturation_vapour_pressure(w->temperature_air_C.values[i]) >=
                                                saturation_vapour_pressure(w->temperature_ground_C.values[i]);
                    if (dew)
                        last_dew_s = w->time_s.values[i];
                    if (w->time_s.values[i] - last_dew_s <= p->drinking_dew_hours * 3600.0)
                        available[i] = 1.0;
                }
                break;
            }
            case DrinkingWater_hours:
                // h = floor(t / 3600) mod 24 in drinking_hours
                for (u64 i = 0; i < hours; ++i)
                {
                    const f64 hour = fmod(floor(w->time_s.values[i] / 3600.0 + 1.0e-9), 24.0);
                    for (u64 h_index = 0; h_index < p->drinking_hours.count; ++h_index)
                    {
                        f64 h = p->drinking_hours.values[h_index];
                        if (h == hour)
                            available[i] = 1.0;
                    }
                }
                break;
            case DrinkingWater_given:
            {
                const bool hourly = given(&w->available, hours);
                if (!hourly && !(p->drinking_water_available >= 0.0))
                {
                    fail("drinking_water given needs the water available (drinking_water_available, "
                         "0-1, one value or one per hour)");
                    return {};
                }
                for (u64 i = 0; i < hours; ++i)
                {
                    const f64 value =
                        hourly && !isnan(w->available.values[i]) ? w->available.values[i] : p->drinking_water_available;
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
                assert(false && "not a drinking_water value");
                break;
        }
    }
    Numbers result = {available, hours};
    return result;
}

static bool drinking_thirsty(const Parameters *p, bool was_thirsty, f64 hydration, f64 temperature_core_C)
{
    if (temperature_core_C < p->temperature_critical_min_C)
        return false;
    return hydration < p->drinking_hydration_start || (was_thirsty && hydration < full_hydration);
}

static f64 drinking_kg_s(const Parameters *p, f64 available, f64 hydration, f64 standard_mass_kg)
{
    if (!(available > 0.0) || hydration >= 1.0)
        return 0.0;
    // m_d = a r W min(1, (1 - theta) / 0.01), r per hour
    return available * p->drinking_rate / 3600.0 * standard_mass_kg * minimum(1.0, (1.0 - hydration) / taper_hydration);
}
