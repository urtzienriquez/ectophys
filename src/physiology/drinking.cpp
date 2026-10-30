#include "drinking.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "../physics/air_properties.h"

namespace ectophys
{

namespace
{

const double full_hydration = 0.999; // a thirsty animal drinks until this hydration
const double taper_hydration = 0.01; // the drinking rate falls to 0 over the last 1%

bool given(const std::vector<double> *values, size_t hours)
{
    return values->size() == hours;
}

} // namespace

std::vector<double> drinking_water_by_hour(const Parameters *p, const ModelOptions *o, const DrinkingWeather *w)
{
    const size_t hours = w->time_s.size();
    std::vector<double> available(hours, 0.0);
    for (DrinkingWater pattern : o->drinking_water)
    {
        switch (pattern)
        {
        case DrinkingWater::always:
            std::fill(available.begin(), available.end(), 1.0);
            break;
        case DrinkingWater::rain:
        {
            // a = 1 while sum of the rain in (t - drinking_rain_hours, t] >= drinking_rain_mm, > 0
            if (!given(&w->rainfall_mm, hours))
            {
                throw std::invalid_argument("drinking_water rain needs the rain of every hour (rainfall_mm)");
            }
            const double window_s = p->drinking_rain_hours * 3600.0;
            double sum = 0.0;
            size_t first = 0;
            for (size_t i = 0; i < hours; ++i)
            {
                sum += w->rainfall_mm[i];
                while (first < i && w->time_s[first] <= w->time_s[i] - window_s)
                    sum -= w->rainfall_mm[first++];
                if (sum > 1.0e-9 && sum >= p->drinking_rain_mm)
                    available[i] = 1.0;
            }
            break;
        }
        case DrinkingWater::dew:
        {
            // dew: the dew fall of the hour (> 0), or without it e_air >= e_sat(T_ground), the
            // ground at or below the dew point of the air; then a = 1 until drinking_dew_hours
            // after the last hour with dew
            const bool data = given(&w->dew_mm_h, hours);
            if (!data && !(given(&w->temperature_ground_C, hours) && given(&w->temperature_air_C, hours) &&
                           given(&w->humidity_air_percent, hours)))
            {
                throw std::invalid_argument("drinking_water dew needs the dew of every hour (dew_mm_h) or the ground "
                                            "and air temperatures and humidity");
            }
            double last_dew_s = -1.0e300;
            for (size_t i = 0; i < hours; ++i)
            {
                const bool dew =
                    data ? w->dew_mm_h[i] > 0.0
                         : w->humidity_air_percent[i] / 100.0 * saturation_vapour_pressure(w->temperature_air_C[i]) >=
                               saturation_vapour_pressure(w->temperature_ground_C[i]);
                if (dew)
                    last_dew_s = w->time_s[i];
                if (w->time_s[i] - last_dew_s <= p->drinking_dew_hours * 3600.0)
                    available[i] = 1.0;
            }
            break;
        }
        case DrinkingWater::hours:
            // the hour of the day, h = floor(t / 3600) mod 24, in drinking_hours
            for (size_t i = 0; i < hours; ++i)
            {
                const double hour = std::fmod(std::floor(w->time_s[i] / 3600.0 + 1.0e-9), 24.0);
                for (double h : p->drinking_hours)
                {
                    if (h == hour)
                        available[i] = 1.0;
                }
            }
            break;
        case DrinkingWater::given:
        {
            const bool hourly = given(&w->available, hours);
            if (!hourly && !(p->drinking_water_available >= 0.0))
            {
                throw std::invalid_argument("drinking_water given needs the water available (drinking_water_available, "
                                            "0-1, one value or one per hour)");
            }
            for (size_t i = 0; i < hours; ++i)
            {
                const double value =
                    hourly && !std::isnan(w->available[i]) ? w->available[i] : p->drinking_water_available;
                if (!(value >= 0.0 && value <= 1.0))
                    throw std::invalid_argument("drinking_water_available must be between 0 and 1");
                available[i] = std::max(available[i], value);
            }
            break;
        }
        }
    }
    return available;
}

bool drinking_thirsty(const Parameters *p, bool was_thirsty, double hydration, double temperature_core_C)
{
    if (temperature_core_C < p->temperature_critical_min_C)
        return false;
    return hydration < p->drinking_hydration_start || (was_thirsty && hydration < full_hydration);
}

double drinking_kg_s(const Parameters *p, double available, double hydration, double standard_mass_kg)
{
    if (!(available > 0.0) || hydration >= 1.0)
        return 0.0;
    // m_d = a r W min(1, (1 - theta) / 0.01), r per hour
    return available * p->drinking_rate / 3600.0 * standard_mass_kg *
           std::min(1.0, (1.0 - hydration) / taper_hydration);
}

} // namespace ectophys
