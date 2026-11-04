// Drinking: where and when there is free water to drink, whether the animal is thirsty,
// and how fast it drinks.
//
// The water available, a in [0, 1], is a condition of each hour and place: at the surface
// that of the patterns of drinking_water (the largest of those that hold), in the water
// microhabitat 1 (free water), in a retreat 0. The patterns:
//   always  a = 1
//   rain    a = 1 while the rain of the last drinking_rain_hours hours is at least
//           drinking_rain_mm (and above 0): puddles that last after the rain
//   dew     a = 1 from an hour with dew until drinking_dew_hours after the last one; dew
//           from the hourly dew fall of the environment (DEW of a NicheMapR micro output, mm/h), or where
//           there is none when the ground is at or below the dew point of the air,
//           e_air >= e_sat(T_ground)
//   hours   a = 1 in the hours of the day drinking_hours (e.g. 5-8 h, dew at dawn)
//   given   a = the hourly water available of the environment (0-1, e.g. observed), or
//           the constant drinking_water_available
// Thirst: the animal starts drinking below drinking_hydration_start and drinks until full
// (hydration 0.999), with its body temperature at or above its CT_min (NicheMapR's
// condition).
// drinking = "rate": the water drunk enters Eq. 1 as a flux,
//   m_d = a r W min(1, (1 - theta) / 0.01)   (0 at theta >= 1)
// with r = drinking_rate (fraction of the standard mass W per hour), tapering over the last
// 1% of hydration so that the integration does not chatter at full hydration.
// drinking = "refill": at the start of an hour where it can drink, a thirsty animal drinks
// at once a fraction a of its deficit, m -> m + a (W - m) (after NicheMapR's instant refill
// when it rains at least raindrink).

#ifndef ECTOPHYS_PHYSIOLOGY_DRINKING_H
#define ECTOPHYS_PHYSIOLOGY_DRINKING_H

#include "../core/types.h"

#include <vector>

#include "../core/options.h"
#include "../io/parameters.h"

// The weather of the hours (or rows) from which the water available at the surface is
// found; empty vectors are not given.
struct DrinkingWeather
{
    std::vector<f64> time_s;               // from midnight of the first day
    std::vector<f64> rainfall_mm;          // rain of the hour
    std::vector<f64> dew_mm_h;             // dew fall
    std::vector<f64> temperature_ground_C; // for dew without dew data
    std::vector<f64> temperature_air_C;
    std::vector<f64> humidity_air_percent;
    std::vector<f64> available; // given, 0-1
};

// The water available at the surface in every hour of the weather (0-1).
static std::vector<f64> drinking_water_by_hour(const Parameters *parameters, const ModelOptions *options,
                                               const DrinkingWeather *weather);

// Whether the animal drinks in the coming hour: thirsty below drinking_hydration_start,
// until full when it already was, at or above CT_min.
static bool drinking_thirsty(const Parameters *parameters, bool was_thirsty, f64 hydration, f64 temperature_core_C);

// m_d (kg/s), drinking = "rate", with the water available a and the hydration theta.
static f64 drinking_kg_s(const Parameters *parameters, f64 available, f64 hydration, f64 standard_mass_kg);

#endif
