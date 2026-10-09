// Drinking: where and when there is free water to drink, whether the animal is thirsty,
// and how fast it drinks.
//
// The water available, a in [0, 1], is a condition of each hour and place: at the surface
// that of the patterns of drinking_water (the largest of those that hold), in the water
// microhabitat 1 (free water), in a retreat 0. The patterns:
//   always  a = 1 (NicheMapR's default, raindrink = 0)
//   rain    a = 1 while the rain of the last drinking_rain_hours hours is at least
//           drinking_rain_mm (and above 0): puddles that last after the rain
//   dew     a = 1 from an hour with dew until drinking_dew_hours after the last one; dew
//           from the hourly dew fall of the environment (NicheMapR's DEW, mm/h), or where
//           there is none when the ground is at or below the dew point of the air,
//           e_air >= e_sat(T_ground)
//   hours   a = 1 in the hours of the day drinking_hours (e.g. 5-8 h, dew at dawn)
//   given   a = the hourly water available of the environment (0-1, e.g. observed), or
//           the constant drinking_water_available
// Thirst: the animal starts drinking below drinking_hydration_start and drinks until full
// (hydration 0.999), with its body temperature at or above its CT_min (as NicheMapR).
// drinking = "rate": the water drunk enters Eq. 1 as a flux,
//   m_d = a r W min(1, (1 - theta) / 0.01)   (0 at theta >= 1)
// with r = drinking_rate (fraction of the standard mass W per hour), tapering over the last
// 1% of hydration so that the integration does not chatter at full hydration.
// drinking = "refill": at the start of an hour where it can drink, a thirsty animal drinks
// at once a fraction a of its deficit, m -> m + a (W - m) (NicheMapR's instant refill when
// it rains at least raindrink).

#ifndef ECTOPHYS_PHYSIOLOGY_DRINKING_H
#define ECTOPHYS_PHYSIOLOGY_DRINKING_H

#include <vector>

#include "../core/options.h"
#include "../io/parameters.h"

namespace ectophys {

// The weather of the hours (or rows) from which the water available at the surface is
// found; empty vectors are not given.
struct DrinkingWeather {
  std::vector<double> time_s;                // from midnight of the first day
  std::vector<double> rainfall_mm;           // rain of the hour
  std::vector<double> dew_mm_h;              // dew fall
  std::vector<double> temperature_ground_C;  // for dew without dew data
  std::vector<double> temperature_air_C;
  std::vector<double> humidity_air_percent;
  std::vector<double> available;             // given, 0-1
};

// The water available at the surface in every hour of the weather (0-1).
std::vector<double> drinking_water_by_hour(const Parameters& parameters, const ModelOptions& options,
                                           const DrinkingWeather& weather);

// Whether the animal drinks in the coming hour: thirsty below drinking_hydration_start,
// until full when it already was, at or above CT_min.
bool drinking_thirsty(const Parameters& parameters, bool was_thirsty, double hydration, double temperature_core_C);

// m_d (kg/s), drinking = "rate", with the water available a and the hydration theta.
double drinking_kg_s(const Parameters& parameters, double available, double hydration, double standard_mass_kg);

}  // namespace ectophys

#endif
