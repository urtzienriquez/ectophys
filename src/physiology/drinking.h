// Drinking: free water available, thirst, and the rate.
//
// Water available a in [0, 1]: at the surface the largest of the drinking_water patterns that
// hold; 1 in the water microhabitat; 0 in a retreat. Patterns:
//   always  a = 1
//   rain    a = 1 while the rain of the last drinking_rain_h is >= drinking_rain_mm (> 0)
//   dew     a = 1 from an hour with dew until drinking_dew_h after the last; dew from the
//           dew fall (NicheMapR DEW, mm/h), or else e_air >= e_sat(T_ground)
//   hours   a = 1 in drinking_hours (e.g. 5-8 h)
//   given   a = the environment's hourly value (0-1), or drinking_water_available
// Thirst: starts below drinking_hydration_start, drinks until 0.999, body temperature >= CT_min
// (NicheMapR).
// drinking = "rate": m_d = a r W min(1, (1 - theta) / 0.01) in Eq. 1 (0 at theta >= 1),
// r = drinking_rate_per_h (fraction of W per hour); the taper avoids chatter at full hydration.
// drinking = "refill": at the start of an hour, m -> m + a (W - m) (after NicheMapR's raindrink).

#ifndef ECTOPHYS_PHYSIOLOGY_DRINKING_H
#define ECTOPHYS_PHYSIOLOGY_DRINKING_H

#include "../base/types.h"

#include "../base/arena.h"
#include "../environment/conditions.h"
#include "../environment/microhabitats.h"
#include "../parameters/options.h"
#include "../parameters/parameters.h"

// Hourly weather for the surface water; empty arrays are not given.
struct DrinkingWeather
{
    F64Array time_s;                  // of the hours of the table or microclimate
    F64Array hour;                    // of the day, 0-23 (empty: not given; then from time_s)
    F64Array rainfall_mm;             // rain of the hour
    F64Array dew_mm_h;                // dew fall
    F64Array temperature_substrate_C; // the ground, for dew without dew data
    F64Array temperature_air_C;
    F64Array humidity_air_percent;
    F64Array drinking_water_available; // given, 0-1
};

// Whether the animal drinks in the coming hour.
static bool is_thirsty(const Parameters *pars, bool was_thirsty, f64 hydration, f64 temperature_core_C);
// m_d (kg/s), drinking = "rate".
static f64 drinking_kg_s(const Parameters *pars, f64 available, f64 hydration, f64 standard_mass_kg);
// A refill (drinking = refill): the water available there (0-1) times what the body lacks, a (W - m) (kg).
static f64 refill_kg(f64 available, f64 standard_mass_kg, f64 body_mass_kg);

// whether a run needs the water at the surface: the animal drinks, or the ground is wet (soil_water_uptake)
static bool needs_surface_water(bool drinks, const ModelOptions *opts);
// The table with the water available at the surface in every row (drinking_water_available, 0-1,
// by drinking_water), in the arena; the place of each hour takes its share (drinking_water_in).
static EnvironmentTable table_with_drinking_water(const Parameters *pars, const ModelOptions *opts,
                                                  const EnvironmentTable *table, Arena *arena);

// The water to drink at the surface of a microclimate every hour (the ground: the open soil
// surface).
static F64Array surface_drinking_water(const Parameters *pars, const ModelOptions *opts, const Habitat *habitat,
                                       Arena *arena);

#endif
