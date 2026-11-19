// Drinking: free water available a (0-1; at the surface the largest of the drinking_water patterns,
// 1 in water, 0 in a retreat), thirst, and the rate or refill.

#ifndef ECTOPHYS_PHYSIOLOGY_DRINKING_H
#define ECTOPHYS_PHYSIOLOGY_DRINKING_H

// Hourly weather for the surface water; empty arrays are not given.
struct DrinkingWeather
{
    F64Array time_s; // of the hours of the table or microclimate
    F64Array hour;   // of the day, 0-23 (empty: from time_s)
    F64Array rainfall_mm;
    F64Array dew_mm_h;
    F64Array temperature_substrate_C; // the ground, for dew without dew data
    F64Array temperature_air_C;
    F64Array humidity_air_percent;
    F64Array drinking_water_available; // given, 0-1
};

// Whether the animal drinks in the coming hour: from below drinking_hydration_start until 0.999,
// at CT_min or warmer (NicheMapR).
static bool is_thirsty(const Parameters *pars, bool was_thirsty, f64 hydration, f64 temperature_core_C);
// m_d (kg/s), drinking = "rate".
static f64 drinking_kg_s(const Parameters *pars, f64 available, f64 hydration, f64 standard_mass_kg);
// drinking = refill: m -> m + a (W - m) at the start of an hour (NicheMapR's raindrink), kg.
static f64 refill_kg(f64 available, f64 standard_mass_kg, f64 body_mass_kg);

// The animal drinks, or the ground is wet (soil_water_uptake).
static bool needs_surface_water(bool drinks, const Parameters *pars);
// The table with the water available at the surface in every row (drinking_water_available, 0-1,
// by drinking_water), in the arena; the place of each hour takes its share (drinking_water_in).
static EnvironmentTable table_with_drinking_water(const Parameters *pars, const EnvironmentTable *table, Arena *arena);

// The water to drink at the surface of a microclimate every hour (ground: the open soil surface).
static F64Array surface_drinking_water(const Parameters *pars, const Habitat *habitat, Arena *arena);

#endif
