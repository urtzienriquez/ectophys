// Properties of dry and moist air, after Tracy, Welch, Pinshow, Kearney and Porter (2016),
// Properties of air: a manual for use in biophysical ecology, 5th edition (University of
// Wisconsin, Madison): the equations printed on its figures (from the Smithsonian
// Meteorological Tables, List 1971, but for two regressions) and its routines DRYAIR,
// WETAIR and VAPPRS, which come with the manual and which are evaluated here where they
// differ from the printed equations (air_properties.cpp). The saturation vapour pressure is
// the Goff-Gratch equation, which the manual uses but does not print.

#ifndef ECTOPHYS_PHYSICS_AIR_PROPERTIES_H
#define ECTOPHYS_PHYSICS_AIR_PROPERTIES_H

#include "../core/types.h"

struct DryAirProperties
{
    f64 density;                       // kg / m3
    f64 dynamic_viscosity;             // kg / (m s)
    f64 kinematic_viscosity;           // m2 / s
    f64 water_vapour_diffusivity;      // m2 / s
    f64 thermal_conductivity;          // W / (m K)
    f64 latent_heat_of_vaporisation;   // J / kg
    f64 thermal_expansion_coefficient; // 1 / K
};

// Gas fractions are percentages (20.95, 79.02, 0.03).
static DryAirProperties dry_air_properties(f64 air_temperature, f64 pressure, f64 oxygen_percent, f64 nitrogen_percent,
                                           f64 carbon_dioxide_percent);

// The air at the conditions of one moment, computed once per model evaluation and
// shared by convection, evaporation, radiation and respiration.
struct AirState
{
    DryAirProperties dry;
    f64 saturation_vapour_pressure; // Pa, at air temperature
    f64 vapour_pressure;            // Pa
    f64 vapour_density;             // kg / m3
    f64 moist_specific_heat;        // J / (kg K)
};
static AirState air_state(f64 air_temperature, f64 humidity_percent, f64 pressure);

// Saturation vapour pressure over water (or ice below 0 deg C), Pa.
static f64 saturation_vapour_pressure(f64 temperature);

// Water vapour density (kg / m3) at a given temperature and relative humidity (%).
static f64 vapour_density(f64 temperature, f64 humidity_percent);

// Water vapour density (kg / m3) at a given vapour pressure (Pa) and temperature.
static f64 vapour_density_from_pressure(f64 vapour_pressure, f64 temperature);

// Specific heat of moist air (J / (kg K)) at a vapour pressure (Pa), from WETAIR.
static f64 moist_air_specific_heat(f64 vapour_pressure, f64 pressure);

// Latent heat of vaporisation of water (J / kg) at a given temperature (DRYAIR).
static f64 latent_heat_of_vaporisation(f64 temperature);

// Standard-atmosphere pressure (Pa) at an elevation (m).
static f64 pressure_at_elevation(f64 elevation);

#endif
