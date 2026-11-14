// Properties of dry and moist air: Tracy, Welch, Pinshow, Kearney and Porter (2016), Properties
// of air, 5th ed. (University of Wisconsin): the equations on its figures, and its routines
// DRYAIR, WETAIR and VAPPRS where they differ. e_sat is the Goff-Gratch equation.

#ifndef ECTOPHYS_PHYSICS_AIR_PROPERTIES_H
#define ECTOPHYS_PHYSICS_AIR_PROPERTIES_H

#include "../base/types.h"

struct DryAirProperties
{
    f64 density_kg_m3;                 // kg / m3
    f64 dynamic_viscosity_kg_m_s;      // kg / (m s)
    f64 kinematic_viscosity_m2_s;      // m2 / s
    f64 water_vapour_diffusivity_m2_s; // m2 / s
    f64 thermal_conductivity_W_m_K;    // W / (m K)
    f64 thermal_expansion_per_K;       // 1 / K
};

// Of dry air (molar_mass_dry_air).
static DryAirProperties dry_air_properties(f64 temperature_air_C, f64 pressure_Pa);

// The air at one moment, computed once per model evaluation.
struct AirState
{
    DryAirProperties dry;
    f64 vapour_pressure_Pa;         // Pa
    f64 vapour_density_kg_m3;       // kg / m3
    f64 moist_specific_heat_J_kg_K; // J / (kg K)
};
static AirState air_state(f64 temperature_air_C, f64 humidity_air_percent, f64 pressure_Pa);

// Saturation vapour pressure over water (or ice below 0 deg C), Pa.
static f64 saturation_vapour_pressure(f64 temperature_C);

// Water vapour density (kg / m3) at a given temperature and relative humidity (%).
static f64 vapour_density(f64 temperature_C, f64 humidity_percent);

// Water vapour density (kg / m3) at a given vapour pressure (Pa) and temperature.
static f64 vapour_density_from_pressure(f64 vapour_pressure_Pa, f64 temperature_C);

// Specific heat of moist air (J / (kg K)) at a vapour pressure (Pa) (WETAIR).
static f64 moist_air_specific_heat(f64 vapour_pressure_Pa, f64 pressure_Pa);

// Latent heat of vaporisation of water (J / kg) at a given temperature (DRYAIR).
static f64 latent_heat_of_vaporisation(f64 temperature_C);

// Standard-atmosphere pressure (Pa) at an elevation (m).
static f64 pressure_at_elevation(f64 elevation_m);

#endif
