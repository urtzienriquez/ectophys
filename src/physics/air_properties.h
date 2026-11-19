// Properties of dry and moist air: Tracy, Welch, Pinshow, Kearney and Porter (2016), Properties
// of air, 5th ed. (University of Wisconsin): the equations on its figures, and its routines
// DRYAIR, WETAIR and VAPPRS where they differ. e_sat is the Goff-Gratch equation.

#ifndef ECTOPHYS_PHYSICS_AIR_PROPERTIES_H
#define ECTOPHYS_PHYSICS_AIR_PROPERTIES_H

struct DryAirProperties
{
    f64 density_kg_m3;
    f64 dynamic_viscosity_kg_m_s;
    f64 kinematic_viscosity_m2_s;
    f64 water_vapour_diffusivity_m2_s;
    f64 thermal_conductivity_W_m_K;
    f64 thermal_expansion_per_K;
};

// Computed once per model evaluation.
struct AirState
{
    DryAirProperties dry;
    f64 vapour_pressure_Pa;
    f64 vapour_density_kg_m3;
    f64 moist_specific_heat_J_kg_K;
};
// Over water, or ice below 0 C; Pa.
static f64 saturation_vapour_pressure(f64 temperature_C);
// e = e_sat(T) h / 100
static f64 vapour_pressure_Pa(f64 temperature_C, f64 humidity_percent);
// Water vapour density, kg / m3.
static f64 vapour_density_from_pressure(f64 vapour_pressure_Pa, f64 temperature_C);

static AirState air_state(f64 temperature_air_C, f64 humidity_air_percent, f64 pressure_Pa);

// J / kg (DRYAIR).
static f64 latent_heat_of_vaporisation(f64 temperature_C);

// Standard atmosphere, Pa.
static f64 pressure_at_elevation(f64 elevation_m);

#endif
