// Properties of dry and moist air.
// Ported from the air-property routines of NicheMapR (Kearney and Porter 2017), which
// follow Tracy, Welch, Pinshow, Kearney and Porter (2016) "Properties of air" and, for the
// saturation vapour pressure, Goff and Gratch.

#ifndef ECTOPHYS_PHYSICS_AIR_PROPERTIES_H
#define ECTOPHYS_PHYSICS_AIR_PROPERTIES_H

namespace ectophys {

struct DryAirProperties {
  double density;                      // kg / m3
  double dynamic_viscosity;            // kg / (m s)
  double kinematic_viscosity;          // m2 / s
  double water_vapour_diffusivity;     // m2 / s
  double thermal_conductivity;         // W / (m K)
  double latent_heat_of_vaporisation;  // J / kg
  double thermal_expansion_coefficient;// 1 / K
};

// Gas fractions are percentages (20.95, 79.02, 0.03).
DryAirProperties dry_air_properties(double air_temperature, double pressure,
                                    double oxygen_percent = 20.95,
                                    double nitrogen_percent = 79.02,
                                    double carbon_dioxide_percent = 0.03);

// The air at the conditions of one moment, computed once per model evaluation and
// shared by convection, evaporation, radiation and respiration.
struct AirState {
  DryAirProperties dry;
  double saturation_vapour_pressure;  // Pa, at air temperature
  double vapour_pressure;             // Pa
  double vapour_density;              // kg / m3
  double moist_specific_heat;         // J / (kg K)
};
AirState air_state(double air_temperature, double humidity_percent, double pressure);

// Saturation vapour pressure over water (or ice below 0 deg C), Pa.
double saturation_vapour_pressure(double temperature);

// Water vapour density (kg / m3) at a given temperature and relative humidity (%).
double vapour_density(double temperature, double humidity_percent);

// Water vapour density (kg / m3) at a given vapour pressure (Pa) and temperature.
double vapour_density_from_pressure(double vapour_pressure, double temperature);

// Specific heat of moist air (J / (kg K)) at a vapour pressure (Pa), from WETAIR.
double moist_air_specific_heat(double vapour_pressure, double pressure);

// Latent heat of vaporisation of water (J / kg) at a given temperature (DRYAIR).
double latent_heat_of_vaporisation(double temperature);

// Standard-atmosphere pressure (Pa) at an elevation (m).
double pressure_at_elevation(double elevation);

}  // namespace ectophys

#endif
