// The properties of liquid water at a temperature, by the setting water_properties:
//   polynomials  low-order polynomials in 0-40 C
//   reference    the reference correlations: the density of Kell (1975), the viscosity of
//                Kestin, Sokolov and Wakeham (1978), the conductivity of Ramires et al.
//                (1995) and the specific heat of Jamieson et al. (1969); 0-96.85 C
// (water_properties.cpp, with the equations as printed and as evaluated). They are those of
// the heat exchange with the water (convection.h) and of the water as the substrate of an
// animal in it (microhabitats.cpp).

#ifndef ECTOPHYS_PHYSICS_WATER_PROPERTIES_H
#define ECTOPHYS_PHYSICS_WATER_PROPERTIES_H

#include "../core/options.h"

namespace ectophys
{

struct LiquidWater
{
    double conductivity_W_m_K; // k_w
    double viscosity_m2_s;     // nu_w, kinematic
    double diffusivity_m2_s;   // kappa_w, thermal
    double expansion_per_K;    // beta_w = -(1 / rho) d rho / dT
};

// The properties at temperature_C, held within the range of the formulation.
LiquidWater liquid_water(WaterProperties properties, double temperature_C);

// The density of air-free water at 101.325 kPa (Kell 1975; kg/m3), 0-150 C.
double water_density_kg_m3(double temperature_C);

// The specific heat of fresh water (Jamieson et al. 1969; J / (kg K)), 0-180 C.
double water_specific_heat_J_kg_K(double temperature_C);

} // namespace ectophys

#endif
