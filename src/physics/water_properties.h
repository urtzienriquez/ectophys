// Properties of liquid water, setting water_properties:
//   polynomials  low-order polynomials, 0-40 C
//   reference    density Kell (1975), viscosity Kestin, Sokolov and Wakeham (1978),
//                conductivity Ramires et al. (1995), specific heat Jamieson et al. (1969); 0-96.85 C

#ifndef ECTOPHYS_PHYSICS_WATER_PROPERTIES_H
#define ECTOPHYS_PHYSICS_WATER_PROPERTIES_H

#include "../base/types.h"

#include "../parameters/keywords.h"

struct LiquidWater
{
    f64 conductivity_W_m_K; // k_w
    f64 viscosity_m2_s;     // nu_w, kinematic
    f64 diffusivity_m2_s;   // kappa_w, thermal
    f64 expansion_per_K;    // |beta_w|, beta_w = -(1 / rho) d rho / dT (polynomials only)
};

// The density of air-free water at 101.325 kPa (Kell 1975; kg/m3), 0-150 C.
static f64 water_density_kg_m3(f64 temperature_C);
// A temperature clamped to the range of the reference properties, 0-96.85 C (the conductivity's
// 274-370 K extrapolated by < 1 K to 0 C).
static f64 within_water_properties_C(f64 temperature_C);

// At temperature_C, clamped to the formulation's range.
static LiquidWater liquid_water(WaterProperties properties, f64 temperature_C);

#endif
