// Convection of heat and vapour between skin and air (setting "convection": tracy_frog or mixed),
// and of heat between skin and water; each correlation is cited in convection.cpp.

#ifndef ECTOPHYS_PHYSICS_CONVECTION_H
#define ECTOPHYS_PHYSICS_CONVECTION_H

// tracy_frog: Sh = h_D L / D_a = a Re^b, Nu = h_c L / k_a = c Re^d, Re = v L / nu (Tracy Eqs.
// 14, 15). L is the shape's convection length (L_sv for allometric with Tracy's correlations).
struct ConvectionCoefficients
{
    f64 heat_transfer_coefficient_W_m2_K; // h_c, W / (m2 K)
    f64 mass_transfer_coefficient_m_s;    // h_D, m / s
    f64 reynolds;                         // Re
};
// The parts independent of skin temperature, so solving Eq. 6 for T_s only recomputes free
// convection.
struct ConvectionInputs
{
    f64 temperature_air_C;
    f64 length_m; // L
    f64 reynolds; // Re
    f64 prandtl;  // Pr
    f64 cube_root_prandtl;
    f64 churchill_chu_prandtl;         // of a cylinder's free convection (NaN for a sphere)
    f64 colburn;                       // (Sc / Pr)^(1/3)
    f64 grashof_per_K;                 // Gr / |T_s - T_a|
    f64 thermal_conductivity_W_m_K;    // k_a
    f64 water_vapour_diffusivity_m2_s; // D_a
    f64 forced_nusselt;
    f64 forced_sherwood;
    bool mixed;                  // mixed free and forced convection
    bool convection_floor;       // Tracy's correlations floored by free convection
    bool free_convection_sphere; // sphere (else horizontal cylinder) free convection
};
static ConvectionInputs convection_terms(const Parameters *pars, const BodyGeometry *geometry,
                                         const Conditions *conditions, const AirState *air);
// A limb: a cylinder of diameter_m in cross flow.
static ConvectionInputs limb_convection_terms(const Parameters *pars, f64 diameter_m, const Conditions *conditions,
                                              const AirState *air);
static ConvectionCoefficients convection_coefficients(const ConvectionInputs *inputs, f64 temperature_skin_C);

// h_w (W / (m2 K)) between a body of convection length L and water, with water properties at the
// film temperature.
static f64 water_heat_transfer_coefficient(WaterProperties properties, f64 length_m, f64 temperature_skin_C,
                                           f64 temperature_water_C, f64 water_speed_m_s);

#endif
