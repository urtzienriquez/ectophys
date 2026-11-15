#include "convection.h"
#include "../base/types.h"

#include <math.h>

#include "constants.h"
#include "powers.h"
#include "water_properties.h"

const f64 dry_air_specific_heat = 1005.7; // J / (kg K)

static f64 free_convection_nusselt(bool sphere, f64 grashof, f64 prandtl, f64 cube_root_prandtl)
{
    if (sphere)
    {
        // sphere, Bird, Stewart and Lightfoot (1960) p. 413: Nu_free = 2 + 0.60 Gr^(1/4) Pr^(1/3)
        return 2.0 + 0.60 * sqrt(sqrt(grashof)) * cube_root_prandtl;
    }
    // horizontal cylinder, McAdams (1954) via Kreith (1965) p. 334, Ra = Gr Pr:
    //   Nu_free = 0.4 (Ra < 1e-5), 0.976 Ra^0.0784 (< 0.1), 1.1173 Ra^0.1344 (<= 100),
    //             0.7455 Ra^0.2167 (< 1e4), 0.5168 Ra^0.2501 (above)
    const f64 rayleigh = grashof * prandtl;
    if (rayleigh < 1.0e-5)
    {
        return 0.4;
    }
    if (rayleigh < 0.1)
    {
        return 0.976 * pow(rayleigh, 0.0784);
    }
    if (rayleigh <= 100.0)
    {
        return 1.1173 * pow(rayleigh, 0.1344);
    }
    if (rayleigh < 1.0e4)
    {
        return 0.7455 * pow(rayleigh, 0.2167);
    }
    return 0.5168 * pow(rayleigh, 0.2501);
}

static f64 forced_convection_nusselt(Shape shape, f64 reynolds)
{
    if (shape == Shape_cylinder)
    {
        // cylinder in cross flow, McAdams (1954) p. 260:
        //   Nu_forced = 0.891 Re^0.33 (Re < 4), 0.821 Re^0.385 (< 40), 0.615 Re^0.466 (< 4000),
        //               0.174 Re^0.618 (< 40000), 0.0239 Re^0.805 (above)
        if (reynolds < 4.0)
        {
            return 0.891 * pow(reynolds, 0.33);
        }
        if (reynolds < 40.0)
        {
            return 0.821 * pow(reynolds, 0.385);
        }
        if (reynolds < 4000.0)
        {
            return 0.615 * pow(reynolds, 0.466);
        }
        if (reynolds < 40000.0)
        {
            return 0.174 * pow(reynolds, 0.618);
        }
        return 0.0239 * pow(reynolds, 0.805);
    }
    // other shapes, McAdams (1954) p. 532: Nu_forced = 0.35 Re^0.6
    return 0.35 * pow(reynolds, 0.6);
}

static f64 turbulence_factor(const Parameters *pars, const ModelOptions *opts, f64 length_m)
{
    if (opts->turbulence != Turbulence_kowalski_mitchell)
    {
        return 1.0;
    }
    // natural turbulence (Kowalski and Mitchell 1976; Tracy 1982, Eq. 5, p. 282):
    //   h_c = h_c* [1.64 - 0.134 ln(z / L)],  z / L held in its valid range 0.5 to 100
    const f64 ratio = minimum(maximum(pars->height_above_ground_m / length_m, 0.5), 100.0);
    return 1.64 - 0.134 * log(ratio);
}

static void set_air_flow_groups(ConvectionInputs *in, f64 length, const Conditions *conditions, const AirState *air_now)
{
    in->temperature_air_C = conditions->temperature_air_C;
    const DryAirProperties *air = &air_now->dry;
    in->length_m = length;
    const f64 speed = maximum(conditions->wind_speed_m_s, 1.0e-4);
    // Re = v L / nu
    in->reynolds = speed * in->length_m / air->kinematic_viscosity_m2_s;
    // Pr = c_p mu / k_a
    in->prandtl = dry_air_specific_heat * air->dynamic_viscosity_kg_m_s / air->thermal_conductivity_W_m_K;
    in->cube_root_prandtl = cbrt(in->prandtl);
    // Sc = nu / D_a; Colburn factor (Sc / Pr)^(1/3)
    const f64 schmidt = air->kinematic_viscosity_m2_s / air->water_vapour_diffusivity_m2_s;
    in->colburn = cbrt(schmidt / in->prandtl);
    // Gr / |T_s - T_a| = g beta L^3 / nu^2
    in->grashof_per_K = gravitational_acceleration * air->thermal_expansion_per_K * cube(in->length_m) /
                        (air->kinematic_viscosity_m2_s * air->kinematic_viscosity_m2_s);
    in->thermal_conductivity_W_m_K = air->thermal_conductivity_W_m_K;
    in->water_vapour_diffusivity_m2_s = air->water_vapour_diffusivity_m2_s;
}

static ConvectionInputs prepare_convection(const Parameters *pars, const ModelOptions *opts,
                                           const BodyGeometry *geometry, const Conditions *conditions,
                                           const AirState *air)
{
    ConvectionInputs in = {};
    set_air_flow_groups(&in, geometry->characteristic_length_m, conditions, air);

    if (opts->convection == Convection_tracy_frog)
    {
        // Tracy Eqs. 14-15 (pp. 302-303; wet plaster models), Fig. 10: Sh = a Re^b, Nu = c Re^d,
        // a, b, c, d = 0.760, 0.500, 0.880, 0.500 (Re < 2000), 0.216, 0.667, 0.258, 0.667 (above);
        // times convection_enhancement, floored by free convection (still air gives zero); not mixed
        if (in.reynolds < pars->reynolds_transition)
        {
            in.forced_sherwood = pars->sherwood_a_low * pow(in.reynolds, pars->sherwood_b_low);
            in.forced_nusselt = pars->nusselt_c_low * pow(in.reynolds, pars->nusselt_d_low);
        }
        else
        {
            in.forced_sherwood = pars->sherwood_a_high * pow(in.reynolds, pars->sherwood_b_high);
            in.forced_nusselt = pars->nusselt_c_high * pow(in.reynolds, pars->nusselt_d_high);
        }
        in.forced_nusselt *= pars->convection_enhancement;
        in.forced_sherwood *= pars->convection_enhancement;
        const f64 turbulence = turbulence_factor(pars, opts, in.length_m);
        in.forced_nusselt *= turbulence;
        in.forced_sherwood *= turbulence;
        in.convection_floor = pars->convection_floor; // a sphere's free convection (convection_coefficients)
    }
    else
    {
        // Bird, Stewart and Lightfoot (2002) p. 445
        in.mixed = true;
        in.forced_nusselt = pars->convection_enhancement * forced_convection_nusselt(opts->shape, in.reynolds) *
                            turbulence_factor(pars, opts, in.length_m);
        // forced_sherwood 0: Sh from the mixed Nusselt number
        in.free_convection_sphere = opts->shape == Shape_ellipsoid ||
                                    (opts->shape == Shape_allometric && opts->shape_solid == ShapeSolid_sphere);
    }
    return in;
}

static ConvectionInputs prepare_limb_convection(const Parameters *pars, const ModelOptions *opts, f64 diameter_m,
                                                const Conditions *conditions, const AirState *air)
{
    // a limb: a horizontal cylinder in cross flow (McAdams 1954), mixed, whatever the body's convection
    ConvectionInputs in = {};
    set_air_flow_groups(&in, diameter_m, conditions, air);
    in.mixed = true;
    in.forced_nusselt = pars->convection_enhancement * forced_convection_nusselt(Shape_cylinder, in.reynolds) *
                        turbulence_factor(pars, opts, in.length_m);
    // forced_sherwood 0: Sh from the mixed Nusselt number; a cylinder's free convection
    return in;
}

static ConvectionCoefficients convection_coefficients(const ConvectionInputs *inputs, f64 temperature_skin_C)
{
    f64 temperature_difference = temperature_skin_C - inputs->temperature_air_C;
    if (temperature_difference == 0.0)
    {
        temperature_difference = 0.01;
    }
    // Gr = g beta L^3 |T_s - T_a| / nu^2
    const f64 grashof = fabs(inputs->grashof_per_K * temperature_difference);

    f64 nusselt = inputs->forced_nusselt, sherwood = inputs->forced_sherwood;
    if (inputs->mixed)
    {
        // Nu = (Nu_free^3 + Nu_forced^3)^(1/3) (Bird, Stewart and Lightfoot 2002 p. 445);
        // Colburn analogy: Sh = Nu (Sc / Pr)^(1/3)
        const f64 nusselt_free = free_convection_nusselt(inputs->free_convection_sphere, grashof, inputs->prandtl,
                                                         inputs->cube_root_prandtl);
        nusselt = cbrt(nusselt_free * nusselt_free * nusselt_free +
                       inputs->forced_nusselt * inputs->forced_nusselt * inputs->forced_nusselt);
        sherwood = nusselt * inputs->colburn;
    }
    else if (inputs->convection_floor)
    {
        // Nu = max(Nu_forced, Nu_free),  Sh = max(Sh_forced, Nu_free (Sc / Pr)^(1/3))
        const f64 nusselt_free = free_convection_nusselt(true, grashof, inputs->prandtl, inputs->cube_root_prandtl);
        nusselt = maximum(nusselt, nusselt_free);
        sherwood = maximum(sherwood, nusselt_free * inputs->colburn);
    }

    ConvectionCoefficients result = {};
    result.reynolds = inputs->reynolds;
    // h_c = Nu k_a / L  (Eq. 15),  h_D = Sh D_a / L  (Eq. 14)
    result.heat_transfer_coefficient_W_m2_K = nusselt * inputs->thermal_conductivity_W_m_K / inputs->length_m;
    result.mass_transfer_coefficient_m_s = sherwood * inputs->water_vapour_diffusivity_m2_s / inputs->length_m;
    return result;
}

// Nusselt number of a sphere in water:
//   free, Churchill (1983): Nu_free = 2 + 0.589 Ra^(1/4) / [1 + (0.469 / Pr)^(9/16)]^(4/9)
//   forced, Whitaker (1972), no viscosity ratio: Nu_forced = 2 + (0.4 Re^(1/2) + 0.06 Re^(2/3)) Pr^0.4
//   mixed: Nu = (Nu_free^3 + Nu_forced^3)^(1/3)
static f64 water_nusselt(f64 rayleigh, f64 reynolds, f64 prandtl)
{
    const f64 free = 2.0 + 0.589 * sqrt(sqrt(rayleigh)) / pow(1.0 + pow(0.469 / prandtl, 9.0 / 16.0), 4.0 / 9.0);
    const f64 forced = 2.0 + (0.4 * sqrt(reynolds) + 0.06 * cbrt(reynolds * reynolds)) * pow(prandtl, 0.4);
    return cbrt(free * free * free + forced * forced * forced);
}

// clamped to the range of the water properties, 0-96.85 C
static f64 clamped_to_water_range(f64 temperature_C)
{
    return minimum(maximum(temperature_C, 0.0), 96.85);
}

static f64 water_heat_transfer_coefficient(WaterProperties properties, f64 length_m, f64 temperature_skin_C,
                                           f64 temperature_water_C, f64 water_speed_m_s)
{
    // film temperature T_f = (T_s + T_w) / 2
    const f64 film = 0.5 * (temperature_skin_C + temperature_water_C);
    const LiquidWater water = liquid_water(properties, film);
    const f64 viscosity = water.viscosity_m2_s, diffusivity = water.diffusivity_m2_s;
    // Pr = nu_w / kappa_w;  Re = v_w L / nu_w
    const f64 prandtl = viscosity / diffusivity;
    const f64 reynolds = maximum(water_speed_m_s, 0.0) * length_m / viscosity;
    f64 rayleigh;
    if (properties == WaterProperties_polynomials)
    {
        // Ra = g beta_w |T_s - T_w| L^3 / (nu_w kappa_w)
        const f64 difference = maximum(fabs(temperature_skin_C - temperature_water_C), 1.0e-3);
        rayleigh = gravitational_acceleration * water.expansion_per_K * difference * length_m * length_m * length_m /
                   (viscosity * diffusivity);
    }
    else
    {
        // beta |T_s - T_w| evaluated as |rho(T_w) - rho(T_s)| / rho(T_f) (Kell): beta changes sign
        // near 4 C
        const f64 buoyancy = fabs(water_density_kg_m3(clamped_to_water_range(temperature_water_C)) -
                                  water_density_kg_m3(clamped_to_water_range(temperature_skin_C))) /
                             water_density_kg_m3(clamped_to_water_range(film));
        rayleigh = gravitational_acceleration * buoyancy * length_m * length_m * length_m / (viscosity * diffusivity);
    }
    // h_w = Nu k_w / L
    return water_nusselt(rayleigh, reynolds, prandtl) * water.conductivity_W_m_K / length_m;
}
