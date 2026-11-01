#include "convection.h"

#include <algorithm>
#include <cmath>

#include "air_properties.h"
#include "constants.h"
#include "water_properties.h"

namespace ectophys
{

namespace
{

const double dry_air_specific_heat = 1005.7; // J / (kg K)

// free-convection Nusselt number by shape
double free_convection_nusselt(bool sphere, double grashof, double prandtl, double cube_root_prandtl)
{
    if (sphere)
    {
        // sphere, Bird, Stewart and Lightfoot (1960) p. 413:
        //   Nu_free = 2 + 0.60 Gr^(1/4) Pr^(1/3)
        return 2.0 + 0.60 * std::sqrt(std::sqrt(grashof)) * cube_root_prandtl;
    }
    // horizontal cylinder, McAdams (1954) via Kreith (1965) p. 334, in Ra = Gr Pr:
    //   Nu_free = 0.4 (Ra < 1e-5), 0.976 Ra^0.0784 (< 0.1), 1.1173 Ra^0.1344 (<= 100),
    //             0.7455 Ra^0.2167 (< 1e4), 0.5168 Ra^0.2501 (above)
    const double rayleigh = grashof * prandtl;
    if (rayleigh < 1.0e-5)
        return 0.4;
    if (rayleigh < 0.1)
        return 0.976 * std::pow(rayleigh, 0.0784);
    if (rayleigh <= 100.0)
        return 1.1173 * std::pow(rayleigh, 0.1344);
    if (rayleigh < 1.0e4)
        return 0.7455 * std::pow(rayleigh, 0.2167);
    return 0.5168 * std::pow(rayleigh, 0.2501);
}

// forced-convection Nusselt number by shape
double forced_convection_nusselt(Shape shape, double reynolds)
{
    if (shape == Shape::cylinder)
    {
        // cylinder in cross flow, McAdams (1954) p. 260:
        //   Nu_forced = 0.891 Re^0.33 (Re < 4), 0.821 Re^0.385 (< 40), 0.615 Re^0.466 (< 4000),
        //               0.174 Re^0.618 (< 40000), 0.0239 Re^0.805 (above)
        if (reynolds < 4.0)
            return 0.891 * std::pow(reynolds, 0.33);
        if (reynolds < 40.0)
            return 0.821 * std::pow(reynolds, 0.385);
        if (reynolds < 4000.0)
            return 0.615 * std::pow(reynolds, 0.466);
        if (reynolds < 40000.0)
            return 0.174 * std::pow(reynolds, 0.618);
        return 0.0239 * std::pow(reynolds, 0.805);
    }
    // all other animal shapes, McAdams (1954) p. 532: Nu_forced = 0.35 Re^0.6
    return 0.35 * std::pow(reynolds, 0.6);
}

} // namespace

double turbulence_factor(const Parameters *p, const ModelOptions *o, double length_m)
{
    if (o->turbulence != Turbulence::kowalski_mitchell)
        return 1.0;
    // the natural turbulence of wind over sparse vegetation (Kowalski and Mitchell 1976;
    // Mitchell 1976), as printed by Tracy (1982, Eq. 5, p. 282):
    //   h_c = h_c* [1.64 - 0.134 ln(z / L)]
    // h_c* the coefficient in laminar flow, z the height of the animal above the ground and L
    // the characteristic dimension; valid for 0.5 <= z / L < 100, so z / L is held in that range
    // (the factor is then 1.73 to 1.02)
    const double ratio = std::min(std::max(p->height_above_ground_m / length_m, 0.5), 100.0);
    return 1.64 - 0.134 * std::log(ratio);
}

namespace
{

// the dimensionless groups of a body of convection length `length` in the air
void air_groups(ConvectionInputs *in, double length, const Conditions *c, const AirState *air_now)
{
    in->temperature_air_C = c->temperature_air_C;
    const DryAirProperties &air = air_now->dry;
    in->length = length;
    const double speed = std::max(c->wind_speed_m_s, 1.0e-4);
    // Reynolds number: Re = v L / nu
    in->reynolds = speed * in->length / air.kinematic_viscosity;
    // Prandtl number: Pr = c_p mu / k_a
    in->prandtl = dry_air_specific_heat * air.dynamic_viscosity / air.thermal_conductivity;
    in->cube_root_prandtl = std::cbrt(in->prandtl);
    // Schmidt number: Sc = nu / D_a; Colburn analogy factor (Sc / Pr)^(1/3)
    const double schmidt = air.kinematic_viscosity / air.water_vapour_diffusivity;
    in->colburn = std::cbrt(schmidt / in->prandtl);
    // Grashof number per kelvin of skin-air difference: Gr / |T_s - T_a| = g beta L^3 / nu^2
    in->grashof_per_kelvin = gravitational_acceleration * air.thermal_expansion_coefficient * std::pow(in->length, 3) /
                             (air.kinematic_viscosity * air.kinematic_viscosity);
    in->thermal_conductivity = air.thermal_conductivity;
    in->water_vapour_diffusivity = air.water_vapour_diffusivity;
}

} // namespace

ConvectionInputs prepare_convection(const Parameters *p, const ModelOptions *o, const BodyGeometry *g,
                                    const Conditions *c, const AirState *air_now)
{
    ConvectionInputs in = {};
    air_groups(&in, g->characteristic_length, c, air_now);

    if (o->convection == Convection::tracy_frog)
    {
        // Tracy Eqs. 14 and 15, as printed (pp. 302-303), measured on wet plaster models:
        //   Sh = a Re^b,  Nu = c Re^d
        // with Sh = h_D L_sv / D_a, Nu = h_c L_sv / k_a, Re = L_sv v / nu (Symbols) and the
        // constants of Fig. 10: a, b, c, d = 0.760, 0.500, 0.880, 0.500 for Re < 2000 and
        // 0.216, 0.667, 0.258, 0.667 for Re > 2000. Evaluated as printed, then multiplied by
        // convection_enhancement (1 by default) and bounded below by free convection from a
        // sphere (convection_floor; in still air the printed forms go to zero); the air
        // properties are those of Tracy et al. 2016 (air_properties.h), where Tracy used tables
        in.mixed = false;
        if (in.reynolds < p->reynolds_transition)
        {
            in.forced_sherwood = p->sherwood_a_low * std::pow(in.reynolds, p->sherwood_b_low);
            in.forced_nusselt = p->nusselt_c_low * std::pow(in.reynolds, p->nusselt_d_low);
        }
        else
        {
            in.forced_sherwood = p->sherwood_a_high * std::pow(in.reynolds, p->sherwood_b_high);
            in.forced_nusselt = p->nusselt_c_high * std::pow(in.reynolds, p->nusselt_d_high);
        }
        in.forced_nusselt *= p->convection_enhancement;
        in.forced_sherwood *= p->convection_enhancement;
        if (o->turbulence != Turbulence::none)
        {
            const double turbulence = turbulence_factor(p, o, in.length);
            in.forced_nusselt *= turbulence;
            in.forced_sherwood *= turbulence;
        }
        // free convection from a sphere as a lower bound (still air)
        in.convection_floor = p->convection_floor;
        in.free_convection_sphere = true;
    }
    else
    { // Convection::mixed
        // mixed convection, Bird, Stewart and Lightfoot (2002) p. 445
        in.mixed = true;
        in.forced_nusselt = p->convection_enhancement * forced_convection_nusselt(o->shape, in.reynolds);
        if (o->turbulence != Turbulence::none)
            in.forced_nusselt *= turbulence_factor(p, o, in.length);
        in.forced_sherwood = 0.0; // from the mixed Nusselt number
        in.convection_floor = false;
        in.free_convection_sphere =
            o->shape == Shape::ellipsoid || (o->shape == Shape::allometric && o->shape_solid == ShapeSolid::sphere);
    }
    return in;
}

ConvectionInputs prepare_limb_convection(const Parameters *p, const ModelOptions *o, double diameter_m,
                                         const Conditions *c, const AirState *air_now)
{
    // a limb as a horizontal cylinder of its diameter in cross flow, whatever the convection
    // of the body: mixed convection of the forced (McAdams 1954 p. 260) and free (McAdams
    // 1954 via Kreith 1965) Nusselt numbers of a cylinder, with convection_enhancement and the
    // turbulence at the animal's height
    ConvectionInputs in = {};
    air_groups(&in, diameter_m, c, air_now);
    in.mixed = true;
    in.forced_nusselt = p->convection_enhancement * forced_convection_nusselt(Shape::cylinder, in.reynolds);
    if (o->turbulence != Turbulence::none)
        in.forced_nusselt *= turbulence_factor(p, o, in.length);
    in.forced_sherwood = 0.0; // from the mixed Nusselt number
    in.convection_floor = false;
    in.free_convection_sphere = false;
    return in;
}

ConvectionCoefficients convection_coefficients(const ConvectionInputs *in, double temperature_skin_C)
{
    double temperature_difference = temperature_skin_C - in->temperature_air_C;
    if (temperature_difference == 0.0)
        temperature_difference = 0.01;
    // Gr = g beta L^3 |T_s - T_a| / nu^2
    const double grashof = std::fabs(in->grashof_per_kelvin * temperature_difference);

    double nusselt = in->forced_nusselt, sherwood = in->forced_sherwood;
    if (in->mixed)
    {
        // mixed convection (Bird, Stewart and Lightfoot 2002 p. 445):
        //   Nu = (Nu_free^3 + Nu_forced^3)^(1/3)
        // and the Colburn analogy (heat and mass transfer alike): Sh = Nu (Sc / Pr)^(1/3)
        const double nusselt_free =
            free_convection_nusselt(in->free_convection_sphere, grashof, in->prandtl, in->cube_root_prandtl);
        nusselt = std::cbrt(nusselt_free * nusselt_free * nusselt_free +
                            in->forced_nusselt * in->forced_nusselt * in->forced_nusselt);
        sherwood = nusselt * in->colburn;
    }
    else if (in->convection_floor)
    {
        // Tracy's correlations bounded below by free convection from a sphere:
        //   Nu = max(Nu_forced, Nu_free),  Sh = max(Sh_forced, Nu_free (Sc / Pr)^(1/3))
        const double nusselt_free = free_convection_nusselt(true, grashof, in->prandtl, in->cube_root_prandtl);
        nusselt = std::max(nusselt, nusselt_free);
        sherwood = std::max(sherwood, nusselt_free * in->colburn);
    }

    ConvectionCoefficients result = {};
    result.reynolds = in->reynolds;
    result.nusselt = nusselt;
    result.sherwood = sherwood;
    // h_c = Nu k_a / L  (Eq. 15),  h_D = Sh D_a / L  (Eq. 14)
    result.heat_transfer_coefficient = nusselt * in->thermal_conductivity / in->length;
    result.mass_transfer_coefficient = sherwood * in->water_vapour_diffusivity / in->length;
    return result;
}

namespace
{

// The Nusselt number of a sphere in water, from Ra, Re and Pr: free convection, Churchill
// (1983):
//   Nu_free = 2 + 0.589 Ra^(1/4) / [1 + (0.469 / Pr)^(9/16)]^(4/9)
// forced convection, Whitaker (1972), without the viscosity ratio:
//   Nu_forced = 2 + (0.4 Re^(1/2) + 0.06 Re^(2/3)) Pr^0.4
// mixed convection: Nu = (Nu_free^3 + Nu_forced^3)^(1/3)
double water_nusselt(double rayleigh, double reynolds, double prandtl)
{
    const double free =
        2.0 + 0.589 * std::pow(rayleigh, 0.25) / std::pow(1.0 + std::pow(0.469 / prandtl, 9.0 / 16.0), 4.0 / 9.0);
    const double forced =
        2.0 + (0.4 * std::sqrt(reynolds) + 0.06 * std::pow(reynolds, 2.0 / 3.0)) * std::pow(prandtl, 0.4);
    return std::cbrt(free * free * free + forced * forced * forced);
}

} // namespace

double water_heat_transfer_coefficient(WaterProperties properties, double length_m, double temperature_skin_C,
                                       double temperature_water_C, double water_speed_m_s)
{
    const double gravity = 9.80665;
    // the properties of liquid water at the film temperature T_f = (T_s + T_w) / 2
    // (water_properties.h)
    const double film = 0.5 * (temperature_skin_C + temperature_water_C);
    const LiquidWater w = liquid_water(properties, film);
    const double viscosity = w.viscosity_m2_s, diffusivity = w.diffusivity_m2_s;
    // Pr = nu_w / kappa_w;  Re = v_w L / nu_w
    const double prandtl = viscosity / diffusivity;
    const double reynolds = std::max(water_speed_m_s, 0.0) * length_m / viscosity;
    double rayleigh;
    if (properties == WaterProperties::polynomials)
    {
        // Ra = g beta_w |T_s - T_w| L^3 / (nu_w kappa_w)
        const double difference = std::max(std::fabs(temperature_skin_C - temperature_water_C), 1.0e-3);
        rayleigh =
            gravity * w.expansion_per_K * difference * length_m * length_m * length_m / (viscosity * diffusivity);
    }
    else
    {
        // Churchill's Ra, as printed g beta |T_s - T_w| L^3 / (nu kappa), with beta |T_s - T_w|
        // the relative density difference, which is evaluated from Kell's densities,
        // |rho(T_w) - rho(T_s)| / rho(T_f): near the density maximum of water (about 4 C) beta
        // changes sign and beta |T_s - T_w| would not give it
        auto in_range = [](double t) { return std::min(std::max(t, 0.0), 96.85); };
        const double buoyancy = std::fabs(water_density_kg_m3(in_range(temperature_water_C)) -
                                          water_density_kg_m3(in_range(temperature_skin_C))) /
                                water_density_kg_m3(in_range(film));
        rayleigh = gravity * buoyancy * length_m * length_m * length_m / (viscosity * diffusivity);
    }
    // h_w = Nu k_w / L
    return water_nusselt(rayleigh, reynolds, prandtl) * w.conductivity_W_m_K / length_m;
}

} // namespace ectophys
