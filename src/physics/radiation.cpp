#include "radiation.h"

#include <algorithm>
#include <cmath>

#include "air_properties.h"
#include "constants.h"

namespace ectophys
{

double brunt_sky_radiation(double temperature_air_C, double vapour_pressure_Pa)
{
    // Brunt (1932), as used by Tracy (1976):
    //   R_sky = sigma T_a^4 (0.52 + 0.065 sqrt(e_a)),  e_a in mb
    const double vapour_pressure_mb = vapour_pressure_Pa / 100.0;
    const double sky_emissivity = 0.52 + 0.065 * std::sqrt(vapour_pressure_mb);
    return sky_emissivity * stefan_boltzmann_constant * std::pow(celsius_to_kelvin(temperature_air_C), 4);
}

double brutsaert_sky_radiation(double temperature_air_C, double vapour_pressure_Pa)
{
    // Brutsaert (1975), as printed by Tracy (1982, Eq. D8, p. 320):
    //   R_s = (0.286 p_w^0.14) sigma (t_a + T_0)^4,  p_w the vapour pressure at 2 m
    // evaluated as printed with p_w in Pa (Tracy's Appendix A): for 1000 Pa the sky
    // emissivity is 0.286 x 1000^0.14 = 0.75 (Brutsaert's 1.24 (e/T)^(1/7), e in mb, gives
    // 0.76 at 15 C)
    const double sky_emissivity = 0.286 * std::pow(std::max(vapour_pressure_Pa, 0.0), 0.14);
    return sky_emissivity * stefan_boltzmann_constant * std::pow(celsius_to_kelvin(temperature_air_C), 4);
}

AbsorbedRadiation absorbed_radiation(const Parameters *p, const ModelOptions *o, const BodyGeometry *g,
                                     const Conditions *c, const AirState *air)
{
    AbsorbedRadiation q{0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (!std::isnan(c->radiation_absorbed_W_m2))
    {
        // Tracy's tables give Q_abs per unit area q: Q_abs = q F A_s
        q.total = c->radiation_absorbed_W_m2 * p->view_factor * g->exposed_area;
        return q;
    }
    // fraction of the sunlight that reaches the animal through a cover of fraction c and
    // transmissivity t: f_sun = 1 - c + c t
    const double cover = std::min(std::max(c->cover_fraction, 0.0), 1.0);
    const double sun_reaching = (1.0 - cover) + cover * c->cover_transmissivity;
    const double direct = std::max(c->solar_direct_W_m2, 0.0);       // S
    const double scattered = std::max(c->solar_scattered_W_m2, 0.0); // s
    const double zenith = c->zenith_deg;                             // z
    const double sun_up = zenith < 90.0 ? 1.0 : 0.0;
    const double cos_zenith = std::cos(std::min(zenith, 90.0) * pi / 180.0);

    // Eq. 5, direct beam: printed a1 A1 S; here a A_sil S f_sun, A1 the silhouette (Eq. 11)
    q.solar_direct = p->solar_absorptivity * silhouette_area(p, o, g, zenith) * direct * sun_up * sun_reaching;
    // Eq. 5, scattered skylight: printed a2 A2 s; here a F A_upper s f_sun
    q.solar_scattered = p->solar_absorptivity * p->view_factor * g->upper_half_area * scattered * sun_reaching;
    // Eq. 5, sunlight reflected by the ground onto the lower half: printed a3 r A3 (S + s);
    // here a F A_lower r (S cos z + s) f_sun (S cos z is the beam on level ground)
    q.solar_reflected = p->solar_absorptivity * p->view_factor * g->lower_half_area * c->ground_reflectivity *
                        (direct * cos_zenith * sun_up + scattered) * sun_reaching;

    // R_sky: given, or the clear sky of sky_radiation (Brunt, or Brutsaert); the cover
    // radiates as a black body at air temperature, sigma T_a^4; R_g: given, or the ground at
    // the substrate temperature with the emissivity ground_emissivity (Tracy 1982, Eq. D7, as
    // printed: R_g = (1 - r) sigma (t_g + T_0)^4; evaluated as epsilon_g sigma T_g^4, with
    // epsilon_g = 1 by default, a black body, and 1 - r where Tracy's form is wanted)
    const double sky = !std::isnan(c->longwave_sky_W_m2) ? c->longwave_sky_W_m2
                       : o->sky_radiation == SkyRadiation::brutsaert
                           ? brutsaert_sky_radiation(c->temperature_air_C, air->vapour_pressure)
                           : brunt_sky_radiation(c->temperature_air_C, air->vapour_pressure);
    const double cover_radiation = stefan_boltzmann_constant * std::pow(celsius_to_kelvin(c->temperature_air_C), 4);
    const double ground = std::isnan(c->longwave_ground_W_m2)
                              ? p->ground_emissivity * stefan_boltzmann_constant *
                                    std::pow(celsius_to_kelvin(c->temperature_substrate_C), 4)
                              : c->longwave_ground_W_m2;
    // Eq. 5, thermal radiation from the sky (and cover) on the upper half: printed
    // alpha sigma A6 R_s; here alpha F A_upper [(1 - c) R_sky + c sigma T_a^4]
    q.longwave_sky = p->longwave_absorptivity * p->view_factor * g->upper_half_area *
                     ((1.0 - cover) * sky + cover * cover_radiation);
    // Eq. 5, thermal radiation from the ground on the lower half: printed alpha sigma A5 R_g;
    // here alpha F A_lower R_g
    q.longwave_ground = p->longwave_absorptivity * p->view_factor * g->lower_half_area * ground;

    // Q_abs, the sum of the terms of Eq. 5 (the printed a4 t A4 (S + s) is in f_sun, radiation.h)
    q.total = q.solar_direct + q.solar_scattered + q.solar_reflected + q.longwave_sky + q.longwave_ground;
    return q;
}

} // namespace ectophys
