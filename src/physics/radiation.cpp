#include "radiation.h"
#include "../core/types.h"

#include <math.h>

#include "air_properties.h"
#include "constants.h"
#include "powers.h"

static f64 brunt_sky_radiation(f64 temperature_air_C, f64 vapour_pressure_Pa)
{
    // Brunt (1932): R_sky = sigma T_a^4 (0.52 + 0.065 sqrt(e_a)),  e_a in mb
    const f64 vapour_pressure_mb = maximum(vapour_pressure_Pa / 100.0, 0.0);
    const f64 sky_emissivity = 0.52 + 0.065 * sqrt(vapour_pressure_mb);
    return sky_emissivity * stefan_boltzmann_constant * fourth_power(celsius_to_kelvin(temperature_air_C));
}

static f64 brutsaert_sky_radiation(f64 temperature_air_C, f64 vapour_pressure_Pa)
{
    // Brutsaert (1975), Tracy (1982, Eq. D8, p. 320): R_s = (0.286 p_w^0.14) sigma (t_a + T_0)^4,
    // p_w in Pa (Tracy's Appendix A)
    const f64 sky_emissivity = 0.286 * pow(maximum(vapour_pressure_Pa, 0.0), 0.14);
    return sky_emissivity * stefan_boltzmann_constant * fourth_power(celsius_to_kelvin(temperature_air_C));
}

static AbsorbedRadiation absorbed_radiation(const Parameters *p, const ModelOptions *o, const BodyGeometry *g,
                                            const Conditions *c, const AirState *air)
{
    AbsorbedRadiation q = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (!isnan(c->radiation_absorbed_W_m2))
    {
        // Q_abs = q F A_s
        q.total = c->radiation_absorbed_W_m2 * p->view_factor * g->exposed_area;
        return q;
    }
    // f_sun = 1 - c + c t
    const f64 cover = minimum(maximum(c->cover_fraction, 0.0), 1.0);
    const f64 sun_reaching = (1.0 - cover) + cover * c->cover_transmissivity;
    const f64 direct = maximum(c->solar_direct_W_m2, 0.0);       // S
    const f64 scattered = maximum(c->solar_scattered_W_m2, 0.0); // s
    const f64 zenith = c->zenith_deg;                            // z
    const f64 sun_up = zenith < 90.0 ? 1.0 : 0.0;
    const f64 cos_zenith = cos(minimum(zenith, 90.0) * pi / 180.0);

    // Eq. 5, direct: printed a1 A1 S; here a A_sil S f_sun (silhouette, Eq. 11)
    q.solar_direct = p->solar_absorptivity * silhouette_area(p, o, g, zenith) * direct * sun_up * sun_reaching;
    // scattered: printed a2 A2 s; here a F A_upper s f_sun
    q.solar_scattered = p->solar_absorptivity * p->view_factor * g->upper_half_area * scattered * sun_reaching;
    // reflected: printed a3 r A3 (S + s); here a F A_lower r (S cos z + s) f_sun
    q.solar_reflected = p->solar_absorptivity * p->view_factor * g->lower_half_area * c->ground_reflectivity *
                        (direct * cos_zenith * sun_up + scattered) * sun_reaching;

    // R_sky: given, or sky_radiation; the cover radiates sigma T_a^4. R_g: given, or
    // epsilon_g sigma T_g^4 (Tracy 1982, Eq. D7, prints (1 - r) sigma (t_g + T_0)^4)
    const f64 sky = !isnan(c->longwave_sky_W_m2) ? c->longwave_sky_W_m2
                    : o->sky_radiation == SkyRadiation_brutsaert
                        ? brutsaert_sky_radiation(c->temperature_air_C, air->vapour_pressure)
                        : brunt_sky_radiation(c->temperature_air_C, air->vapour_pressure);
    const f64 cover_radiation = stefan_boltzmann_constant * fourth_power(celsius_to_kelvin(c->temperature_air_C));
    const f64 ground = isnan(c->longwave_ground_W_m2) ? p->ground_emissivity * stefan_boltzmann_constant *
                                                            fourth_power(celsius_to_kelvin(c->temperature_substrate_C))
                                                      : c->longwave_ground_W_m2;
    // sky thermal: printed alpha sigma A6 R_s; here alpha F A_upper [(1 - c) R_sky + c sigma T_a^4]
    q.longwave_sky = p->longwave_absorptivity * p->view_factor * g->upper_half_area *
                     ((1.0 - cover) * sky + cover * cover_radiation);
    // ground thermal: printed alpha sigma A5 R_g; here alpha F A_lower R_g
    q.longwave_ground = p->longwave_absorptivity * p->view_factor * g->lower_half_area * ground;

    // Q_abs, the sum of the terms of Eq. 5
    q.total = q.solar_direct + q.solar_scattered + q.solar_reflected + q.longwave_sky + q.longwave_ground;
    return q;
}
