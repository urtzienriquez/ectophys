#include "radiation.h"
#include "../base/types.h"

#include <math.h>

#include "constants.h"
#include "powers.h"

static f64 emitted_longwave_W_m2(f64 emissivity, f64 temperature_C)
{
    return emissivity * stefan_boltzmann_constant * fourth_power(celsius_to_kelvin(temperature_C));
}

static f64 brunt_sky_radiation(f64 temperature_air_C, f64 vapour_pressure_Pa)
{
    // Brunt (1932): R_sky = sigma T_a^4 (0.52 + 0.065 sqrt(e_a)),  e_a in mb
    const f64 vapour_pressure_mb = maximum(vapour_pressure_Pa / 100.0, 0.0);
    const f64 sky_emissivity = 0.52 + 0.065 * sqrt(vapour_pressure_mb);
    return emitted_longwave_W_m2(sky_emissivity, temperature_air_C);
}

static f64 brutsaert_sky_radiation(f64 temperature_air_C, f64 vapour_pressure_Pa)
{
    // Brutsaert (1975), Tracy (1982, Eq. D8, p. 320): R_s = (0.286 p_w^0.14) sigma (t_a + T_0)^4,
    // p_w in Pa (Tracy's Appendix A)
    const f64 sky_emissivity = 0.286 * pow(maximum(vapour_pressure_Pa, 0.0), 0.14);
    return emitted_longwave_W_m2(sky_emissivity, temperature_air_C);
}

static AbsorbedRadiation absorbed_radiation(const Parameters *pars, const ModelOptions *opts,
                                            const BodyGeometry *geometry, const Conditions *conditions,
                                            const AirState *air)
{
    AbsorbedRadiation result = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (!isnan(conditions->radiation_absorbed_W_m2))
    {
        // Q_abs = q F A_s
        result.total_W = conditions->radiation_absorbed_W_m2 * pars->view_factor * geometry->exposed_area_m2;
        return result;
    }
    // f_sun = 1 - c + c t
    const f64 cover = minimum(maximum(conditions->cover_fraction, 0.0), 1.0);
    const f64 sun_reaching = (1.0 - cover) + cover * conditions->cover_transmissivity;
    const f64 direct = maximum(conditions->solar_direct_W_m2, 0.0);       // S
    const f64 scattered = maximum(conditions->solar_scattered_W_m2, 0.0); // s
    const f64 zenith = conditions->zenith_deg;                            // z
    const f64 sun_up = zenith < 90.0 ? 1.0 : 0.0;
    const f64 cos_zenith = cos(minimum(zenith, 90.0) * pi / 180.0);

    // Eq. 5, direct: printed a1 A1 S; here a A_sil S f_sun (silhouette, Eq. 11)
    result.solar_direct_W =
        pars->solar_absorptivity * silhouette_area(pars, opts, geometry, zenith) * direct * sun_up * sun_reaching;
    // scattered: printed a2 A2 s; here a F A_upper s f_sun
    result.solar_scattered_W =
        pars->solar_absorptivity * pars->view_factor * geometry->upper_half_area_m2 * scattered * sun_reaching;
    // reflected: printed a3 r A3 (S + s); here a F A_lower r (S cos z + s) f_sun
    result.solar_reflected_W = pars->solar_absorptivity * pars->view_factor * geometry->lower_half_area_m2 *
                               conditions->ground_reflectivity * (direct * cos_zenith * sun_up + scattered) *
                               sun_reaching;

    // R_sky: given, or sky_radiation; the cover radiates sigma T_a^4. R_g: given, or
    // epsilon_g sigma T_g^4 (Tracy 1982, Eq. D7, prints (1 - r) sigma (t_g + T_0)^4)
    const f64 sky = !isnan(conditions->longwave_sky_W_m2) ? conditions->longwave_sky_W_m2
                    : opts->sky_radiation == SkyRadiation_brutsaert
                        ? brutsaert_sky_radiation(conditions->temperature_air_C, air->vapour_pressure_Pa)
                        : brunt_sky_radiation(conditions->temperature_air_C, air->vapour_pressure_Pa);
    const f64 cover_radiation = emitted_longwave_W_m2(1.0, conditions->temperature_air_C);
    const f64 ground = isnan(conditions->longwave_ground_W_m2)
                           ? emitted_longwave_W_m2(pars->ground_emissivity, isnan(conditions->temperature_ground_C)
                                                                                ? conditions->temperature_substrate_C
                                                                                : conditions->temperature_ground_C)
                           : conditions->longwave_ground_W_m2;
    // sky thermal: printed alpha sigma A6 R_s; here alpha F A_upper [(1 - c) R_sky + c sigma T_a^4]
    result.longwave_sky_W = pars->longwave_absorptivity * pars->view_factor * geometry->upper_half_area_m2 *
                            ((1.0 - cover) * sky + cover * cover_radiation);
    // ground thermal: printed alpha sigma A5 R_g; here alpha F A_lower R_g
    result.longwave_ground_W = pars->longwave_absorptivity * pars->view_factor * geometry->lower_half_area_m2 * ground;

    // Q_abs, the sum of the terms of Eq. 5
    result.total_W = result.solar_direct_W + result.solar_scattered_W + result.solar_reflected_W +
                     result.longwave_sky_W + result.longwave_ground_W;
    return result;
}
