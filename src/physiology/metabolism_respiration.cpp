#include "metabolism_respiration.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../physics/constants.h"
#include "../physics/powers.h"

// M = (20.1 / 3600) a m_g^b 10^(c T) (W), VO2 in ml/h at 20.1 J/ml; T limited to 1-50 C.
static f64 metabolic_heat(const Parameters *pars, f64 temperature_core_C, f64 body_mass_g)
{
    const f64 temperature = minimum(maximum(temperature_core_C, 1.0), 50.0);
    // Andrews and Pough (1985): VO2 = a m_g^b 10^(c T) (ml/h); M = 20.1 J/ml VO2 / 3600 (W)
    return (joules_per_millilitre_oxygen / seconds_per_hour) *
           power_of_ten(pars->metabolic_temperature_coefficient_per_C * temperature) *
           pars->metabolic_coefficient_ml_h * pow(body_mass_g, pars->metabolic_mass_exponent);
}

static f64 metabolism_without_budget(const Parameters *pars, Metabolism metabolism, f64 temperature_core_C,
                                     f64 body_mass_g)
{
    return metabolism == Metabolism_none ? 0.0 : metabolic_heat(pars, temperature_core_C, body_mass_g);
}

// vapour pressure at or above the air pressure: the air would be all vapour (cold)
__attribute__((cold, noinline)) static void fail_vapour_pressure(f64 vapour_pressure, f64 pressure)
{
    fail("respiration: vapour pressure %g Pa is not below the air pressure %g Pa", vapour_pressure, pressure);
}

static Respiration respiration(const Parameters *pars, f64 metabolism_W, f64 respiratory_quotient,
                               f64 temperature_core_C, const Conditions *conditions, const AirState *air)
{
    Respiration result = {};
    if (!pars->respiration || metabolism_W <= 0.0)
    {
        return result;
    }
    // under water: no air, no respiratory exchange
    if (fully_under_water(conditions))
    {
        return result;
    }

    const f64 gas_constant_litres = 1000.0 * universal_gas_constant; // R, Pa L / (mol K)
    const f64 oxygen_fraction = 0.2095, nitrogen_fraction = 0.7902, carbon_dioxide_fraction = 0.0003;
    const f64 pressure = conditions->pressure_Pa;
    f64 lung_temperature = minimum(maximum(temperature_core_C, 0.01), 50.0);
    const f64 lung_kelvin = celsius_to_kelvin(lung_temperature);

    // V_O2 = M / (20.1 J/ml) at STP (L/s)
    const f64 oxygen_stp = metabolism_W / joules_per_millilitre_oxygen / 1000.0;
    // V = V_O2 (P_std f_O2 / 273.15) (T_lung / (P f_O2)), with the partial pressures of oxygen (NicheMapR)
    const f64 oxygen_volume = (oxygen_stp * standard_pressure * oxygen_fraction / kelvin_offset) *
                              (lung_kelvin / (pressure * oxygen_fraction));
    // n_O2 = P V / (R T_lung)  (mol/s)
    const f64 oxygen_consumed = pressure * oxygen_volume / (gas_constant_litres * lung_kelvin);
    // inhaled: n_O2,in = n_O2 / extraction; n_N2,in, n_CO2,in = n_O2,in x / x_O2 (NicheMapR RESP.f
    // omits the extraction for CO2)
    const f64 oxygen_in = oxygen_consumed / (pars->oxygen_extraction_percent / 100.0);
    const f64 nitrogen_in = oxygen_in * nitrogen_fraction / oxygen_fraction;
    const f64 carbon_dioxide_in = oxygen_in * carbon_dioxide_fraction / oxygen_fraction;
    const f64 air_in = oxygen_in + nitrogen_in + carbon_dioxide_in; // n_air, mol / s

    // n_w,in = n_air e_a / (P - e_a)
    const f64 ambient_vapour_pressure = air->vapour_pressure_Pa;
    const f64 water_in = air_in * ambient_vapour_pressure / (pressure - ambient_vapour_pressure);
    // exhaled dry gas: n_out = (n_O2,in - n_O2) + n_N2,in + (RQ n_O2 + n_CO2,in)
    const f64 air_out =
        (oxygen_in - oxygen_consumed) + nitrogen_in + (respiratory_quotient * oxygen_consumed + carbon_dioxide_in);
    // exhaled at T_ex = T_a + f (T_lung - T_a) (nasal cooling, Welch and Tracy 1977; Tracy 1982,
    // p. 291), saturated: n_w,out = n_out e_sat(T_ex) / (P - e_sat(T_ex)). Tracy's Eq. 14,
    // m_r = V (rho_i - rho_e) (sign as printed), is this balance.
    const f64 exhaled_temperature =
        pars->exhaled_temperature_fraction == 1.0
            ? lung_temperature
            : conditions->temperature_air_C +
                  pars->exhaled_temperature_fraction * (lung_temperature - conditions->temperature_air_C);
    const f64 exhaled_vapour_pressure = saturation_vapour_pressure(exhaled_temperature);
    const f64 water_out = air_out * exhaled_vapour_pressure / (pressure - exhaled_vapour_pressure);
    if (!(exhaled_vapour_pressure < pressure && ambient_vapour_pressure < pressure))
    {
        fail_vapour_pressure(maximum(exhaled_vapour_pressure, ambient_vapour_pressure), pressure);
    }

    // m_o = (n_w,out - n_w,in) M_w
    result.water_kg_s = (water_out - water_in) * molar_mass_water;
    // q_resp = L(T_ex) m_o - c_p,air n_air M_air (T_a - T_ex)
    const f64 air_specific_heat = air->moist_specific_heat_J_kg_K;
    const f64 inhaled_air_warming =
        air_specific_heat * air_in * molar_mass_dry_air * (conditions->temperature_air_C - exhaled_temperature);
    result.heat_W = latent_heat_of_vaporisation(exhaled_temperature) * result.water_kg_s - inhaled_air_warming;
    return result;
}
