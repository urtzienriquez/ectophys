#include "metabolism_respiration.h"
#include "../core/types.h"

#include <math.h>

#include "../physics/air_properties.h"
#include "../physics/constants.h"
#include "../physics/powers.h"

static f64 metabolic_heat(const Parameters *p, f64 temperature_core_C, f64 body_mass_g)
{
    if (temperature_core_C < 0.0)
        return 0.0001; // too cold: minimal metabolism
    const f64 temperature = minimum(maximum(temperature_core_C, 1.0), 50.0);
    // Andrews and Pough (1985, as cited in NicheMapR): oxygen consumption
    //   VO2 = a m_g^b 10^(c T)  (ml/h; a = 0.013, b = 0.8, c = 0.038 by default)
    // and M = 20.1 J/ml VO2 / 3600 s/h  (W)
    return (20.1 / 3600.0) * power_of_ten(p->metabolic_temperature_coefficient * temperature) *
           p->metabolic_coefficient * pow(body_mass_g, p->metabolic_mass_exponent);
}

static Respiration respiration(const Parameters *p, f64 metabolism_W, f64 respiratory_quotient, f64 temperature_core_C,
                               const Conditions *c, const AirState *air)
{
    // The respiratory exchange of NicheMapR's ectotherm model: the ventilation that
    // supplies the oxygen demand, with water vapour in and out.
    Respiration result = {0.0, 0.0};
    if (!p->respiration || metabolism_W <= 0.0)
        return result;
    // below the water surface (water_depth_fraction > 0) there is no air to breathe: no
    // respiratory exchange of water or heat (at the surface the animal breathes the air above)
    if (!isnan(c->temperature_water_C) && c->water_depth_fraction > 0.0)
        return result;

    const f64 gas_constant_litres = 8314.46; // R, Pa L / (mol K)
    const f64 oxygen_fraction = 0.2095, nitrogen_fraction = 0.7902, carbon_dioxide_fraction = 0.0003;
    const f64 pressure = c->pressure_Pa; // P
    f64 lung_temperature = minimum(maximum(temperature_core_C, 0.01), 50.0);
    const f64 lung_kelvin = celsius_to_kelvin(lung_temperature);

    // oxygen consumed at STP: V_O2 = M / 20.1 J/ml  (L/s)
    const f64 oxygen_stp = metabolism_W / 20.1 / 1000.0;
    // at lung temperature and pressure: V = V_O2 (P_std / P) (T_lung / 273.15)
    const f64 oxygen_volume = (oxygen_stp * standard_pressure * oxygen_fraction / kelvin_offset) *
                              (lung_kelvin / (pressure * oxygen_fraction));
    // ideal gas: n_O2 = P V / (R T_lung)  (mol/s)
    const f64 oxygen_consumed = pressure * oxygen_volume / (gas_constant_litres * lung_kelvin);
    // inhaled O2, N2 and CO2, all in the air that supplies the oxygen (the extraction is of
    // oxygen only): n_O2,in = n_O2 / extraction; n_N2,in = n_O2,in x_N2 / x_O2;
    // n_CO2,in = n_O2,in x_CO2 / x_O2. NicheMapR (RESP.f) inhales CO2 with the air of the oxygen
    // consumed, P x_CO2 V / x_O2 / (R T_lung), without the extraction: extraction times less
    // CO2, about 3e-4 of the air
    const f64 oxygen_in = oxygen_consumed / (p->oxygen_extraction_percent / 100.0);
    const f64 nitrogen_in = oxygen_in * nitrogen_fraction / oxygen_fraction;
    const f64 carbon_dioxide_in = oxygen_in * carbon_dioxide_fraction / oxygen_fraction;
    const f64 air_in = oxygen_in + nitrogen_in + carbon_dioxide_in; // n_air, mol / s

    // water inhaled with the air at its vapour pressure e_a: n_w,in = n_air e_a / (P - e_a)
    const f64 ambient_vapour_pressure = air->vapour_pressure;
    const f64 water_in = air_in * ambient_vapour_pressure / (pressure - ambient_vapour_pressure);
    // exhaled dry gas, the O2 consumed replaced by CO2 (respiratory quotient RQ):
    //   n_out = (n_O2,in - n_O2) + n_N2,in + (RQ n_O2 + n_CO2,in)
    const f64 air_out =
        (oxygen_in - oxygen_consumed) + nitrogen_in + (respiratory_quotient * oxygen_consumed + carbon_dioxide_in);
    // the exhaled air leaves at T_ex = T_lung (exhaled_temperature_fraction f = 1)
    // or, cooled in the nasal passages (Welch and Tracy 1977; Tracy 1982, p. 291), at
    //   T_ex = T_a + f (T_lung - T_a)
    // saturated: n_w,out = n_out e_sat(T_ex) / (P - e_sat(T_ex)). Tracy's Eq. 14, as printed,
    // m_r = V (rho_i - rho_e), the inspired volume times the difference of vapour density of
    // inspired and expired air (the sign so written; the loss is rho_e - rho_i), is this
    // balance with the expired air at T_ex.
    const f64 exhaled_temperature =
        p->exhaled_temperature_fraction == 1.0
            ? lung_temperature
            : c->temperature_air_C + p->exhaled_temperature_fraction * (lung_temperature - c->temperature_air_C);
    const f64 exhaled_vapour_pressure = saturation_vapour_pressure(exhaled_temperature);
    const f64 water_out = air_out * exhaled_vapour_pressure / (pressure - exhaled_vapour_pressure);

    // m_o = (n_w,out - n_w,in) 18 g/mol
    result.water_kg_s = (water_out - water_in) * 18.0 * kilograms_per_gram;
    // q_resp = L(T_ex) m_o - c_p,air n_air M_air (T_a - T_ex): the latent heat lost less the
    // sensible heat taken to warm the inhaled air to the temperature it leaves at (the heat
    // the nasal passages recover from the exhaled air is not lost; M_air = 0.0289647 kg/mol)
    const f64 air_specific_heat = air->moist_specific_heat;
    const f64 inhaled_air_warming =
        air_specific_heat * air_in * 0.0289647 * (c->temperature_air_C - exhaled_temperature);
    result.heat_W = latent_heat_of_vaporisation(exhaled_temperature) * result.water_kg_s - inhaled_air_warming;
    return result;
}
