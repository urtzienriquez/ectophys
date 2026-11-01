#include "air_properties.h"

#include <cmath>

#include "constants.h"

namespace ectophys
{

DryAirProperties dry_air_properties(double air_temperature, double pressure, double oxygen_percent,
                                    double nitrogen_percent, double carbon_dioxide_percent)
{
    DryAirProperties air = {};
    const double temperature_kelvin = celsius_to_kelvin(air_temperature);
    // density: printed (Tracy et al. 2016, Fig. 2) rho = P / (287.04 T); evaluated as their
    // DRYAIR, by the ideal gas law with the molar mass of the air from its gas fractions (%):
    //   M_air = (0.031998 x_O2 + 0.02802 x_N2 + 0.04401 x_CO2) / 100   (kg/mol)
    const double molar_mass_air =
        (0.031998 * oxygen_percent + 0.02802 * nitrogen_percent + 0.04401 * carbon_dioxide_percent) / 100.0; // kg / mol
    // ideal gas law: rho = P M_air / (R T)
    air.density = pressure * (molar_mass_air / universal_gas_constant) / temperature_kelvin;
    // dynamic viscosity, Sutherland's law, as printed (Tracy et al. 2016, Fig. 5):
    //   mu = mu_0 (T_0 + C) / (T + C) (T / T_0)^(3/2),  mu_0 = 1.8325e-5 kg/(m s),
    //   T_0 = 296.16 K, C = 120 K
    const double reference_viscosity = 1.8325e-5;
    const double reference_temperature = 296.16;
    const double sutherland_constant = 120.0;
    air.dynamic_viscosity =
        reference_viscosity *
        ((reference_temperature + sutherland_constant) / (temperature_kelvin + sutherland_constant)) *
        std::pow(temperature_kelvin / reference_temperature, 1.5);
    // nu = mu / rho
    air.kinematic_viscosity = air.dynamic_viscosity / air.density;
    // diffusivity of water vapour in air (Tracy et al. 2016, Fig. 4, D = D_0 (T / T_0)^n at
    // D_0 = 2.26e-5 m2/s and n = 1.81, scaled with the pressure; the figure's reference
    // "rho_0 = 2.26 x 10^5" is evaluated as their DRYAIR, P_0 = 1e5 Pa):
    //   D_a = 2.26e-5 (T / 273.15)^1.81 (1e5 / P)  (m2/s)
    air.water_vapour_diffusivity = 2.26e-5 * std::pow(temperature_kelvin / kelvin_offset, 1.81) * (1.0e5 / pressure);
    // thermal conductivity of air (Tracy et al. 2016, Fig. 14, a regression; printed
    // "(2.425 x 10^2) + 7.038 x 10^-5 t", whose first term is 2.425 x 10^-2):
    //   k_a = 0.02425 + 7.038e-5 T_a  (W/(m K), T_a in C)
    air.thermal_conductivity = 0.02425 + 7.038e-5 * air_temperature;
    air.latent_heat_of_vaporisation = latent_heat_of_vaporisation(air_temperature);
    // thermal expansion coefficient of an ideal gas: beta = 1 / T (Tracy et al. 2016, Fig. 13)
    air.thermal_expansion_coefficient = 1.0 / temperature_kelvin;
    return air;
}

namespace
{

// 10^x, as exp(x ln 10): a third of the cost of std::pow(10, x)
double power_of_ten(double x)
{
    return std::exp(2.302585092994045684 * x);
}

double goff_gratch_vapour_pressure(double temperature)
{
    // the Goff-Gratch equation, evaluated as the VAPPRS of Tracy et al. (2016), e_sat in hPa,
    // T in K (note the 273.16 offset)
    const double t = temperature + 273.16;
    double log10_pressure_hpa;
    if (t <= 273.16)
    {
        // over ice, T_0 = 273.16 K:
        //   log10 e_sat = -9.09718 (T_0/T - 1) - 3.56654 log10(T_0/T) + 0.876793 (1 - T/T_0)
        //                 + log10(6.1071)
        log10_pressure_hpa = -9.09718 * (273.16 / t - 1.0) - 3.56654 * std::log10(273.16 / t) +
                             0.876793 * (1.0 - t / 273.16) + std::log10(6.1071);
    }
    else
    {
        // over water, T_st = 373.16 K (steam point):
        //   log10 e_sat = -7.90298 (T_st/T - 1) + 5.02808 log10(T_st/T)
        //                 - 1.3816e-7 (10^(11.344 (1 - T/T_st)) - 1)
        //                 + 8.1328e-3 (10^(-3.49149 (T_st/T - 1)) - 1) + log10(1013.246)
        log10_pressure_hpa = -7.90298 * (373.16 / t - 1.0) + 5.02808 * std::log10(373.16 / t) -
                             1.3816e-07 * (power_of_ten(11.344 * (1.0 - t / 373.16)) - 1.0) +
                             8.1328e-03 * (power_of_ten(-3.49149 * (373.16 / t - 1.0)) - 1.0) + std::log10(1013.246);
    }
    return power_of_ten(log10_pressure_hpa) * 100.0; // hPa -> Pa
}

// ln e_sat (Pa) of goff_gratch_vapour_pressure() on 10 C pieces from -60 to 80 C (0 C, where it
// changes from ice to water, is the end of a piece), a polynomial of degree 8 in
// u = 2 (T - T_low) / 10 - 1 on each: the Chebyshev interpolant of the equation evaluated in
// long double. Its largest relative error in e_sat is 2.2e-15, below that of the equation in
// double (6.2e-15), at half its cost (one exp instead of three and two log10).
// tools/vapour_pressure_fit.cpp (make vapour_pressure_fit) makes this table and checks both errors.
const double vapour_pressure_low_C = -60.0, vapour_pressure_piece_C = 10.0;
const int vapour_pressure_pieces = 14, vapour_pressure_degree = 8;
const double vapour_pressure_coefficients[vapour_pressure_pieces][vapour_pressure_degree + 1] = {
    {0.73833315032336277, 0.64590447397647022, -0.014713699597442181, 0.0003300665040668409, -7.482774578333507e-06, 1.7036962730607502e-07, -3.8874640359844711e-09, 8.8919254675406345e-11, -2.033091071075114e-12}, // -60 to -50 C
    {1.9738133214295823, 0.59078394584314331, -0.01290013433149193, 0.00027644343269581057, -5.9895577755514735e-06, 1.3035648994712885e-07, -2.8435227259235614e-09, 6.2174934182627581e-11, -1.3590841415241546e-12}, // -50 to -40 C
    {3.1059003873675586, 0.54231897292662401, -0.011375437611058397, 0.00023331876612082468, -4.8406225577826934e-06, 1.0089808303192289e-07, -2.1081039992358144e-09, 4.41491172324208e-11, -9.2444878912405995e-13}, // -40 to -30 C
    {4.1468287821841381, 0.49946983370320408, -0.010084105983012241, 0.00019831555575196627, -3.9467396149615245e-06, 7.8927920221562767e-08, -1.582309349132702e-09, 3.179532408963897e-11, -6.3887783952054633e-13}, // -30 to -20 C
    {5.1069578306059542, 0.4613929248103314, -0.0089829796588123505, 0.00016966229751138784, -3.2441706166445103e-06, 6.2346558635317175e-08, -1.2012427580421203e-09, 2.3198123977330454e-11, -4.4809063866798243e-13}, // -20 to -10 C
    {5.9951190743088789, 0.42739790731737287, -0.0080381517291688333, 0.00014602281852798564, -2.6867580592721909e-06, 4.9694284361134766e-08, -9.2158355483965926e-10, 1.7130257089369314e-11, -3.1843663508526434e-13}, // -10 to 0 C
    {6.7706996430700004, 0.34875388345484698, -0.0070721704767518689, 0.00013453093117741756, -2.5585026427651001e-06, 5.4667776483132947e-08, -1.4254278930043225e-09, 4.5882032741041537e-11, -1.6355497203493189e-12}, // 0 to 10 C
    {7.4409557030904345, 0.32200181933491762, -0.0063223295583979405, 0.000116044538115793, -2.0861561699965967e-06, 4.0777897573279145e-08, -9.3435306713907096e-10, 2.6485107317163345e-11, -8.7182113380398129e-13}, // 10 to 20 C
    {8.0605662496015924, 0.29804137240950979, -0.0056730757659546119, 0.00010085029177391977, -1.7279069075097169e-06, 3.1448092012442697e-08, -6.447955441184976e-10, 1.6022488891209719e-11, -4.7779681445882086e-13}, // 20 to 30 C
    {8.6347368141850502, 0.27650637858199467, -0.0051070727273915539, 8.8189968782964825e-05, -1.4481145865419881e-06, 2.4867535574716697e-08, -4.6543317656756578e-10, 1.0199461645636157e-11, -2.7128916397284937e-13}, // 30 to 40 C
    {9.1680043975679588, 0.25709193197319724, -0.0046108035734612482, 7.7530541265545918e-05, -1.2247877827035551e-06, 2.0030907150562587e-08, -3.4847381770298902e-10, 6.8296787978125751e-12, -1.6081888906980011e-13}, // 40 to 50 C
    {9.6643463144669983, 0.23954142943207826, -0.0041734920790188045, 6.8481273142887808e-05, -1.0436410405292553e-06, 1.6358170716139025e-08, -2.6837853544452944e-10, 4.7891567255141532e-12, -9.9978667320341533e-14}, // 50 to 60 C
    {10.12726686381688, 0.22363709905193158, -0.003786404535599884, 6.0746043574204457e-05, -8.9492520352233181e-07, 1.3499254865169242e-08, -2.1111795645012421e-10, 3.4918426175225806e-12, -6.5163923639804328e-14}, // 60 to 70 C
    {10.559867512218927, 0.20919283673116573, -0.0034423749729251014, 5.4094677467855253e-05, -7.7169049742130561e-07, 1.1232341932337292e-08, -1.6871145838395465e-10, 2.6262911598548852e-12, -4.4640217448469834e-14}, // 70 to 80 C
};

} // namespace

double saturation_vapour_pressure(double temperature)
{
    const double s = (temperature - vapour_pressure_low_C) / vapour_pressure_piece_C;
    if (!(s >= 0.0 && s < vapour_pressure_pieces)) // outside -60 to 80 C, or NaN
        return goff_gratch_vapour_pressure(temperature);
    const int piece = (int)s;
    const double u = 2.0 * (s - piece) - 1.0;
    const double *c = vapour_pressure_coefficients[piece];
    double y = c[vapour_pressure_degree];
    for (int i = vapour_pressure_degree - 1; i >= 0; --i)
        y = y * u + c[i];
    return std::exp(y);
}

AirState air_state(double air_temperature, double humidity_percent, double pressure)
{
    AirState air = {};
    air.dry = dry_air_properties(air_temperature, pressure);
    air.saturation_vapour_pressure = saturation_vapour_pressure(air_temperature);
    // e_a = e_sat(T_a) RH / 100
    air.vapour_pressure = air.saturation_vapour_pressure * humidity_percent / 100.0;
    air.vapour_density = vapour_density_from_pressure(air.vapour_pressure, air_temperature);
    air.moist_specific_heat = moist_air_specific_heat(air.vapour_pressure, pressure);
    return air;
}

double vapour_density(double temperature, double humidity_percent)
{
    // e = e_sat(T) RH / 100
    const double vapour_pressure = saturation_vapour_pressure(temperature) * humidity_percent / 100.0;
    return vapour_density_from_pressure(vapour_pressure, temperature);
}

double vapour_density_from_pressure(double vapour_pressure, double temperature)
{
    // vapour density: printed (Tracy et al. 2016, Fig. 15) rho_v = e / (461.5 T), i.e. e M_w /
    // (R T); evaluated as their WETAIR, with the compressibility of moist air 0.998:
    //   rho_v = e M_w / (0.998 R T)
    return vapour_pressure * molar_mass_water / (0.998 * universal_gas_constant * celsius_to_kelvin(temperature));
}

double moist_air_specific_heat(double vapour_pressure, double pressure)
{
    // specific heat of moist air, as printed (Tracy et al. 2016, Fig. 10):
    //   c_p = (1004.84 + 1864.40 r) / (1 + r)   (J/(kg K)),
    // with the mixing ratio printed (Fig. 9) r = 0.62570 e / (p - 1.0060 e) and evaluated as
    // their WETAIR, r = 0.62439 f e / (P - f e), with the ratio of the molar masses of water
    // and air 0.62439 and the enhancement factor f = 1.0053
    const double mixing_ratio = (0.6243881628537143 * 1.0053 * vapour_pressure) / (pressure - 1.0053 * vapour_pressure);
    return (1004.84 + mixing_ratio * 1864.40) / (1.0 + mixing_ratio);
}

double latent_heat_of_vaporisation(double temperature)
{
    // latent heat of vaporisation, as printed (Tracy et al. 2016, Fig. 8, a regression):
    //   L = 2.5012e6 - 2378.7 T  (J/kg, T in C)
    return 2.5012e6 - 2.3787e3 * temperature;
}

double pressure_at_elevation(double elevation)
{
    // standard atmosphere: printed (Tracy et al. 2016, Fig. 11) P = 101325 (1 - 2.2569e-5 z)^5.2553;
    // evaluated as their DRYAIR, P = 101325 (1 - 0.0065 z / 288)^5.2558  (Pa, z in m)
    return standard_pressure * std::pow(1.0 - 0.0065 * elevation / 288.0, 5.255785959124322);
}

} // namespace ectophys
