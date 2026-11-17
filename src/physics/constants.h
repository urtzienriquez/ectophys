// Physical constants and conversion factors.
// SI units (m, kg, s, J, W, Pa, deg C); Tracy's (1976) values are converted in parameters/parameter_list.h.

#ifndef ECTOPHYS_PHYSICS_CONSTANTS_H
#define ECTOPHYS_PHYSICS_CONSTANTS_H

#include "../base/types.h"

const f64 pi = 3.14159265358979323846;
// the accepted values: CODATA 2018 (the SI of 2019: sigma, R and the molar volume are exact)
// and IUPAC's standard atomic weights
const f64 stefan_boltzmann_constant = 5.670374419e-8; // sigma, W / (m2 K4)
const f64 kelvin_offset = 273.15;
const f64 universal_gas_constant = 8.31446261815324; // R, J / (mol K)
const f64 molar_mass_water = 0.01801528;             // kg / mol (2 x 1.00794 + 15.9994 g/mol)
const f64 molar_mass_dry_air = 0.0289647;            // kg / mol
const f64 gravitational_acceleration = 9.80665;      // standard, m / s2
const f64 standard_pressure = 101325.0;              // Pa
const f64 millilitres_per_mol_gas = 22413.96954;     // ideal gas at 0 C and 101.325 kPa
// the heat of oxygen consumed at STP (enthalpy of combustion, NicheMapR's MET.f and RESP.f)
const f64 joules_per_millilitre_oxygen = 20.1;
const f64 water_density_g_cm3 = 1.0;

const f64 square_metres_per_square_centimetre = 1.0e-4;
const f64 metres_per_centimetre = 0.01;
const f64 seconds_per_minute = 60.0;
const f64 seconds_per_hour = 3600.0;
const f64 seconds_per_day = 86400.0;
const f64 kilograms_per_gram = 1.0e-3;
const f64 kg_m3_per_g_cm3 = 1000.0; // 1 g/cm3 is 1000 kg/m3
// water potential: 1 bar = 1e5 Pa; divided by the density of water (1000 kg/m3)
const f64 joules_per_kilogram_per_bar = 100.0;

static f64 celsius_to_kelvin(f64 temperature)
{
    return temperature + kelvin_offset;
}

#endif
