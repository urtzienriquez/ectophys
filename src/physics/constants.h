// Physical constants and conversion factors.
// The program works in SI units (m, kg, s, J, W, Pa, deg C). Tracy (1976) used
// cal, cm, min, mb and bar; his values are stored in SI in io/parameters.h, with his
// units in the comments.

#ifndef ECTOPHYS_PHYSICS_CONSTANTS_H
#define ECTOPHYS_PHYSICS_CONSTANTS_H

#include "../core/types.h"

const f64 pi = 3.14159265358979323846;
const f64 stefan_boltzmann_constant = 5.670367e-8; // sigma, W / (m2 K4)
const f64 kelvin_offset = 273.15;
const f64 universal_gas_constant = 8.31446261815324; // J / (mol K)
const f64 molar_mass_water = 0.018015;               // kg / mol
const f64 gravitational_acceleration = 9.80665;      // m / s2
const f64 standard_pressure = 101325.0;              // Pa
const f64 millilitres_per_mol_gas = 22414.0;         // an ideal gas at 0 C and 101.325 kPa
const f64 grams_per_mol_water = 18.01528;            // the molar mass of water, in the outputs of the energy budget

const f64 square_metres_per_square_centimetre = 1.0e-4;
const f64 metres_per_centimetre = 0.01;
const f64 seconds_per_minute = 60.0;
const f64 seconds_per_day = 86400.0;
const f64 kilograms_per_gram = 1.0e-3;
// water potential: 1 bar = 1e5 Pa; divided by the density of water (1000 kg/m3)
const f64 joules_per_kilogram_per_bar = 100.0;

static f64 celsius_to_kelvin(f64 temperature)
{
    return temperature + kelvin_offset;
}

#endif
