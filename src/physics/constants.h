// Physical constants and conversion factors.
// The program works in SI units (m, kg, s, J, W, Pa, deg C). Tracy (1976) used
// cal, cm, min, mb and bar; his values are stored in SI in io/parameters.h, with his
// units in the comments.

#ifndef ECTOPHYS_PHYSICS_CONSTANTS_H
#define ECTOPHYS_PHYSICS_CONSTANTS_H

namespace ectophys {

const double pi = 3.14159265358979323846;
const double stefan_boltzmann_constant = 5.670367e-8;   // sigma, W / (m2 K4)
const double kelvin_offset = 273.15;
const double universal_gas_constant = 8.31446261815324;  // J / (mol K)
const double molar_mass_water = 0.018015;                // kg / mol
const double gravitational_acceleration = 9.80665;       // m / s2
const double standard_pressure = 101325.0;               // Pa

const double square_metres_per_square_centimetre = 1.0e-4;
const double metres_per_centimetre = 0.01;
const double seconds_per_minute = 60.0;
const double seconds_per_day = 86400.0;
const double kilograms_per_gram = 1.0e-3;
// water potential: 1 bar = 1e5 Pa; divided by the density of water (1000 kg/m3)
const double joules_per_kilogram_per_bar = 100.0;

inline double celsius_to_kelvin(double temperature) { return temperature + kelvin_offset; }

}  // namespace ectophys

#endif
