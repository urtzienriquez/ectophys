// Physical constants and unit conversions.
// The program works in SI units (m, kg, s, J, W, Pa, deg C). Tracy (1976) used
// cal, cm, min, mb and bar; the conversion factors below translate his values.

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

const double joules_per_calorie = 4.184;
const double square_metres_per_square_centimetre = 1.0e-4;
const double metres_per_centimetre = 0.01;
const double seconds_per_minute = 60.0;
const double kilograms_per_gram = 1.0e-3;
// water potential: 1 bar = 1e5 Pa; divided by the density of water (1000 kg/m3)
const double joules_per_kilogram_per_bar = 100.0;
const double joules_per_kilogram_per_millibar = 0.1;

inline double celsius_to_kelvin(double temperature) { return temperature + kelvin_offset; }

// Tracy's units -> SI
// thermal conductivity: cal / (cm min K) -> W / (m K)
inline double from_cal_per_cm_min_kelvin(double value) {
  return value * joules_per_calorie / (metres_per_centimetre * seconds_per_minute);
}
// radiation: cal / (cm2 min) -> W / m2
inline double from_cal_per_cm2_min(double value) {
  return value * joules_per_calorie / (square_metres_per_square_centimetre * seconds_per_minute);
}
// skin hydraulic conductance K_frog: g / (cm2 min mb) -> kg / (m2 s (J/kg))
inline double from_g_per_cm2_min_millibar(double value) {
  return value * kilograms_per_gram /
         (square_metres_per_square_centimetre * seconds_per_minute *
          joules_per_kilogram_per_millibar);
}

}  // namespace ectophys

#endif
