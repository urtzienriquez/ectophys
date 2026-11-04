// The whole model as one translation unit (a "unity build"): the command-line program
// (apps/main.cpp) and the R interface (apps/r_interface.cpp) each include this file, and
// the compiler sees every function at once, and a build compiles the model once instead of
// once per module (when measured, 13 s instead of 19 s). The runs take the same time (2-3%
// less for bin/ectophys, no difference from R) and give identical results. The modules
// stay separate files with their own headers; only the build is different.
//
// The R interface includes it as <../ectophys.cpp>, not "../ectophys.cpp": Rcpp::sourceCpp
// also compiles every local .cpp file it finds through "..." includes (and those of the
// files they include), which would define every function twice. It does not follow <...>.

#include "physics/air_properties.cpp"
#include "physics/water_properties.cpp"
#include "physics/radiation.cpp"
#include "physics/convection.cpp"
#include "physics/conduction.cpp"
#include "physics/evaporation.cpp"
#include "physics/skin_balance.cpp"
#include "physics/soil_water_uptake.cpp"
#include "physiology/water_potential.cpp"
#include "physiology/metabolism_respiration.cpp"
#include "physiology/drinking.cpp"
#include "body/geometry.cpp"
#include "numerics/ode_solver.cpp"
#include "io/parameters.cpp"
#include "io/environment.cpp"
#include "microhabitats/microhabitats.cpp"
#include "deb/mass_balance.cpp"
#include "deb/energy_budget.cpp"
#include "deb/reproduction.cpp"
#include "core/options.cpp"
#include "core/animal.cpp"
#include "core/life_cycle.cpp"
#include "behaviour/behaviour.cpp"
#include "core/simulation.cpp"
