// The declarations of the whole model (a unity build): every system header, then every module's
// header (its types and declarations), each after those it uses. model.cpp includes this, then every
// module's code; a module includes nothing (only a platform's own system header, where it is chosen).
// .clangd reads this file before each file, so that the editor sees what the build sees.

#ifndef ECTOPHYS_MODEL_H
#define ECTOPHYS_MODEL_H

#include <assert.h>
#include <charconv>
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <system_error>
#include <thread>
#include <time.h>

#include "base/types.h"
#include "base/errors.h"
#include "base/arena.h"
#include "base/text.h"
#include "base/numbers.h"
#include "base/files.h"
#include "base/csv.h"
#include "base/profiler.h"
#include "base/threads.h"
#include "physics/constants.h"
#include "physics/powers.h"
#include "numerics/root_finding.h"
#include "numerics/linear_algebra.h"
#include "physics/air_properties.h"
#include "parameters/keywords.h"
#include "physics/water_properties.h"
#include "parameters/parameters.h"
#include "animal/body_states.h"
#include "animal/geometry.h"
#include "environment/conditions.h"
#include "physics/radiation.h"
#include "physics/convection.h"
#include "physics/conduction.h"
#include "physics/evaporation.h"
#include "balance/skin_balance.h"
#include "physics/soil_water_uptake.h"
#include "physiology/water_potential.h"
#include "physiology/metabolism_respiration.h"
#include "environment/microhabitats.h"
#include "physiology/drinking.h"
#include "animal/animal.h"
#include "numerics/ode_solver.h"
#include "environment/microclimate_input.h"
#include "deb/mass_balance.h"
#include "deb/reproduction.h"
#include "deb/energy_budget.h"
#include "parameters/checks.h"
#include "balance/heat_water_balance.h"
#include "behaviour/behaviour.h"
#include "animal/life_cycle.h"
#include "behaviour/decision.h"
#include "run/output.h"
#include "run/simulation.h"
#include "run/transient.h"
#include "run/given.h"
#include "run/steady_state.h"

#endif
