#include "simulation.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../behaviour/behaviour.h"
#include "../body/geometry.h"
#include "../core/profiler.h"
#include "../deb/energy_budget.h"
#include "../numerics/ode_solver.h"
#include "../physics/conduction.h"
#include "../physics/constants.h"
#include "../physiology/drinking.h"
#include "animal.h"
#include "life_cycle.h"
#include "options.h"

namespace ectophys
{

namespace
{

const double missing_value = std::numeric_limits<double>::quiet_NaN();

std::string format_number(double value)
{
    std::ostringstream out;
    out.precision(10);
    out << value;
    return out.str();
}

// Where the animal is and whether it is active, for the outputs of runs with behaviour.
struct BehaviourOutput
{
    const Place *place;
    double retreat_depth_cm; // of the soil node, in a retreat
    bool active;
};

// The energy budget, for the outputs of runs with the DEB model: the state at the time of
// a row, and what happened over the interval that ended there (totals over `seconds` of
// real time, 0 at the start), including whether the animal foraged.
struct DebOutput
{
    const EnergyBudget *budget;
    const DebState *state;
    const DebStep *step;
    double seconds;
    bool foraging;
};

// The columns of the energy budget (DebOutput): state, wet masses, and the mean powers
// and mass fluxes of the interval that ended at the row.
template <class Column> void deb_columns(const DebOutput *d, Column column)
{
    const EnergyBudget &budget = *d->budget;
    const DebState &s = *d->state;
    const DebStep &x = *d->step;
    const Parameters &p = budget.parameters;
    const MassBalance &m = budget.mass_balance;
    const DebMasses w = masses(&budget, &s);
    const double volume = s.length_cm * s.length_cm * s.length_cm;
    const double per_s = d->seconds > 0.0 ? 1.0 / d->seconds : missing_value; // totals -> rates
    const double per_min = per_s * seconds_per_minute;
    const double millilitres_per_mol = 22414.0; // ideal gas at 0 C and 101.325 kPa
    column("stage", life_stage_index(&budget, &s));
    column("structure_cm3", volume);
    column("length_mm", s.length_cm / p.deb_del_M * 10.0); // physical length L / delta_M
    column("reserve_J", s.reserve_J);
    column("reserve_scaled", volume > 0.0 ? s.reserve_J / (budget.reserve_density_max * volume) : missing_value);
    column("maturity_J", s.maturity_J);
    column("reproduction_J", s.reproduction_J);
    column("stomach_J", s.stomach_J);
    column("eggs", s.eggs);
    column("clutches", s.clutches);
    if (continuous_reproduction(&budget))
        column("reproduction_released_J", s.reproduction_released_J);
    if (has_batch(&budget))
        column("batch_J", s.batch_J);
    if (viviparous(&budget))
    {
        column("pregnant", s.pregnant ? 1.0 : 0.0);
        column("young_maturity_J", s.pregnant ? s.young_maturity_J : missing_value);
    }
    column("mass_structure_g", w.structure_g);
    column("mass_reserve_g", w.reserve_g);
    column("mass_reproduction_g", w.reproduction_g);
    column("mass_stomach_g", w.stomach_g);
    column("hazard_per_d", s.hazard_per_d);
    column("survival", s.survival);
    column("foraging", d->foraging ? 1.0 : 0.0);
    // the powers (W) and mass fluxes (per minute) of the last interval
    column("assimilation_W", x.assimilation_J * per_s);
    column("mobilisation_W", x.mobilisation_J * per_s);
    column("somatic_maintenance_W", x.somatic_maintenance_J * per_s);
    column("maturity_maintenance_W", x.maturity_maintenance_J * per_s);
    column("growth_W", x.growth_J * per_s);
    column("allocation_W", x.allocation_J * per_s);
    column("oxygen_ml_min", -x.mass.oxygen_mol * millilitres_per_mol * per_min);
    column("carbon_dioxide_ml_min", x.mass.carbon_dioxide_mol * millilitres_per_mol * per_min);
    column("water_metabolic_g_min", x.mass.water_mol * 18.01528 * per_min);
    column("food_eaten_g_min", x.food_eaten_J / p.deb_mu_X * m.molar_mass_food / p.deb_d_X * per_min);
    column("food_processed_dry_g_min", -x.mass.food_mol * m.molar_mass_food * per_min); // dry food assimilated
    column("faeces_dry_g_min", x.mass.faeces_mol * m.molar_mass_faeces * per_min);
    column("nitrogen_waste_g_min", x.mass.nitrogen_waste_mol * m.molar_mass_nitrogen_waste * per_min);
}

// Drinking (physiology/drinking.h), for the outputs: the water drunk since the start (g;
// NaN at steady state, where the hydration is fixed).
struct DrinkingOutput
{
    double total_g;
};

// Where the animal is in its life cycle: its stage (1 embryo, 2 larva, 3 juvenile, 4 adult;
// with the energy budget) and its period (0 none, 1 the first, ...; with periods).
struct LifeOutput
{
    bool stages, periods; // which columns there are
    double stage, period;
};

// The output columns, in order: each line gives the name of a column and its value, so
// that names and values cannot get out of step. `column` is called once per column.
// The columns of the other nodes of the body (Tracy 1982), when any stage has them: the
// shell, blood flow to the shell or skin, and the limbs.
struct NodeColumns
{
    bool shell = false, blood = false, limbs = false;
};
void add_node_columns(const Parameters *s, NodeColumns *n)
{
    n->shell = n->shell || s->thermal_layers == "core_shell";
    n->blood = n->blood || s->blood_flow_heating_g_kg_s > 0.0 || s->blood_flow_cooling_g_kg_s > 0.0;
    n->limbs = n->limbs || s->appendages == "limbs";
}
NodeColumns node_columns(const LifeCycle *cycle)
{
    NodeColumns n = {};
    for (size_t i = 0; i < cycle->sets(); ++i)
        add_node_columns(cycle->set(i), &n);
    return n;
}

template <class Column>
void flux_columns(double time_s, double standard_mass_g, const Fluxes *f, const Conditions *c,
                  const std::vector<double> *state, double rehydration_events, double rehydration_g,
                  const BehaviourOutput *behaviour, const DebOutput *deb, const LifeOutput *life,
                  const DrinkingOutput *drinking, const NodeColumns *nodes, Column column)
{
    const double g_per_min = 1000.0 * seconds_per_minute; // kg/s -> g/min
    const AbsorbedRadiation &q = f->skin.radiation;
    // the water exchanged since the start (g), from the cumulative states
    auto total_g = [&](int index) { return state ? (*state)[index] * 1000.0 : missing_value; };
    column("time_s", time_s);
    column("standard_mass_g", standard_mass_g);
    // state
    column("temperature_core_C", f->temperature_core_C);
    column("temperature_skin_C", f->temperature_skin_C);
    column("body_mass_g", f->body_mass_g);
    column("hydration", f->hydration);
    column("water_potential_J_kg", f->water_potential_J_kg);
    column("humidity_skin_percent", f->skin.humidity_skin_percent);
    // heat (W): the skin balance, Eq. 6 (radiation_absorbed + core_to_skin + water_to_skin =
    // longwave_emitted + convection + evaporation), then the core balance, Eq. 7
    column("radiation_absorbed_W", q.total);
    column("solar_direct_W", q.solar_direct);
    column("solar_scattered_W", q.solar_scattered);
    column("solar_reflected_W", q.solar_reflected);
    column("longwave_sky_W", q.longwave_sky);
    column("longwave_ground_W", q.longwave_ground);
    column("longwave_emitted_W", f->skin.longwave_emitted_W);
    column("convection_W", f->skin.convection_W);
    column("evaporation_W", f->skin.evaporation_W);
    column("core_to_skin_W", f->core_to_skin_W);
    column("water_to_skin_W", f->skin.water_to_skin_W);
    column("substrate_to_core_W", f->substrate_to_core_W);
    column("metabolism_W", f->metabolism_W);
    column("respiration_W", f->respiration_W);
    if (nodes && nodes->shell)
    {
        // the shell: T_sh, the heat from the core (tissue and blood) and the blood's part
        column("temperature_shell_C", f->temperature_shell_C);
        column("core_to_shell_W", f->core_to_shell_W);
    }
    if (nodes && (nodes->shell || nodes->blood))
        column(nodes->shell ? "blood_to_shell_W" : "blood_to_skin_W", f->blood_to_shell_W);
    if (nodes && nodes->limbs)
    {
        // the limbs: T_l, the heat from the core (tissue and blood), the blood's part, and the
        // terms of the energy balance of their surface
        column("temperature_limbs_C", f->temperature_limbs_C);
        column("core_to_limbs_W", f->core_to_limbs_W);
        column("blood_to_limbs_W", f->blood_to_limbs_W);
        column("limbs_radiation_absorbed_W", f->limbs.radiation_absorbed_W);
        column("limbs_longwave_emitted_W", f->limbs.longwave_emitted_W);
        column("limbs_convection_W", f->limbs.convection_W);
        column("limbs_evaporation_W", f->limbs.evaporation_W);
        column("limbs_water_to_skin_W", f->limbs.water_to_skin_W);
        column("limbs_evaporation_g_min", f->limbs.evaporation_kg_s * 1000.0 * seconds_per_minute);
    }
    // water (g/min): Eq. 1, storage = uptake - evaporation - eyes - respiration - urination
    column("evaporation_g_min", f->evaporation_kg_s * g_per_min);
    column("eyes_g_min", f->eyes_kg_s * g_per_min);
    column("respiration_g_min", f->respiration_kg_s * g_per_min);
    column("uptake_g_min", f->uptake_kg_s * g_per_min);
    column("uptake_equilibrium_g_min", f->uptake_equilibrium_kg_s * g_per_min);
    column("soil_conductivity_kg_s_m3", f->soil_conductivity_kg_s_m3);
    column("soil_diffusivity_m2_s", f->soil_diffusivity_m2_s);
    column("urination_g_min", f->urination_kg_s * g_per_min);
    column("storage_g_min", f->storage_kg_s * g_per_min);
    // water since the start (g)
    const StateLayout totals = {}; // the water totals are at the same place in every layout
    column("evaporation_g", total_g(totals.evaporation));
    column("eyes_g", total_g(totals.eyes));
    column("respiration_g", total_g(totals.respiration));
    column("uptake_g", total_g(totals.uptake));
    column("urination_g", total_g(totals.urination));
    column("rehydration_events", rehydration_events);
    column("rehydration_g", rehydration_g);
    if (drinking)
    {
        // the water to drink where the animal is (0-1), the rate it drinks and what it drank
        column("drinking_water_available", c->drinking_water_available);
        column("drinking_g_min", f->drinking_kg_s * g_per_min);
        column("drinking_g", drinking->total_g);
    }
    // transfer
    column("heat_transfer_W_m2_K", f->skin.convection.heat_transfer_coefficient);
    column("mass_transfer_m_s", f->skin.convection.mass_transfer_coefficient);
    column("reynolds", f->skin.convection.reynolds);
    column("time_constant_min", f->time_constant_s / seconds_per_minute);
    // environment
    column("temperature_air_C", c->temperature_air_C);
    column("humidity_air_percent", c->humidity_air_percent);
    column("wind_speed_m_s", c->wind_speed_m_s);
    column("temperature_substrate_C", c->temperature_substrate_C);
    if (deb)
    {
        column("temperature_correction", f->temperature_correction);
        column("food_water_g_min", f->food_water_kg_s * g_per_min);
        deb_columns(deb, column);
    }
    if (life && life->stages)
        column("life_stage", life->stage);
    if (life && life->periods)
        column("period", life->period);
    if (!behaviour)
        return;
    // behaviour: where the animal is
    const Place &place = *behaviour->place;
    const bool retreat = place.microhabitat.kind == MicrohabitatKind::retreat;
    const bool in_water = place.microhabitat.kind == MicrohabitatKind::water;
    column("shade_percent", retreat || in_water ? missing_value : place.shade_percent);
    column("retreat_depth_cm", retreat ? behaviour->retreat_depth_cm : missing_value);
    column("retreat_shaded", retreat ? (place.microhabitat.shaded_ground ? 1.0 : 0.0) : missing_value);
    // 1 normal to the sun, 2 parallel, 0 in between
    const Orientation orientation = place.posture.orientation;
    column("orientation", orientation == Orientation::normal_to_sun     ? 1.0
                          : orientation == Orientation::parallel_to_sun ? 2.0
                                                                        : 0.0);
    // the body state, its index in body_states with 0 the usual body (R gives its name)
    column("body_state", static_cast<double>(place.posture.body_state));
    column("active", behaviour->active ? 1.0 : 0.0);
    column("in_water", in_water ? 1.0 : 0.0);
    column("water_depth_fraction", in_water ? place.water_depth_fraction : missing_value);
    column("temperature_water_C", in_water ? c->temperature_water_C : missing_value);
}

std::vector<std::string> flux_column_names(bool with_behaviour = false, const DebOutput *deb = nullptr,
                                           const LifeOutput *life = nullptr, bool with_drinking = false,
                                           const NodeColumns *nodes = nullptr)
{
    std::vector<std::string> names;
    const Place place = {};
    const BehaviourOutput behaviour{&place, 0.0, false};
    const DrinkingOutput drinking{0.0};
    const Fluxes no_fluxes{};
    const Conditions no_conditions{};
    flux_columns(0.0, 0.0, &no_fluxes, &no_conditions, nullptr, 0.0, 0.0, with_behaviour ? &behaviour : nullptr, deb,
                 life, with_drinking ? &drinking : nullptr, nodes,
                 [&](const char *name, double) { names.push_back(name); });
    return names;
}

std::vector<double> flux_row(double time_s, double standard_mass_g, const Fluxes *f, const Conditions *c,
                             const std::vector<double> *state, double rehydration_events = missing_value,
                             double rehydration_g = missing_value, const BehaviourOutput *behaviour = nullptr,
                             const DebOutput *deb = nullptr, const LifeOutput *life = nullptr,
                             const DrinkingOutput *drinking = nullptr, const NodeColumns *nodes = nullptr)
{
    std::vector<double> values;
    values.reserve(100);
    flux_columns(time_s, standard_mass_g, f, c, state, rehydration_events, rehydration_g, behaviour, deb, life,
                 drinking, nodes, [&](const char *, double value) { values.push_back(value); });
    return values;
}

// The times the integration must reach: every output time, and every environment time
// (steps never cross them), with times closer than the time tolerance merged.
struct IntegrationTargets
{
    std::vector<double> times;
    std::vector<char> is_output; // per time
    double time_tolerance;
    bool start_is_output;
};
IntegrationTargets integration_targets(std::vector<double> outputs, const std::vector<double> *breakpoints,
                                       double start_time)
{
    IntegrationTargets targets = {};
    std::sort(outputs.begin(), outputs.end());
    const double end_time = outputs.back();
    const double epsilon = 1.0e-9 * std::max(1.0, std::fabs(end_time));
    targets.time_tolerance = epsilon;
    for (double t : outputs)
        if (t > start_time + epsilon)
            targets.times.push_back(t);
    for (double t : *breakpoints)
        if (t > start_time + epsilon && t < end_time - epsilon)
            targets.times.push_back(t);
    std::sort(targets.times.begin(), targets.times.end());
    targets.times.erase(std::unique(targets.times.begin(), targets.times.end(),
                                    [&](double a, double b) { return std::fabs(a - b) < epsilon; }),
                        targets.times.end());
    auto is_output_time = [&](double t) {  // outputs are sorted
    const auto next = std::lower_bound(outputs.begin(), outputs.end(), t - epsilon);
    return next != outputs.end() && std::fabs(*next - t) < epsilon;
  };
    for (double t : targets.times)
        targets.is_output.push_back(is_output_time(t));
    targets.start_is_output = is_output_time(start_time);
    return targets;
}

// the counter of the hours spent in a kind of microhabitat
double *hours_by_kind(MicrohabitatKind kind, double *surface, double *retreat, double *water)
{
    return &(kind == MicrohabitatKind::surface ? *surface : kind == MicrohabitatKind::water ? *water : *retreat);
}

double row_or_default(double row_value, double default_value)
{
    return std::isnan(row_value) ? default_value : row_value;
}

// the kind of place of a microhabitat (foraging_places, spawning_places)
PlaceKind place_kind(MicrohabitatKind kind)
{
    return kind == MicrohabitatKind::surface   ? PlaceKind::surface
           : kind == MicrohabitatKind::retreat ? PlaceKind::retreat
                                               : PlaceKind::water;
}

// The food density of the hour where the animal is: that of the place in the conditions
// (hourly), else the environment condition of the kind of place, else deb_X.
double food_density(const Parameters *p, const Conditions *c, MicrohabitatKind kind)
{
    if (!std::isnan(c->deb_X))
        return c->deb_X;
    const double place = kind == MicrohabitatKind::surface   ? p->deb_X_surface
                         : kind == MicrohabitatKind::retreat ? p->deb_X_retreat
                                                             : p->deb_X_water;
    return place >= 0.0 ? place : p->deb_X;
}

// Whether the animal forages: born (an embryo does not feed), in a kind of place where it
// can (foraging_places), within its voluntary temperatures and above its voluntary minimum
// hydration, and not satiated.
bool forages(const Parameters *p, const ModelOptions *o, bool born, MicrohabitatKind kind, double temperature_core_C,
             double hydration, bool satiated)
{
    const bool can = has(&o->foraging_places, place_kind(kind));
    return born && can && !satiated && temperature_core_C >= p->temperature_voluntary_min_C &&
           temperature_core_C <= p->temperature_voluntary_max_C && hydration >= p->hydration_voluntary_min;
}

// The metabolism of the energy budget for an animal (BodyInputs, core/animal.h)
// from the rates of the budget at T_ref (per physiological day): heat, oxygen (as the
// metabolic heat it supports, 20.1 J/ml O2 at 22414 ml/mol) and the water (g) of the food
// processed (wet less dry), of metabolism, of faeces and of urine. The water of the food
// becomes body water when the food is processed, as in NicheMapR's DEB model: until then it is in the
// stomach, whose wet mass is part of the standard mass.
void use_energy_budget_rates(const Parameters *p, const EnergyBudget *budget, const DebStep *rates, BodyInputs *inputs)
{
    const MassBalance &m = budget->mass_balance;
    const double oxygen_W = -rates->mass.oxygen_mol * 22414.0 * 20.1;
    const double food_dry_g = -rates->mass.food_mol * m.molar_mass_food;
    const double faeces_dry_g = rates->mass.faeces_mol * m.molar_mass_faeces;
    const double urine_dry_g = rates->mass.nitrogen_waste_mol * m.molar_mass_nitrogen_waste;
    const double water_g = food_dry_g * (1.0 / p->deb_d_X - 1.0) + rates->mass.water_mol * 18.01528 -
                           faeces_dry_g * p->deb_faeces_water / (1.0 - p->deb_faeces_water) -
                           urine_dry_g * p->deb_urine_water / (1.0 - p->deb_urine_water);
    // the respiratory quotient of the budget, CO2 produced / O2 consumed (the parameter when
    // no oxygen is consumed)
    const double quotient = rates->mass.oxygen_mol < 0.0 ? rates->mass.carbon_dioxide_mol / -rates->mass.oxygen_mol
                                                         : p->respiratory_quotient;
    inputs->heat_reference_W = rates->mass.heat_J / seconds_per_day;
    inputs->oxygen_reference_W = oxygen_W / seconds_per_day;
    inputs->water_reference_kg_s = water_g * kilograms_per_gram / seconds_per_day;
    inputs->respiratory_quotient = quotient;
}

// Drinking (physiology/drinking.h): whether any stage or period of a life cycle drinks,
// and drinks at a rate (then the water drunk is one more state of the integration).
bool drinks(const LifeCycle *cycle, bool at_rate_only = false)
{
    for (size_t i = 0; i < cycle->sets(); ++i)
    {
        const std::string &how = cycle->set(i)->drinking;
        if (at_rate_only ? how == "rate" : how != "none")
            return true;
    }
    return false;
}

// the vector of a column of the table when every row gives it (else empty)
std::vector<double> table_column(const EnvironmentTable *table, double Conditions::*member, bool every_row = true)
{
    std::vector<double> values;
    bool any = false;
    for (size_t i = 0; i < table->rows.size(); ++i)
    {
        const double value = table->rows[i].*member;
        if (std::isnan(value) && every_row)
            return {};
        any = any || !std::isnan(value);
        values.push_back(value);
    }
    return any ? values : std::vector<double>{};
}

// The water to drink of every row of a table (its usual place: the surface by the patterns
// of drinking_water, the water 1, a retreat 0), the ground being the substrate.
std::vector<double> table_drinking_water(const Parameters *p, const EnvironmentTable *table)
{
    const MicrohabitatKind kind = microhabitat_kind(p->microhabitat.c_str());
    if (kind != MicrohabitatKind::surface)
        return std::vector<double>(table->rows.size(), kind == MicrohabitatKind::water ? 1.0 : 0.0);
    DrinkingWeather w = {};
    w.time_s = table->times;
    w.rainfall_mm = table_column(table, &Conditions::rainfall_mm);
    w.dew_mm_h = table_column(table, &Conditions::dew_mm_h);
    w.temperature_ground_C = table_column(table, &Conditions::temperature_substrate_C);
    w.temperature_air_C = table_column(table, &Conditions::temperature_air_C);
    w.humidity_air_percent = table_column(table, &Conditions::humidity_air_percent);
    w.available = table_column(table, &Conditions::drinking_water_available, false);
    const ModelOptions o = resolve_options(p);
    return drinking_water_by_hour(p, &o, &w);
}

// The water to drink at the surface of every hour of a microclimate (the ground: the soil
// surface under minimum shade).
std::vector<double> surface_drinking_water(const Parameters *p, const Microclimate *m)
{
    DrinkingWeather w = {};
    for (size_t i = 0; i < m->hours(); ++i)
        w.time_s.push_back(static_cast<double>(i) * 3600.0);
    w.rainfall_mm = m->rainfall_mm;
    w.dew_mm_h = m->dew_mm_h;
    if (!m->open_soil.temperature_C.empty())
        w.temperature_ground_C = m->open_soil.temperature_C[0];
    w.temperature_air_C = m->open.temperature_air_C;
    w.humidity_air_percent = m->open.humidity_air_percent;
    w.available = m->drinking_water_available;
    const ModelOptions o = resolve_options(p);
    return drinking_water_by_hour(p, &o, &w);
}

// The animals of a life cycle (life_cycle.h), built once: one animal (with a microclimate,
// with the rules of its behaviour) per distinct parameter set, and the set of the current
// hour. A life cycle that does not change has one animal. What the body brings to an
// evaluation (BodyInputs: the metabolism of the energy budget, drinking) and what behaviour
// carries from hour to hour (BehaviourMemory) belong to the run, not to an animal: the
// budget is one for the whole cycle, so a new stage starts with its rates, and with the
// hydration target (recovering) and the counts of the run so far.
struct LifeAnimal
{
    Animal animal;
    std::unique_ptr<BehaviourRules> behaviour; // with a microclimate
};
struct LifeAnimals
{
    const LifeCycle *cycle = nullptr;
    bool changes = false;
    std::vector<size_t> animal_of_set; // per parameter set
    // on the heap, so that the animal of the hour keeps its address
    std::vector<std::unique_ptr<LifeAnimal>> animals;
    std::vector<const Parameters *> parameters; // per animal
    size_t current = 0, set = 0;                // the animal and the parameter set of the hour
};

// The standard mass of the body (g): the wet mass of the energy budget, or for an embryo
// carried by its mother (viviparous) the mother's, standard_mass_g of her parameters p.
double body_standard_mass_g(const Parameters *p, const EnergyBudget *budget, const DebState *s)
{
    return carried_by_mother(budget, s) ? p->standard_mass_g : masses(budget, s).total_g;
}

// An egg (an embryo of an oviparous species) stays at its usual place: behaviour does not
// move it, as it does not feed.
bool egg_stays_put(const EnergyBudget *budget, const DebState *s)
{
    return budget && life_stage_index(budget, s) == 0 && !viviparous(budget);
}

// the set of an hour; true when the animal changed
bool select_animal(LifeAnimals *life, size_t hour, const EnergyBudget *budget, const DebState *state)
{
    life->set = select_set(life->cycle, hour, budget, state);
    const size_t next = life->animal_of_set[life->set];
    if (next == life->current)
        return false;
    life->current = next;
    return true;
}

LifeAnimals make_life_animals(const LifeCycle *cycle, const PlaceConditions *places, const EnergyBudget *budget,
                              const DebState *state)
{
    LifeAnimals life = {};
    life.cycle = cycle;
    life.changes = ectophys::changes(cycle);
    for (size_t i = 0; i < cycle->sets(); ++i)
    {
        size_t same = life.animals.size();
        for (size_t j = 0; j < i && life.changes; ++j)
        {
            if (first_difference(cycle->set(i), cycle->set(j), [](const char *) { return true; }).empty())
            {
                same = life.animal_of_set[j];
                break;
            }
        }
        if (!life.changes && i > 0)
            same = 0;
        life.animal_of_set.push_back(same);
        if (same < life.animals.size())
            continue;
        const Parameters &p = *cycle->set(i);
        std::unique_ptr<LifeAnimal> one(new LifeAnimal);
        one->animal = make_animal(&p, budget ? body_standard_mass_g(&p, budget, state) : p.standard_mass_g);
        if (places)
            one->behaviour.reset(new BehaviourRules(make_behaviour_rules(&p, &one->animal, places)));
        life.animals.push_back(std::move(one));
        life.parameters.push_back(&p);
    }
    select_animal(&life, 0, budget, state);
    return life;
}

// the outputs of the hour: stage and period
LifeOutput life_output(const LifeAnimals *life, const EnergyBudget *budget, const DebState *state)
{
    const bool stages = budget != nullptr && life->changes;
    return LifeOutput{stages, !life->cycle->periods.empty(),
                      stages ? static_cast<double>(life_stage(budget, state)) + 1.0 : missing_value,
                      life->set >= stage_count ? static_cast<double>(life->set - stage_count + 1) : 0.0};
}

// The environment of a transient run: a table, or the places of a microclimate among
// which behaviour chooses every hour.
struct RunEnvironment
{
    const EnvironmentTable *table = nullptr;
    const PlaceConditions *places = nullptr;
};

// A transient run of one animal (with its life cycle), as data: what it is, and everything
// that changes from one time to the next. The functions below advance it, and
// run_transient() calls them in order. (Several animals in one environment would be several
// of these, advanced together from knot to knot.)
struct TransientRun
{
    // what is run: the settings and the energy budget are those of every stage and period
    const Parameters *settings = nullptr;
    RunEnvironment environment;
    // the energy budget (deb) sets the standard mass, which grows, the metabolism and the stage
    std::unique_ptr<EnergyBudget> budget;
    DebState deb_state;
    // the animals of the life cycle, and that of the hour (its stage or period) with its parameters
    LifeAnimals life;
    Animal *animal = nullptr;
    const BehaviourRules *behaviour = nullptr; // with behaviour
    const Parameters *parameters = nullptr;
    long animal_changes = 0;
    // the times: the knots (the input times, hours of a microclimate), and every time the
    // integration must reach (knots and outputs)
    std::vector<double> knots;
    double start = 0.0;
    IntegrationTargets targets;
    // where the animal is (without behaviour, its usual place) and since when on its soil
    Place place;
    // the rows of the places evaluated last (microhabitats.h), for the integration and behaviour
    PlaceRows place_rows;
    double contact_start = 0.0;
    // the integration: the layout of the state, the start of each skin balance and the
    // integrator (whose derivatives read this run)
    StateLayout layout;
    SkinGuess skin_guess;
    OdeIntegrator integrator;
    // what the body brings to an evaluation, whichever the animal of the hour: the metabolism
    // of the energy budget (plan_energy_budget()) and whether it drinks (plan_drinking())
    BodyInputs inputs;
    // with behaviour, what it carries from hour to hour, whichever the animal of the hour
    BehaviourMemory memory;
    // the energy budget over the last hour (for the outputs) and for the coming one
    DebStep deb_step;
    double deb_seconds = 0.0, deb_time = 0.0;
    bool foraging = false;          // in the hour that ends at the next knot
    double food_f = 1.0;            // and the scaled functional response there
    double deb_temperature_C = 0.0; // and the body temperature at its start (kappa(T), romoli)
    // drinking: whether any stage drinks, thirsty in the coming hour, and the water of refills
    bool drinking = false, thirsty = false;
    long refills = 0;
    double refill_kg = 0.0;
    // events: lethal dehydration (rehydrate or stop) and full hydration
    bool rehydrate = false;
    int events = 0;
    long full_events = 0;
    double rehydration_water_kg = 0.0;
    std::vector<double> event_times;
    // behaviour: the hours in each kind of place, and on a dry pond's bed
    double hours_surface = 0.0, hours_retreat = 0.0, hours_water = 0.0, hours_active = 0.0, hours_dry_bed = 0.0;
    bool on_dry_bed = false;
    long place_changes = 0;
    // how it ended, and the outputs
    bool stopped = false;
    double stop_time = 0.0;
    std::string stop_reason = "none";
    NodeColumns nodes;
    SimulationResult out;
};

// the conditions where the animal is at time t, and the time since it came onto its soil
Conditions conditions_now(TransientRun *run, double t)
{
    return run->behaviour ? conditions_at(run->environment.places, &run->place_rows, &run->place.microhabitat,
                                          position(&run->place), t)
                          : conditions_at(run->environment.table, t);
}
double contact_time(const TransientRun *run, const Conditions *c, double t)
{
    return run->behaviour ? t - run->contact_start : t - row_or_default(c->soil_contact_start_s, run->start);
}

// the water drunk since the start (g), at a rate and in refills
double drunk_g(const TransientRun *run, const std::vector<double> *y)
{
    return 1000.0 * ((run->layout.drinking >= 0 ? (*y)[run->layout.drinking] : 0.0) + run->refill_kg);
}

// one output row at time t of the state y
void record_output(TransientRun *run, double t, const std::vector<double> *y)
{
    TimeBlock("output row");
    const StateLayout &l = run->layout;
    const Conditions c = conditions_now(run, t);
    const BodyNodes nodes = nodes_in(run->animal, &l, y->data());
    const Fluxes f = fluxes(run->animal, &run->inputs, &c, contact_time(run, &c, t), (*y)[l.temperature_core],
                            (*y)[l.body_mass], &run->place.posture, true, nullptr, &nodes);
    const double standard_mass_g = run->animal->standard_mass_kg / kilograms_per_gram;
    const DebOutput deb{run->budget.get(), &run->deb_state, &run->deb_step, run->deb_seconds, run->foraging};
    const DebOutput *with_deb = run->budget ? &deb : nullptr;
    const LifeOutput where_in_life = life_output(&run->life, run->budget.get(), &run->deb_state);
    const DrinkingOutput drank{drunk_g(run, y)};
    const DrinkingOutput *with_drinking = run->drinking ? &drank : nullptr;
    if (!run->behaviour)
    {
        run->out.rows.push_back(flux_row(t, standard_mass_g, &f, &c, y, run->events, run->rehydration_water_kg * 1000.0,
                                        nullptr, with_deb, &where_in_life, with_drinking, &run->nodes));
        return;
    }
    const BehaviourOutput where{
        &run->place, run->environment.places->climate.depths_cm[run->place.microhabitat.node],
        is_active(run->behaviour, run->animal, &run->place, (*y)[l.temperature_core], (*y)[l.body_mass])};
    run->out.rows.push_back(flux_row(t, standard_mass_g, &f, &c, y, run->events, run->rehydration_water_kg * 1000.0,
                                     &where, with_deb, &where_in_life, with_drinking, &run->nodes));
}

void stop_run(TransientRun *run, double t, const char *reason)
{
    record_output(run, t, &run->integrator.state);
    run->stopped = true;
    run->stop_time = t;
    run->stop_reason = reason;
}

// At an event of the integration. Full hydration: the body is set to its standard mass.
// Lethal dehydration: rehydrate and continue, or stop the run with a last output at the
// event. Returns whether the run goes on.
bool continue_after_event(TransientRun *run)
{
    const double t = run->integrator.time;
    const double standard_mass_kg = run->animal->standard_mass_kg;
    std::vector<double> y = run->integrator.state;
    if (y[run->layout.body_mass] > standard_mass_kg)
    { // full hydration
        y[run->layout.body_mass] = standard_mass_kg;
        ++run->full_events;
        set_state(&run->integrator, &y);
        return true;
    }
    if (!run->rehydrate)
    {
        stop_run(run, t, "lethal dehydration");
        return false;
    }
    ++run->events;
    run->event_times.push_back(t);
    run->rehydration_water_kg += standard_mass_kg - y[run->layout.body_mass];
    y[run->layout.body_mass] = standard_mass_kg;
    set_state(&run->integrator, &y);
    return true;
}

// Integrates to time t, through the events on the way. Returns whether the run goes on.
bool advance_to(TransientRun *run, double t)
{
    while (advance_to(&run->integrator, t) == IntegrationOutcome::event)
    {
        if (!continue_after_event(run))
            return false;
    }
    return true;
}

// with the DEB stomach, whether the animal is satiated (it does not forage)
bool satiated(const TransientRun *run)
{
    const Parameters &p = *run->settings;
    if (!run->budget || !p.deb_gut)
        return false;
    const DebState &s = run->deb_state;
    const double volume = s.length_cm * s.length_cm * s.length_cm;
    return s.stomach_J >= p.deb_stomach_satiation * p.deb_E_sm * volume;
}

// Behaviour, at the start of every hour (knot): the place of the coming hour. An animal in
// the water when the pond is dry dies (stop) or waits on the dry bed until the water
// returns. Returns whether the run goes on.
bool choose_place(TransientRun *run, size_t knot)
{
    if (!run->behaviour || knot + 1 >= run->knots.size())
        return true;
    const StateLayout &l = run->layout;
    const BehaviourRules &rules = *run->behaviour;
    const Microclimate &climate = run->environment.places->climate;
    run->memory.satiated = satiated(run);
    const std::vector<double> &y = run->integrator.state;
    const double t = run->knots[knot], hours = (run->knots[knot + 1] - t) / 3600.0;
    const BodyNodes nodes = nodes_in(run->animal, &l, y.data());
    Place next = egg_stays_put(run->budget.get(), &run->deb_state)
                     ? rules.default_place
                     : choose_place(&rules, &run->memory, run->animal, &run->inputs, run->environment.places,
                                    &run->place_rows, knot, t, run->knots[knot + 1], y[l.temperature_core],
                                    y[l.body_mass], &run->place, t - run->contact_start, &nodes);
    const bool dry = !climate.water_present(knot);
    const Place bed = dry_bed(run->animal);
    if (next.microhabitat.kind == MicrohabitatKind::water && dry)
    {
        if (run->animal->options.on_dry_pond == OnDryPond::stop)
        {
            stop_run(run, t, "dry pond");
            return false;
        }
        next = bed;
        run->on_dry_bed = true;
    }
    else if (!dry || !same_place(&next, &bed))
    {
        run->on_dry_bed = false;
    }
    if (run->on_dry_bed)
        run->hours_dry_bed += hours;
    *hours_by_kind(next.microhabitat.kind, &run->hours_surface, &run->hours_retreat, &run->hours_water) += hours;
    if (is_active(&rules, run->animal, &next, y[l.temperature_core], y[l.body_mass]))
        run->hours_active += hours;
    if (same_place(&next, &run->place))
        return true;
    if (!same_soil(&next, &run->place))
        run->contact_start = t;
    run->place = next;
    ++run->place_changes;
    set_state(&run->integrator, &y); // the derivatives change with the place,
    restart_step(&run->integrator); // and so may the time scale
    return true;
}

// The energy budget, every hour (knot): the budget advances by the physiological time of
// the hour (the integrated c_T), with the foraging decided at its start; a clutch ready is
// laid if the body temperature is in the voluntary range; the standard mass becomes the
// new wet mass (the hydration m / W is kept); an animal whose reserve density fell below
// 0.1 dies of starvation, and with deb_ageing_death = median an animal whose survival fell
// below 0.5 dies of ageing. Returns whether the run goes on.
bool update_energy_budget(TransientRun *run, double t)
{
    const StateLayout &l = run->layout;
    const Parameters &q = *run->parameters;
    std::vector<double> y = run->integrator.state;
    run->deb_seconds = t - run->deb_time;
    // the breeding season of the hour (deb/reproduction.h), from its day and the body
    // temperature at its start
    update_breeding_season(&run->budget->reproduction, &run->deb_state, conditions_now(run, run->deb_time).day_of_year,
                           run->settings->latitude_deg, run->deb_temperature_C, run->deb_seconds / 3600.0);
    run->deb_step = advance(run->budget.get(), &run->deb_state, y[l.deb_time], run->foraging,
                           y[l.deb_time] / std::max(run->deb_seconds / seconds_per_day, 1.0e-30), run->food_f,
                           run->deb_temperature_C);
    run->deb_time = t;
    const double core = y[l.temperature_core];
    // a clutch is laid (viviparous: the young are born) where the animal can spawn
    // (spawning_places), in its voluntary temperatures
    const MicrohabitatKind where =
        run->behaviour ? run->place.microhabitat.kind : microhabitat_kind(q.microhabitat.c_str());
    if (core >= q.temperature_voluntary_min_C && core <= q.temperature_voluntary_max_C &&
        has(&run->animal->options.spawning_places, place_kind(where)))
    {
        spawn(run->budget.get(), &run->deb_state);
    }
    const double standard_mass_kg = body_standard_mass_g(&q, run->budget.get(), &run->deb_state) * kilograms_per_gram;
    y[l.body_mass] *= standard_mass_kg / run->animal->standard_mass_kg;
    set_standard_mass(run->animal, standard_mass_kg / kilograms_per_gram);
    y[l.deb_time] = 0.0;
    set_state(&run->integrator, &y);
    if (run->deb_state.starved)
    {
        stop_run(run, t, "starvation");
        return false;
    }
    if (died_of_ageing(run->budget.get(), &run->deb_state))
    {
        stop_run(run, t, "ageing");
        return false;
    }
    return true;
}

// For the coming hour: whether the animal forages (forages(): where it is, its temperature
// and hydration, satiation), the food where it is, and the metabolic heat and oxygen
// consumption at T_ref from the rates of the budget.
void plan_energy_budget(TransientRun *run)
{
    const StateLayout &l = run->layout;
    const Parameters &q = *run->parameters;
    const std::vector<double> &y = run->integrator.state;
    const double core = y[l.temperature_core];
    // where the animal is: its place (behaviour) or the microhabitat of the parameters
    const MicrohabitatKind kind =
        run->behaviour ? run->place.microhabitat.kind : microhabitat_kind(q.microhabitat.c_str());
    const bool born = life_stage_index(run->budget.get(), &run->deb_state) >= 1;
    run->foraging = forages(&q, &run->animal->options, born, kind, core, y[l.body_mass] / run->animal->standard_mass_kg,
                            satiated(run));
    // the food of the hour where the animal is: f = deb_f X / (X + K)
    const Conditions now = conditions_now(run, run->integrator.time);
    run->food_f = functional_response(&q, food_density(&q, &now, kind));
    run->deb_temperature_C = core;
    run->inputs.carried = carried_by_mother(run->budget.get(), &run->deb_state);
    const DebStep rates = rates_at(run->budget.get(), &run->deb_state, run->foraging, run->food_f, core);
    use_energy_budget_rates(run->settings, run->budget.get(), &rates, &run->inputs);
    set_state(&run->integrator, &y); // the derivatives changed
}

// At a knot: the animal of the hour (its stage, set by the energy budget, or its period).
// When it changes, the new animal has the same hydration m / W (with the budget's standard
// mass) and the behaviour memory of the run goes on.
void change_animal(TransientRun *run, size_t knot)
{
    if (!run->life.changes || !select_animal(&run->life, knot, run->budget.get(), &run->deb_state))
        return;
    const StateLayout &l = run->layout;
    std::vector<double> y = run->integrator.state;
    const double hydration = y[l.body_mass] / run->animal->standard_mass_kg;
    LifeAnimal &next = *run->life.animals[run->life.current];
    if (run->budget)
    {
        set_standard_mass(&next.animal, body_standard_mass_g(run->life.parameters[run->life.current], run->budget.get(),
                                                             &run->deb_state));
    }
    // a node the last stage did not have starts at the core temperature
    if (l.shell >= 0 && next.animal.has_shell && !run->animal->has_shell)
        y[l.shell] = y[l.temperature_core];
    if (l.limbs >= 0 && next.animal.has_limbs && !run->animal->has_limbs)
        y[l.limbs] = y[l.temperature_core];
    y[l.body_mass] = hydration * next.animal.standard_mass_kg;
    // the posture of the new animal: with behaviour, the same orientation and body state
    // (by name); without, its own usual posture
    run->place.posture =
        run->behaviour ? posture_like(&next.animal, &run->place.posture, run->animal) : next.animal.default_posture;
    run->animal = &next.animal;
    run->behaviour = next.behaviour.get();
    run->parameters = run->life.parameters[run->life.current];
    ++run->animal_changes;
    set_state(&run->integrator, &y);
    restart_step(&run->integrator);
}

// Drinking, at every hour (knot): before the choice of place, whether the animal is
// thirsty (drinking_thirsty()) and so drinks in the coming hour at a rate (the predictions
// of the choice then include it).
void plan_drinking(TransientRun *run)
{
    if (!run->drinking)
        return;
    const StateLayout &l = run->layout;
    std::vector<double> y = run->integrator.state;
    const Drinking how = run->animal->options.drinking;
    run->thirsty = how != Drinking::none &&
                   drinking_thirsty(run->parameters, run->thirsty, y[l.body_mass] / run->animal->standard_mass_kg,
                                    y[l.temperature_core]);
    const bool at_rate = run->thirsty && how == Drinking::rate;
    if (at_rate == run->inputs.drinking)
        return;
    run->inputs.drinking = at_rate;
    set_state(&run->integrator, &y); // the derivatives changed
}

// After the choice of place, a thirsty animal that refills drinks a fraction a of its
// deficit at once where it is: m -> m + a (W - m).
void refill(TransientRun *run, double t)
{
    if (!run->drinking || !run->thirsty || run->animal->options.drinking != Drinking::refill)
        return;
    const StateLayout &l = run->layout;
    const double available = conditions_now(run, t).drinking_water_available;
    std::vector<double> y = run->integrator.state;
    const double deficit = std::max(run->animal->standard_mass_kg - y[l.body_mass], 0.0);
    const double drunk = available > 0.0 ? available * deficit : 0.0;
    if (!(drunk > 0.0))
        return;
    y[l.body_mass] += drunk;
    run->refill_kg += drunk;
    ++run->refills;
    set_state(&run->integrator, &y);
    restart_step(&run->integrator);
}

// the knot at a target time (or -1)
long knot_of(const TransientRun *run, double t)
{
    const double tolerance = run->targets.time_tolerance;
    const auto next = std::lower_bound(run->knots.begin(), run->knots.end(), t - tolerance);
    if (next == run->knots.end() || std::fabs(*next - t) >= tolerance)
        return -1;
    return next - run->knots.begin();
}

// The run at its start: the animal of the first hour, the times, the state and the
// integrator. On the heap, because the integrator's derivatives refer to it.
std::unique_ptr<TransientRun> start_transient(const LifeCycle *cycle, RunEnvironment environment)
{
    std::unique_ptr<TransientRun> started(new TransientRun);
    TransientRun &run = *started;
    const Parameters &p = cycle->stages[0];
    run.settings = &p;
    run.environment = environment;
    if (p.deb)
    {
        run.budget.reset(new EnergyBudget(make_energy_budget(&p)));
        run.deb_state = initial_state(run.budget.get());
    }
    run.life = make_life_animals(cycle, environment.places, run.budget.get(), &run.deb_state);
    run.inputs.budget = run.budget.get();
    LifeAnimal &first_animal = *run.life.animals[run.life.current];
    run.animal = &first_animal.animal;
    run.behaviour = first_animal.behaviour.get();
    run.parameters = run.life.parameters[run.life.current];
    run.knots = run.behaviour ? environment.places->times : environment.table->times;
    run.start = run.knots.front();
    const double end = run.knots.back();
    std::vector<double> output_times;
    if (p.output_interval_s > 0.0)
    {
        for (double t = run.start; t < end - 1e-9; t += p.output_interval_s)
            output_times.push_back(t);
        output_times.push_back(end);
    }
    else
    {
        output_times = run.knots;
    }
    // where the animal is (always the posture of the parameters without behaviour)
    run.place = run.behaviour ? run.behaviour->default_place : Place{};
    if (!run.behaviour)
        run.place.posture = run.animal->default_posture;
    run.contact_start = run.start;
    // the state: with the energy budget, drinking at a rate, and a shell or limbs in any
    // stage, one more state each. T_c(0) = temperature_initial_C (-999: the first air
    // temperature), m(0) = hydration_initial W, the shell and limbs at T_c(0), and no water
    // exchanged yet
    run.drinking = drinks(cycle);
    run.nodes = node_columns(cycle);
    run.layout = state_layout(run.budget != nullptr, drinks(cycle, true), run.nodes.shell, run.nodes.limbs);
    const StateLayout &l = run.layout;
    std::vector<double> state(l.size, 0.0);
    const Conditions first = conditions_now(&run, run.start);
    state[l.temperature_core] = p.temperature_initial_C <= -998.0 ? first.temperature_air_C : p.temperature_initial_C;
    state[l.body_mass] = p.hydration_initial * run.animal->standard_mass_kg;
    if (l.shell >= 0)
        state[l.shell] = state[l.temperature_core];
    if (l.limbs >= 0)
        state[l.limbs] = state[l.temperature_core];

    SolverOptions options = {};
    options.method = run.animal->options.solver;
    // the states the rates depend on: the temperatures and the body mass (the others are
    // totals since the start)
    options.coupled_states = {static_cast<size_t>(l.temperature_core), static_cast<size_t>(l.body_mass)};
    if (l.shell >= 0)
        options.coupled_states.push_back(static_cast<size_t>(l.shell));
    if (l.limbs >= 0)
        options.coupled_states.push_back(static_cast<size_t>(l.limbs));
    options.maximum_step = p.solver_step_max_s;
    // the temperatures: solver_tolerance (relative) and solver_tolerance_C (absolute); the
    // body mass, the water totals since the start and the
    // physiological time: solver_tolerance_water (relative, and absolute as a fraction of the
    // standard mass: the totals start at 0, where a relative tolerance alone would ask for
    // every digit).
    options.relative_tolerance.assign(l.size, p.solver_tolerance_water);
    options.absolute_tolerance.assign(l.size, p.solver_tolerance_water * run.animal->standard_mass_kg);
    if (run.budget)
        options.absolute_tolerance[l.deb_time] = 1.0e-8; // d
    for (long node : {l.temperature_core, l.shell, l.limbs})
    {
        if (node < 0)
            continue;
        options.relative_tolerance[node] = p.solver_tolerance;
        options.absolute_tolerance[node] = p.solver_tolerance_C;
    }

    run.deb_time = run.start;
    run.deb_temperature_C = p.temperature_initial_C;
    const DebOutput deb_output{run.budget.get(), &run.deb_state, &run.deb_step, 0.0, false};
    const LifeOutput first_life = life_output(&run.life, run.budget.get(), &run.deb_state);
    run.out.columns = flux_column_names(run.behaviour != nullptr, run.budget ? &deb_output : nullptr, &first_life,
                                        run.drinking, &run.nodes);
    // the derivatives of the animal of the hour, where it is
    DerivativeFunction rhs = [&run](double t, const std::vector<double> *y, std::vector<double> *dydt)
    {
        TimeBlock("derivatives");
        const Conditions c = conditions_now(&run, t);
        dydt->resize(y->size());
        derivatives(run.animal, &run.inputs, &run.layout, &c, contact_time(&run, &c, t), y->data(), &run.place.posture,
                    dydt->data(), &run.skin_guess);
    };
    // the events: lethal dehydration, where m / W - hydration_lethal crosses zero, and full
    // hydration: the body cannot hold more water than its standard mass. Drinking and
    // urination switch there, and a long step could carry the body past it, so where
    // 1 - m / W crosses a little below zero the step stops (located as lethal dehydration)
    // and the body is set to full hydration, m = W
    StopFunction lethal_or_full = [&run](const std::vector<double> *y)
    {
        const double overfull = 1.0e-9;
        const double hydration = (*y)[run.layout.body_mass] / run.animal->standard_mass_kg;
        return std::min(hydration - run.parameters->hydration_lethal, 1.0 + overfull - hydration);
    };
    // "rehydrate": at lethal dehydration the body mass is reset to the standard mass and
    // the run continues; the events and the water added are reported
    run.rehydrate = p.on_lethal_dehydration == "rehydrate";
    if (!run.rehydrate && p.on_lethal_dehydration != "stop")
    {
        throw std::invalid_argument("on_lethal_dehydration must be stop or rehydrate");
    }
    run.targets = integration_targets(output_times, &run.knots, run.start);
    options.time_tolerance = run.targets.time_tolerance;
    run.integrator = make_ode_integrator(rhs, lethal_or_full, state, run.start, options);
    return started;
}

// At the start (the animal can start below the lethal hydration, an event at once): the
// plans of the first hour, its first output and its first place. Returns whether the run
// goes on.
bool begin_transient(TransientRun *run)
{
    if (!advance_to(run, run->start))
        return false;
    if (run->budget)
        plan_energy_budget(run); // for the first output, then for the first hour
    if (run->targets.start_is_output)
        record_output(run, run->start, &run->integrator.state);
    plan_drinking(run);
    if (!choose_place(run, 0))
        return false;
    refill(run, run->start);
    if (run->budget)
        plan_energy_budget(run);
    return true;
}

// After the integration reached target i: an output if it is an output time, and at a
// knot (an hour) everything that happens there, in order. Returns whether the run goes on.
bool at_target(TransientRun *run, size_t i)
{
    const double t = run->targets.times[i];
    const bool hourly = run->behaviour || run->budget || run->life.changes || run->drinking;
    const long knot = hourly ? knot_of(run, t) : -1;
    if (run->budget && knot >= 0 && !update_energy_budget(run, t))
        return false;
    if (run->targets.is_output[i])
        record_output(run, t, &run->integrator.state);
    if (knot < 0)
        return true;
    change_animal(run, static_cast<size_t>(knot));
    plan_drinking(run);
    if (!choose_place(run, static_cast<size_t>(knot)))
        return false;
    refill(run, t);
    if (run->budget)
        plan_energy_budget(run);
    return true;
}

// The run information: how it ended, what the integrator did, and what the run counted.
void finish_transient(TransientRun *run, SimulationResult *out)
{
    const OdeIntegrator &integrator = run->integrator;
    std::ostringstream times;
    for (size_t i = 0; i < run->event_times.size(); ++i)
        times << (i ? ";" : "") << run->event_times[i];
    out->columns = std::move(run->out.columns);
    out->rows = std::move(run->out.rows);
    out->stopped_early = run->stopped;
    out->stop_time_s = run->stopped ? run->stop_time : 0.0;
    out->stop_reason = run->stop_reason;
    out->info = {{"mode", "transient"},
                {"stopped_early", run->stopped ? "true" : "false"},
                {"stop_time_s", run->stopped ? format_number(run->stop_time) : "NA"},
                {"stop_reason", out->stop_reason},
                {"rehydration_events", std::to_string(run->events)},
                {"rehydration_g", format_number(run->rehydration_water_kg * 1000.0)},
                {"rehydration_times_s", times.str()},
                {"steps_accepted", std::to_string(integrator.accepted_steps)},
                {"steps_rejected", std::to_string(integrator.rejected_steps)},
                {"evaluations", std::to_string(integrator.evaluations)},
                {"full_hydration_events", std::to_string(run->full_events)},
                {"steps_rosenbrock", std::to_string(integrator.rosenbrock_steps)}};
    if (run->life.changes)
        out->info.push_back({"animal_changes", std::to_string(run->animal_changes)});
    if (run->drinking)
    {
        out->info.push_back({"drinking_g", format_number(drunk_g(run, &integrator.state))});
        out->info.push_back({"drinking_refills", std::to_string(run->refills)});
    }
    if (run->budget)
    {
        out->info.push_back({"deb_E_0", format_number(run->budget->egg_reserve_J)});
        out->info.push_back({"deb_eggs", format_number(run->deb_state.eggs)});
        out->info.push_back({"deb_clutches", format_number(run->deb_state.clutches)});
        if (continuous_reproduction(run->budget.get()))
        {
            out->info.push_back({"deb_reproduction_released_J", format_number(run->deb_state.reproduction_released_J)});
        }
    }
    if (run->behaviour)
    {
        out->info.push_back({"hours_surface", format_number(run->hours_surface)});
        out->info.push_back({"hours_retreat", format_number(run->hours_retreat)});
        out->info.push_back({"hours_water", format_number(run->hours_water)});
        out->info.push_back({"hours_active", format_number(run->hours_active)});
        out->info.push_back({"place_changes", std::to_string(run->place_changes)});
        out->info.push_back({"predictions", std::to_string(run->memory.predictions)});
        if (run->environment.places->climate.has_water())
        {
            out->info.push_back({"hours_dry_bed", format_number(run->hours_dry_bed)});
        }
    }
}

// A transient run: from its start, through every target time, to its information.
void run_transient(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *out)
{
    TimeBlock("transient run");
    std::unique_ptr<TransientRun> run = start_transient(cycle, environment);
    try
    {
        bool running = begin_transient(run.get());
        for (size_t i = 0; running && i < run->targets.times.size(); ++i)
        {
            running = advance_to(run.get(), run->targets.times[i]) && at_target(run.get(), i);
        }
    }
    catch (const std::exception &error)
    {
        throw std::runtime_error(std::string(error.what()) +
                                 " (transient run, at t = " + format_number(run->integrator.time) + " s)");
    }
    finish_transient(run.get(), out);
}

// Mode given: the body temperature of every row is given (temperature_core_C), for example
// measured. With the weather columns, the heat and water fluxes of each row at that
// temperature (at the hydration of the row, or hydration_initial); with the DEB model, the
// energy budget through the rows. Row i's temperature_core_C and foraging (0 or 1) hold
// until row i + 1; the DEB columns of a row are the state at its time and what happened
// over the interval that ended there. At least one of the two is needed.
void run_given(const Parameters *p, const EnvironmentTable *environment, SimulationResult *out)
{
    const size_t rows = environment->rows.size();
    size_t with_weather = 0;
    for (size_t i = 0; i < rows; ++i)
    {
        const Conditions &c = environment->rows[i];
        if (std::isnan(c.temperature_core_C))
            throw std::invalid_argument("mode given needs temperature_core_C in every row");
        if (c.foraging != 0.0 && c.foraging != 1.0)
            throw std::invalid_argument("foraging must be 0 (no) or 1 (yes)");
        if (i > 0 && !(c.time_s > environment->rows[i - 1].time_s))
            throw std::invalid_argument("time_s must increase");
        if (!std::isnan(c.temperature_air_C) && !std::isnan(c.humidity_air_percent) && !std::isnan(c.wind_speed_m_s))
        {
            ++with_weather;
        }
    }
    if (with_weather != 0 && with_weather != rows)
    {
        throw std::invalid_argument("mode given: the weather columns (temperature_air_C, humidity_air_percent, "
                                    "wind_speed_m_s) must be in every row or in none");
    }
    const bool with_fluxes = with_weather == rows;
    if (!with_fluxes && !p->deb)
    {
        throw std::invalid_argument("mode given computes the heat and water fluxes at the given body temperature "
                                    "(needs the weather columns) or the energy budget (deb = std or romoli)");
    }
    std::unique_ptr<EnergyBudget> budget;
    DebState s = {};
    if (p->deb)
    {
        budget.reset(new EnergyBudget(make_energy_budget(p)));
        s = initial_state(budget.get());
    }
    std::unique_ptr<Animal> animal; // with the weather columns
    BodyInputs inputs = {};
    if (with_fluxes)
    {
        if (budget && life_stage_index(budget.get(), &s) == 0)
        {
            throw std::invalid_argument("mode given with the weather columns starts the DEB model at birth or later; "
                                        "without them it also runs eggs");
        }
        animal.reset(new Animal(make_animal(p, budget ? masses(budget.get(), &s).total_g : p->standard_mass_g)));
        inputs.budget = budget.get();
    }
    DebStep step = {};
    double seconds = 0.0;
    bool foraging = environment->rows[0].foraging == 1.0; // over the interval that ended at the row
    // and the scaled functional response there, of the food of the row (or the parameters)
    const MicrohabitatKind given_place = microhabitat_kind(p->microhabitat.c_str());
    double food_f = functional_response(p, food_density(p, &environment->rows[0], given_place));
    // without the weather: the time, the body temperature, the mass and metabolism, and the
    // energy budget
    auto budget_columns = [&](const Conditions *c, auto column)
    {
        const double correction = temperature_correction(budget.get(), c->temperature_core_C);
        column("time_s", c->time_s);
        column("temperature_core_C", c->temperature_core_C);
        column("temperature_correction", correction);
        column("standard_mass_g", masses(budget.get(), &s).total_g);
        column("metabolism_W", rates_at(budget.get(), &s, foraging, food_f, c->temperature_core_C).mass.heat_J /
                                   seconds_per_day * correction);
        const DebOutput row{budget.get(), &s, &step, seconds, foraging};
        deb_columns(&row, column);
    };
    const DebOutput deb_output{budget.get(), &s, &step, 0.0, false};
    // drinking (at a rate, in the fluxes): thirsty at the hydration of the row
    const bool drinking = with_fluxes && p->drinking != "none";
    const DrinkingOutput drank{missing_value};
    if (with_fluxes)
    {
        NodeColumns nodes = {};
        add_node_columns(p, &nodes);
        out->columns = flux_column_names(false, budget ? &deb_output : nullptr, nullptr, drinking, &nodes);
    }
    else
    {
        const Conditions no_conditions{};
        budget_columns(&no_conditions, [&](const char *name, double) { out->columns.push_back(name); });
    }
    const double contact_equilibrium = std::numeric_limits<double>::infinity();
    bool stopped = false;
    for (size_t i = 0; i < rows; ++i)
    {
        const Conditions &c = environment->rows[i];
        if (i > 0)
        {
            const Conditions &previous = environment->rows[i - 1];
            seconds = c.time_s - previous.time_s;
            foraging = previous.foraging == 1.0;
            food_f = functional_response(p, food_density(p, &previous, given_place));
            if (budget)
            {
                const double correction = temperature_correction(budget.get(), previous.temperature_core_C);
                update_breeding_season(&budget->reproduction, &s, previous.day_of_year, p->latitude_deg,
                                       previous.temperature_core_C, seconds / 3600.0);
                step = advance(budget.get(), &s, correction * seconds / seconds_per_day, foraging, correction, food_f,
                               previous.temperature_core_C);
                if (previous.temperature_core_C >= p->temperature_voluntary_min_C &&
                    previous.temperature_core_C <= p->temperature_voluntary_max_C)
                {
                    spawn(budget.get(), &s);
                }
            }
        }
        std::vector<double> row;
        if (with_fluxes)
        {
            if (budget)
            {
                set_standard_mass(animal.get(), masses(budget.get(), &s).total_g);
                const DebStep rates = rates_at(budget.get(), &s, foraging, food_f, c.temperature_core_C);
                use_energy_budget_rates(p, budget.get(), &rates,
                                        &inputs);
            }
            else
            {
                const double mass = row_or_default(c.standard_mass_g, p->standard_mass_g);
                if (mass * kilograms_per_gram != animal->standard_mass_kg)
                    set_standard_mass(animal.get(), mass);
            }
            const double hydration = row_or_default(c.hydration, p->hydration_initial);
            const double contact =
                std::isnan(c.soil_contact_start_s) ? contact_equilibrium : c.time_s - c.soil_contact_start_s;
            if (drinking)
            {
                inputs.drinking = animal->options.drinking == Drinking::rate &&
                                  drinking_thirsty(p, false, hydration, c.temperature_core_C);
            }
            const Fluxes f = fluxes(animal.get(), &inputs, &c, contact, c.temperature_core_C,
                                    hydration * animal->standard_mass_kg, &animal->default_posture);
            const DebOutput deb{budget.get(), &s, &step, seconds, foraging};
            NodeColumns nodes = {};
            add_node_columns(p, &nodes);
            row =
                flux_row(c.time_s, animal->standard_mass_kg / kilograms_per_gram, &f, &c, nullptr, missing_value,
                         missing_value, nullptr, budget ? &deb : nullptr, nullptr, drinking ? &drank : nullptr, &nodes);
        }
        else
        {
            budget_columns(&c, [&](const char *, double value) { row.push_back(value); });
        }
        out->rows.push_back(row);
        if (budget && (s.starved || died_of_ageing(budget.get(), &s)))
        {
            stopped = true;
            out->stopped_early = true;
            out->stop_time_s = c.time_s;
            out->stop_reason = s.starved ? "starvation" : "ageing";
            break;
        }
    }
    out->info = {{"mode", "given"}};
    if (budget)
    {
        out->info.push_back({"stopped_early", stopped ? "true" : "false"});
        out->info.push_back({"stop_time_s", stopped ? format_number(out->stop_time_s) : "NA"});
        out->info.push_back({"stop_reason", stopped ? out->stop_reason : "none"});
        out->info.push_back({"deb_E_0", format_number(budget->egg_reserve_J)});
        out->info.push_back({"deb_eggs", format_number(s.eggs)});
        out->info.push_back({"deb_clutches", format_number(s.clutches)});
        if (continuous_reproduction(budget.get()))
        {
            out->info.push_back({"deb_reproduction_released_J", format_number(s.reproduction_released_J)});
        }
    }
}

// Mode steady_state: the body temperature of every row (hour) is the steady state of Eq. 7
// at fixed hydration. From a table, each row is a case of its own, with the mass and
// hydration of the row if it gives them; from a microclimate, the animal chooses its place
// every hour as in a transient run (behaviour), from the body temperature of the previous
// hour, and the soil uptake is the equilibrium one. With the DEB model the rows are a time
// series: after the steady state of a row, the energy
// budget advances to the next row at that body temperature, foraging or not (forages()); the metabolism of a row is
// that of the rates of the budget at its time. The DEB columns of a row are the state at its time and what happened
// over the interval that ended there, as in a transient run.
void run_steady_state(const LifeCycle *cycle, RunEnvironment environment, SimulationResult *out)
{
    // the settings and the energy budget are those of every stage and period
    const Parameters &p = cycle->stages[0];
    const PlaceConditions *places = environment.places;
    const EnvironmentTable *table = environment.table;
    std::unique_ptr<EnergyBudget> budget;
    DebState deb_state = {};
    if (p.deb)
    {
        budget.reset(new EnergyBudget(make_energy_budget(&p)));
        deb_state = initial_state(budget.get());
    }
    // the animal of the hour (its stage or period) and its parameters (q)
    LifeAnimals life = make_life_animals(cycle, places, budget.get(), &deb_state);
    Animal *animal = &life.animals[life.current]->animal;
    BodyInputs inputs = {}; // of the run, whichever the animal of the hour (LifeAnimal)
    inputs.budget = budget.get();
    const BehaviourRules *behaviour = life.animals[life.current]->behaviour.get();
    BehaviourMemory memory = {}; // of the run, whichever the animal of the hour (LifeAnimal)
    PlaceRows place_rows = {};   // the rows of the places evaluated last (microhabitats.h)
    const Parameters *q = life.parameters[life.current];
    long animal_changes = 0;
    const std::vector<double> &times = places ? places->times : table->times;
    if (budget)
    {
        for (size_t k = 1; k < times.size(); ++k)
        {
            if (!(times[k] > times[k - 1]))
                throw std::invalid_argument("with the DEB model the rows are a time series: time_s must increase");
        }
    }
    DebStep deb_step = {};
    double deb_seconds = 0.0;
    bool foraging = false;                                  // over the interval that ended at the row
    double food_f = budget ? budget->constant_food_f : 1.0; // and the scaled functional response there
    const DebOutput deb_output{budget.get(), &deb_state, &deb_step, 0.0, false};
    const LifeOutput first_life = life_output(&life, budget.get(), &deb_state);
    // drinking: at steady state the hydration is fixed, so the animal drinks (at a rate, in the
    // outputs and the predictions of behaviour) when that hydration makes it thirsty
    const bool drinking = drinks(cycle);
    const DrinkingOutput drank{missing_value};
    const DrinkingOutput *with_drinking = drinking ? &drank : nullptr;
    auto plan_drinking = [&](double hydration, double temperature_C)
    {
        if (!drinking)
            return;
        const Drinking how = animal->options.drinking;
        inputs.drinking = how == Drinking::rate && drinking_thirsty(q, false, hydration, temperature_C);
    };
    const NodeColumns nodes = node_columns(cycle);
    out->columns =
        flux_column_names(behaviour != nullptr, budget ? &deb_output : nullptr, &first_life, drinking, &nodes);
    Place place = behaviour ? behaviour->default_place : Place{};
    if (!behaviour)
        place.posture = animal->default_posture;
    double temperature_core_C = p.temperature_initial_C;
    double contact_start = times.front();
    double hours_surface = 0.0, hours_retreat = 0.0, hours_water = 0.0, hours_active = 0.0, hours_dry_bed = 0.0;
    bool on_dry_bed = false;
    long place_changes = 0;
    std::string stop_reason = "none"; // starvation, ageing, or a dry pond
    double stop_time = 0.0;
    const double equilibrium = std::numeric_limits<double>::infinity();
    for (size_t k = 0; k < times.size(); ++k)
    {
        const double t = times[k];
        const double next = k + 1 < times.size() ? times[k + 1] : t + (k > 0 ? t - times[k - 1] : 3600.0);
        try
        {
            // the animal of the hour: its stage (set by the energy budget) or its period
            if (life.changes && select_animal(&life, k, budget.get(), &deb_state))
            {
                const Animal *previous_animal = animal;
                animal = &life.animals[life.current]->animal;
                behaviour = life.animals[life.current]->behaviour.get();
                // the posture of the new animal, as in the transient run
                place.posture =
                    behaviour ? posture_like(animal, &place.posture, previous_animal) : animal->default_posture;
                q = life.parameters[life.current];
                if (budget)
                    set_standard_mass(animal, body_standard_mass_g(q, budget.get(), &deb_state));
                ++animal_changes;
            }
            // with the DEB stomach, whether the animal is satiated (it does not forage)
            bool satiated = false;
            if (budget)
            {
                if (p.deb_gut)
                {
                    const double volume = deb_state.length_cm * deb_state.length_cm * deb_state.length_cm;
                    satiated = deb_state.stomach_J >= p.deb_stomach_satiation * p.deb_E_sm * volume;
                }
                // at the body temperature of the last hour (kappa(T), romoli)
                inputs.carried = carried_by_mother(budget.get(), &deb_state);
                const DebStep rates = rates_at(budget.get(), &deb_state, foraging, food_f, temperature_core_C);
                use_energy_budget_rates(&p, budget.get(), &rates,
                                        &inputs);
            }
            Conditions c = {};
            double hydration = p.hydration_initial, contact = equilibrium;
            double standard_mass_g = budget ? animal->standard_mass_kg / kilograms_per_gram : q->standard_mass_g;
            if (behaviour)
            {
                if (temperature_core_C <= -998.0)
                {
                    temperature_core_C =
                        conditions_at(places, &place_rows, &place.microhabitat, position(&place), t).temperature_air_C;
                }
                memory.satiated = satiated;
                plan_drinking(hydration, temperature_core_C);
                Place chosen = egg_stays_put(budget.get(), &deb_state)
                                   ? behaviour->default_place
                                   : choose_place(behaviour, &memory, animal, &inputs, places, &place_rows, k, t, next,
                                                  temperature_core_C, hydration * animal->standard_mass_kg, &place,
                                                  t - contact_start);
                // an animal in the water when the pond is dry: it dies (stop), or waits on the dry
                // bed until the water returns
                const bool dry = !places->climate.water_present(k);
                const Place bed = dry_bed(animal);
                if (chosen.microhabitat.kind == MicrohabitatKind::water && dry)
                {
                    if (animal->options.on_dry_pond == OnDryPond::stop)
                    {
                        stop_reason = "dry pond";
                        stop_time = t;
                        break;
                    }
                    chosen = bed;
                    on_dry_bed = true;
                }
                else if (!dry || !same_place(&chosen, &bed))
                {
                    on_dry_bed = false;
                }
                if (on_dry_bed)
                    hours_dry_bed += (next - t) / 3600.0;
                if (!same_place(&chosen, &place))
                {
                    if (!same_soil(&chosen, &place))
                        contact_start = t;
                    if (k > 0)
                        ++place_changes;
                    place = chosen;
                }
                c = conditions_at(places, &place_rows, &place.microhabitat, position(&place), t);
            }
            else
            {
                c = table->rows[k];
                hydration = row_or_default(c.hydration, p.hydration_initial);
                if (!budget)
                {
                    standard_mass_g = row_or_default(c.standard_mass_g, q->standard_mass_g);
                    if (standard_mass_g * kilograms_per_gram != animal->standard_mass_kg)
                        set_standard_mass(animal, standard_mass_g);
                }
                if (!std::isnan(c.soil_contact_start_s))
                    contact = c.time_s - c.soil_contact_start_s;
                plan_drinking(hydration, temperature_core_C);
            }
            // searched from the steady state of the hour before
            const Fluxes f = steady_state(animal, &inputs, &c, hydration, contact, &place.posture,
                                          temperature_core_C <= -998.0 ? missing_value : temperature_core_C);
            temperature_core_C = f.temperature_core_C;
            const double body_mass_kg = hydration * animal->standard_mass_kg;
            const bool active = behaviour ? is_active(behaviour, animal, &place, temperature_core_C, body_mass_kg)
                                          : temperature_core_C >= q->temperature_voluntary_min_C &&
                                                temperature_core_C <= q->temperature_voluntary_max_C &&
                                                hydration >= q->hydration_voluntary_min;
            const DebOutput deb{budget.get(), &deb_state, &deb_step, deb_seconds, foraging};
            const LifeOutput where_in_life = life_output(&life, budget.get(), &deb_state);
            if (behaviour)
            {
                const double hours = (next - t) / 3600.0;
                *hours_by_kind(place.microhabitat.kind, &hours_surface, &hours_retreat, &hours_water) += hours;
                if (active)
                    hours_active += hours;
                const BehaviourOutput where{&place, places->climate.depths_cm[place.microhabitat.node], active};
                out->rows.push_back(flux_row(t, standard_mass_g, &f, &c, nullptr, missing_value, missing_value, &where,
                                            budget ? &deb : nullptr, &where_in_life, with_drinking, &nodes));
            }
            else
            {
                out->rows.push_back(flux_row(c.time_s, standard_mass_g, &f, &c, nullptr, missing_value, missing_value,
                                            nullptr, budget ? &deb : nullptr, &where_in_life, with_drinking, &nodes));
            }
            if (budget)
            {
                // the interval to the next row at the steady-state body temperature, then the new mass
                const MicrohabitatKind kind =
                    behaviour ? place.microhabitat.kind : microhabitat_kind(q->microhabitat.c_str());
                foraging = forages(q, &animal->options, life_stage_index(budget.get(), &deb_state) >= 1, kind,
                                   temperature_core_C, hydration, satiated);
                // the food of the hour where the animal is: f = deb_f X / (X + K)
                food_f = functional_response(q, food_density(q, &c, kind));
                deb_seconds = next - t;
                update_breeding_season(&budget->reproduction, &deb_state, c.day_of_year, p.latitude_deg,
                                       temperature_core_C, deb_seconds / 3600.0);
                deb_step = advance(budget.get(), &deb_state, f.temperature_correction * deb_seconds / seconds_per_day,
                                   foraging, f.temperature_correction, food_f, temperature_core_C);
                const MicrohabitatKind where =
                    behaviour ? place.microhabitat.kind : microhabitat_kind(q->microhabitat.c_str());
                if (temperature_core_C >= q->temperature_voluntary_min_C &&
                    temperature_core_C <= q->temperature_voluntary_max_C &&
                    has(&animal->options.spawning_places, place_kind(where)))
                {
                    spawn(budget.get(), &deb_state);
                }
                set_standard_mass(animal, body_standard_mass_g(q, budget.get(), &deb_state));
                if (deb_state.starved || died_of_ageing(budget.get(), &deb_state))
                {
                    stop_reason = deb_state.starved ? "starvation" : "ageing";
                    stop_time = next;
                    break;
                }
            }
        }
        catch (const std::exception &error)
        {
            throw std::runtime_error(std::string(error.what()) + " (steady state, at t = " + format_number(t) + " s)");
        }
    }
    const bool stopped = stop_reason != "none";
    out->stopped_early = stopped;
    out->stop_time_s = stop_time;
    out->stop_reason = stop_reason;
    out->info = {{"mode", "steady_state"}};
    if (behaviour)
    {
        out->info.push_back({"hours_surface", format_number(hours_surface)});
        out->info.push_back({"hours_retreat", format_number(hours_retreat)});
        out->info.push_back({"hours_water", format_number(hours_water)});
        out->info.push_back({"hours_active", format_number(hours_active)});
        out->info.push_back({"place_changes", std::to_string(place_changes)});
        out->info.push_back({"predictions", std::to_string(memory.predictions)});
        if (places->climate.has_water())
            out->info.push_back({"hours_dry_bed", format_number(hours_dry_bed)});
    }
    if (budget || stopped)
    {
        out->info.push_back({"stopped_early", stopped ? "true" : "false"});
        out->info.push_back({"stop_time_s", stopped ? format_number(stop_time) : "NA"});
        out->info.push_back({"stop_reason", out->stop_reason});
    }
    if (life.changes)
        out->info.push_back({"animal_changes", std::to_string(animal_changes)});
    if (budget)
    {
        out->info.push_back({"deb_E_0", format_number(budget->egg_reserve_J)});
        out->info.push_back({"deb_eggs", format_number(deb_state.eggs)});
        out->info.push_back({"deb_clutches", format_number(deb_state.clutches)});
        if (continuous_reproduction(budget.get()))
        {
            out->info.push_back({"deb_reproduction_released_J", format_number(deb_state.reproduction_released_J)});
        }
    }
}

} // namespace

SimulationResult run_simulation(const LifeCycle *cycle, const EnvironmentTable *environment)
{
    if (environment == nullptr)
        throw std::invalid_argument("a run needs an environment");
    check_life_cycle(cycle, environment->rows.size());
    // drinking and wet ground: the water available of every row, found once; wet ground (out
    // of water) in the rows with water takes up free water, soil water potential 0
    EnvironmentTable with_drinking = {};
    const bool wet = resolve_options(&cycle->stages[0]).wet_ground == WetGround::water_available;
    if (drinks(cycle) || wet)
    {
        with_drinking = *environment;
        const std::vector<double> available = table_drinking_water(&cycle->stages[0], environment);
        for (size_t i = 0; i < with_drinking.rows.size(); ++i)
        {
            Conditions &row = with_drinking.rows[i];
            row.drinking_water_available = available[i];
            if (wet && available[i] > 0.0 && std::isnan(row.temperature_water_C))
                row.soil_water_potential_J_kg = 0.0;
        }
        environment = &with_drinking;
    }
    SimulationResult result = {};
    const std::string &mode = cycle->stages[0].mode;
    RunEnvironment from_table = {};
    from_table.table = environment;
    if (mode == "transient")
    {
        run_transient(cycle, from_table, &result);
    }
    else if (mode == "steady_state")
    {
        run_steady_state(cycle, from_table, &result);
    }
    else if (mode == "given")
    {
        if (changes(cycle))
            throw std::invalid_argument("mode given runs one animal: no stages or periods");
        run_given(&cycle->stages[0], environment, &result);
    }
    else
    {
        throw std::invalid_argument("mode must be transient, steady_state or given: " + mode);
    }
    return result;
}

SimulationResult run_simulation(const LifeCycle *cycle, const Microclimate *microclimate)
{
    const Parameters &parameters = cycle->stages[0];
    if (parameters.mode != "transient" && parameters.mode != "steady_state")
    {
        throw std::invalid_argument("a run from a microclimate must be in mode transient or steady_state");
    }
    check_life_cycle(cycle, microclimate->hours());
    SimulationResult result = {};
    const ModelOptions options = resolve_options(&parameters);
    const PondWater water{options.water_profile, options.water_properties};
    PlaceConditions places = make_place_conditions(microclimate, &water);
    // drinking and wet ground: the water available at the surface of every hour, found once
    places.wet_ground = options.wet_ground;
    if (drinks(cycle) || options.wet_ground == WetGround::water_available)
    {
        places.drinking_surface = surface_drinking_water(&parameters, microclimate);
    }
    RunEnvironment from_places = {};
    from_places.places = &places;
    if (parameters.mode == "steady_state")
    {
        run_steady_state(cycle, from_places, &result);
    }
    else
    {
        run_transient(cycle, from_places, &result);
    }
    return result;
}

SimulationResult run_simulation(const Parameters *parameters, const EnvironmentTable *environment)
{
    const LifeCycle cycle = single_animal(parameters);
    return run_simulation(&cycle, environment);
}

SimulationResult run_simulation(const Parameters *parameters, const Microclimate *microclimate)
{
    const LifeCycle cycle = single_animal(parameters);
    return run_simulation(&cycle, microclimate);
}

SimulationResult body_geometry(const Parameters *p, const std::vector<double> *standard_masses_g)
{
    SimulationResult out = {};
    out.columns = {
        "standard_mass_g",         "area_total_cm2",       "area_contact_cm2",       "area_exposed_cm2",
        "area_core_cm2",           "convection_length_cm", "silhouette_zenith0_cm2", "silhouette_normal_cm2",
        "silhouette_parallel_cm2", "volume_cm3",           "core_to_skin_W_K",       "substrate_to_core_W_K"};
    const ModelOptions o = resolve_options(p);
    const double cm2 = 1.0 / square_metres_per_square_centimetre;
    for (double mass : *standard_masses_g)
    {
        const BodyGeometry g = compute_body_geometry(p, &o, mass);
        out.rows.push_back({mass, g.total_area * cm2, g.contact_area * cm2, g.exposed_area * cm2, g.core_area * cm2,
                            g.characteristic_length / metres_per_centimetre, silhouette_area(p, &o, &g, 0.0) * cm2,
                            g.silhouette_normal * cm2, g.silhouette_parallel * cm2, g.volume * 1e6,
                            g.core_to_skin_conductance,
                            substrate_to_core_conductance(p, &o, &g, p->substrate_conductivity_W_m_K)});
    }
    out.info = {{"calculation", "body_geometry"}};
    return out;
}

SimulationResult core_from_skin(const Parameters *p, const EnvironmentTable *environment)
{
    SimulationResult out = {};
    out.columns = {"time_s", "standard_mass_g", "temperature_skin_C", "temperature_substrate_C", "temperature_core_C"};
    for (size_t i = 0; i < environment->rows.size(); ++i)
    {
        const Conditions &c = environment->rows[i];
        if (std::isnan(c.temperature_skin_C))
            throw std::invalid_argument("core_from_skin needs temperature_skin_C in every row");
        const double mass = row_or_default(c.standard_mass_g, p->standard_mass_g);
        const double hydration = row_or_default(c.hydration, p->hydration_initial);
        const Animal animal = make_animal(p, mass);
        out.rows.push_back({c.time_s, mass, c.temperature_skin_C, c.temperature_substrate_C,
                            core_from_skin(&animal, &c, c.temperature_skin_C, hydration, &animal.default_posture)});
    }
    out.info = {{"calculation", "core_from_skin"}};
    return out;
}

} // namespace ectophys
