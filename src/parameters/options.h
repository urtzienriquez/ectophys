// The model's choices of formulation, resolved once from the text parameters.
// To add a formulation: add a value to its list here (its name is the parameter's text) and
// handle it in the dispatch function of its module.

#ifndef ECTOPHYS_PARAMETERS_OPTIONS_H
#define ECTOPHYS_PARAMETERS_OPTIONS_H

#include "../base/types.h"

#include <math.h>

#include "parameters.h"

// Each option family is a list X(type, name) that makes both its enum (type_name, ...,
// type_count) and its names, so they stay in step.
#define OPTION_VALUE(type, name) type##_##name,
#define OPTION_NAME(type, name) #name,
// the index of `text` in names, or fails listing them (`also`: names the caller accepts first, as "auto, ")
static u32 choose_option(const char *parameter, const char *text, const char *const *names, u64 count,
                         const char *also);

#define SHAPE_VALUES(X) X(Shape, allometric) X(Shape, cylinder) X(Shape, ellipsoid)
enum Shape : u32
{
    SHAPE_VALUES(OPTION_VALUE) Shape_count
};
const char *const shape_names[] = {SHAPE_VALUES(OPTION_NAME)};
#define SHAPE_SOLID_VALUES(X) X(ShapeSolid, sphere) X(ShapeSolid, cylinder)
enum ShapeSolid : u32
{
    SHAPE_SOLID_VALUES(OPTION_VALUE) ShapeSolid_count
}; // the allometric body in internal conduction and free convection
const char *const shape_solid_names[] = {SHAPE_SOLID_VALUES(OPTION_NAME)};
#define CONDUCTION_VALUES(X) X(Conduction, tracy_hemisphere) X(Conduction, uniform_heat_generation)
enum Conduction : u32
{
    CONDUCTION_VALUES(OPTION_VALUE) Conduction_count
};
const char *const conduction_names[] = {CONDUCTION_VALUES(OPTION_NAME)};
#define CONVECTION_VALUES(X) X(Convection, tracy_frog) X(Convection, mixed)
enum Convection : u32
{
    CONVECTION_VALUES(OPTION_VALUE) Convection_count
};
const char *const convection_names[] = {CONVECTION_VALUES(OPTION_NAME)};
#define THERMAL_LAYERS_VALUES(X) X(ThermalLayers, core) X(ThermalLayers, core_shell)
enum ThermalLayers : u32
{
    THERMAL_LAYERS_VALUES(OPTION_VALUE) ThermalLayers_count
}; // the nodes of the body (thermal_layers)
const char *const thermal_layers_names[] = {THERMAL_LAYERS_VALUES(OPTION_NAME)};
#define APPENDAGES_VALUES(X) X(Appendages, none) X(Appendages, limbs)
enum Appendages : u32
{
    APPENDAGES_VALUES(OPTION_VALUE) Appendages_count
}; // appendages as a node of their own
const char *const appendages_names[] = {APPENDAGES_VALUES(OPTION_NAME)};
#define SKIN_REGIONS_VALUES(X) X(SkinRegions, one) X(SkinRegions, by_medium)
enum SkinRegions : u32
{
    SKIN_REGIONS_VALUES(OPTION_VALUE) SkinRegions_count
}; // the skin as one surface or by medium (air, water)
const char *const skin_regions_names[] = {SKIN_REGIONS_VALUES(OPTION_NAME)};
#define TURBULENCE_VALUES(X) X(Turbulence, none) X(Turbulence, kowalski_mitchell)
enum Turbulence : u32
{
    TURBULENCE_VALUES(OPTION_VALUE) Turbulence_count
}; // natural turbulence in forced convection
const char *const turbulence_names[] = {TURBULENCE_VALUES(OPTION_NAME)};
#define SKY_RADIATION_VALUES(X) X(SkyRadiation, brunt) X(SkyRadiation, brutsaert)
enum SkyRadiation : u32
{
    SKY_RADIATION_VALUES(OPTION_VALUE) SkyRadiation_count
}; // the clear sky where none is given
const char *const sky_radiation_names[] = {SKY_RADIATION_VALUES(OPTION_NAME)};
#define ORIENTATION_VALUES(X) X(Orientation, average) X(Orientation, normal_to_sun) X(Orientation, parallel_to_sun)
enum Orientation : u32
{
    ORIENTATION_VALUES(OPTION_VALUE) Orientation_count
};
const char *const orientation_names[] = {ORIENTATION_VALUES(OPTION_NAME)};
#define SILHOUETTE_VALUES(X) X(Silhouette, zenith) X(Silhouette, normal_parallel) X(Silhouette, allometric)
enum Silhouette : u32
{
    SILHOUETTE_VALUES(OPTION_VALUE) Silhouette_count
};
const char *const silhouette_names[] = {SILHOUETTE_VALUES(OPTION_NAME)};
#define SKIN_HUMIDITY_VALUES(X) X(SkinHumidity, saturated) X(SkinHumidity, water_potential)
enum SkinHumidity : u32
{
    SKIN_HUMIDITY_VALUES(OPTION_VALUE) SkinHumidity_count
};
const char *const skin_humidity_names[] = {SKIN_HUMIDITY_VALUES(OPTION_NAME)};
#define SKIN_BELOW_ZERO_VALUES(X) X(SkinBelowZero, skin_temperature) X(SkinBelowZero, at_zero_C)
enum SkinBelowZero : u32
{
    SKIN_BELOW_ZERO_VALUES(OPTION_VALUE) SkinBelowZero_count
};
const char *const skin_below_zero_names[] = {SKIN_BELOW_ZERO_VALUES(OPTION_NAME)};
#define WATER_POTENTIAL_VALUES(X) X(WaterPotential, polynomial) X(WaterPotential, specific_hydration)
enum WaterPotential : u32
{
    WATER_POTENTIAL_VALUES(OPTION_VALUE) WaterPotential_count
};
const char *const water_potential_names[] = {WATER_POTENTIAL_VALUES(OPTION_NAME)};
#define SOIL_HYDRAULICS_VALUES(X) X(SoilHydraulics, campbell) X(SoilHydraulics, skin_limited)
enum SoilHydraulics : u32
{
    SOIL_HYDRAULICS_VALUES(OPTION_VALUE) SoilHydraulics_count
};
const char *const soil_hydraulics_names[] = {SOIL_HYDRAULICS_VALUES(OPTION_NAME)};
#define UPTAKE_RADIUS_VALUES(X) X(UptakeRadius, disk) X(UptakeRadius, printed)
enum UptakeRadius : u32
{
    UPTAKE_RADIUS_VALUES(OPTION_VALUE) UptakeRadius_count
};
const char *const uptake_radius_names[] = {UPTAKE_RADIUS_VALUES(OPTION_NAME)};
#define REGULATION_PRIORITY_VALUES(X) X(RegulationPriority, hydration) X(RegulationPriority, temperature)
enum RegulationPriority : u32
{
    REGULATION_PRIORITY_VALUES(OPTION_VALUE) RegulationPriority_count
};
const char *const regulation_priority_names[] = {REGULATION_PRIORITY_VALUES(OPTION_NAME)};
#define RETREAT_GROUND_VALUES(X) X(RetreatGround, open) X(RetreatGround, shaded)
enum RetreatGround : u32
{
    RETREAT_GROUND_VALUES(OPTION_VALUE) RetreatGround_count
};
const char *const retreat_ground_names[] = {RETREAT_GROUND_VALUES(OPTION_NAME)};
#define METABOLISM_VALUES(X) X(Metabolism, allometric) X(Metabolism, deb) X(Metabolism, none)
enum Metabolism : u32
{
    METABOLISM_VALUES(OPTION_VALUE) Metabolism_count
};
const char *const metabolism_names[] = {METABOLISM_VALUES(OPTION_NAME)};
#define BEHAVIOUR_ACTIVE_VALUES(X) X(BehaviourActive, target_range) X(BehaviourActive, thresholds)
enum BehaviourActive : u32
{
    BEHAVIOUR_ACTIVE_VALUES(OPTION_VALUE) BehaviourActive_count
};
const char *const behaviour_active_names[] = {BEHAVIOUR_ACTIVE_VALUES(OPTION_NAME)};
#define BEHAVIOUR_SHELTER_VALUES(X)                                                                                    \
    X(BehaviourShelter, first_in_range) X(BehaviourShelter, wettest) X(BehaviourShelter, thresholds)
enum BehaviourShelter : u32
{
    BEHAVIOUR_SHELTER_VALUES(OPTION_VALUE) BehaviourShelter_count
};
const char *const behaviour_shelter_names[] = {BEHAVIOUR_SHELTER_VALUES(OPTION_NAME)};
#define REFUGE_VALUES(X) X(Refuge, soil) X(Refuge, water)
enum Refuge : u32
{
    REFUGE_VALUES(OPTION_VALUE) Refuge_count
};
const char *const refuge_names[] = {REFUGE_VALUES(OPTION_NAME)};
#define ACTIVE_PERIOD_VALUES(X) X(ActivePeriod, day) X(ActivePeriod, twilight) X(ActivePeriod, night)
enum ActivePeriod : u32
{
    ACTIVE_PERIOD_VALUES(OPTION_VALUE) ActivePeriod_count
};
const char *const active_period_names[] = {ACTIVE_PERIOD_VALUES(OPTION_NAME)};
// the kinds of place: the surface, a retreat in the soil, the water (environment/microhabitats.h);
// the values of foraging_places and spawning_places
#define MICROHABITAT_KIND_VALUES(X) X(MicrohabitatKind, surface) X(MicrohabitatKind, retreat) X(MicrohabitatKind, water)
enum MicrohabitatKind : u32
{
    MICROHABITAT_KIND_VALUES(OPTION_VALUE) MicrohabitatKind_count
};
const char *const microhabitat_kind_names[] = {MICROHABITAT_KIND_VALUES(OPTION_NAME)};
#define ACTIVE_PLACE_VALUES(X) X(ActivePlace, surface) X(ActivePlace, water)
enum ActivePlace : u32
{
    ACTIVE_PLACE_VALUES(OPTION_VALUE) ActivePlace_count
};
const char *const active_place_names[] = {ACTIVE_PLACE_VALUES(OPTION_NAME)};
#define WATER_LIGHT_VALUES(X) X(WaterLight, none) X(WaterLight, attenuated)
enum WaterLight : u32
{
    WATER_LIGHT_VALUES(OPTION_VALUE) WaterLight_count
}; // the sunlight on the submerged body
const char *const water_light_names[] = {WATER_LIGHT_VALUES(OPTION_NAME)};
#define WATER_PROPERTIES_VALUES(X) X(WaterProperties, polynomials) X(WaterProperties, reference)
enum WaterProperties : u32
{
    WATER_PROPERTIES_VALUES(OPTION_VALUE) WaterProperties_count
}; // of liquid water, in h_w
const char *const water_properties_names[] = {WATER_PROPERTIES_VALUES(OPTION_NAME)};
#define ON_DRY_POND_VALUES(X) X(OnDryPond, stop) X(OnDryPond, surface)
enum OnDryPond : u32
{
    ON_DRY_POND_VALUES(OPTION_VALUE) OnDryPond_count
};
const char *const on_dry_pond_names[] = {ON_DRY_POND_VALUES(OPTION_NAME)};
#define DRINKING_VALUES(X) X(Drinking, none) X(Drinking, rate) X(Drinking, refill)
enum Drinking : u32
{
    DRINKING_VALUES(OPTION_VALUE) Drinking_count
};
const char *const drinking_names[] = {DRINKING_VALUES(OPTION_NAME)};
// the setting solver: the integrator's method (numerics/ode_solver.h), hence not named Solver
#define INTEGRATION_METHOD_VALUES(X)                                                                                   \
    X(IntegrationMethod, dormand_prince) X(IntegrationMethod, rosenbrock) X(IntegrationMethod, automatic)
enum IntegrationMethod : u32
{
    INTEGRATION_METHOD_VALUES(OPTION_VALUE) IntegrationMethod_count
};
const char *const integration_method_names[] = {INTEGRATION_METHOD_VALUES(OPTION_NAME)};
// read before the animal is made (run/simulation.cpp)
#define RUN_MODE_VALUES(X) X(RunMode, transient) X(RunMode, steady_state) X(RunMode, given) // mode
enum RunMode : u32
{
    RUN_MODE_VALUES(OPTION_VALUE) RunMode_count
};
const char *const run_mode_names[] = {RUN_MODE_VALUES(OPTION_NAME)};
#define ON_LETHAL_DEHYDRATION_VALUES(X) X(OnLethalDehydration, stop) X(OnLethalDehydration, rehydrate)
enum OnLethalDehydration : u32 // on_lethal_dehydration
{
    ON_LETHAL_DEHYDRATION_VALUES(OPTION_VALUE) OnLethalDehydration_count
};
const char *const on_lethal_dehydration_names[] = {ON_LETHAL_DEHYDRATION_VALUES(OPTION_NAME)};
#define WET_GROUND_VALUES(X) X(WetGround, none) X(WetGround, water_available)
enum WetGround : u32
{
    WET_GROUND_VALUES(OPTION_VALUE) WetGround_count
}; // the ground at the surface where there is water
const char *const wet_ground_names[] = {WET_GROUND_VALUES(OPTION_NAME)};
#define DRINKING_WATER_VALUES(X)                                                                                       \
    X(DrinkingWater, always)                                                                                           \
    X(DrinkingWater, rain) X(DrinkingWater, dew) X(DrinkingWater, hours) X(DrinkingWater, given)
enum DrinkingWater : u32
{
    DRINKING_WATER_VALUES(OPTION_VALUE) DrinkingWater_count
}; // drinking_water
const char *const drinking_water_names[] = {DRINKING_WATER_VALUES(OPTION_NAME)};

// A body state (parameter body_states), e.g. "water_conserving exposed=0.764 when=dry".
// Geometry factors on the usual body (animal/geometry.cpp):
//   exposed     A_s' = exposed A_s; not given: A_s' = A - A_v'
//   contact     A_v' = contact A_v
//   silhouette  silhouettes x silhouette; not given: x (A_s' + A_v') over the usual body's
// solar_absorptivity, skin_resistance_s_m, skin_wet_fraction replace the parameter (NaN: not given).
// when: hot, cold and/or dry joined by +, the needs for which behaviour tries it; not given: never.
const u64 max_name_size = 64; // names of body states and periods: 63 characters
struct BodyState
{
    char name[max_name_size];
    f64 exposed;
    f64 contact;
    f64 silhouette;
    f64 solar_absorptivity;
    f64 skin_resistance_s_m;
    f64 skin_wet_fraction;
    bool when_hot, when_cold, when_dry;
};
static bool body_state_unchanged(const BodyState *state);

// a body state that changes nothing
static BodyState default_body_state()
{
    BodyState state = {};
    state.exposed = NAN;
    state.contact = 1.0;
    state.silhouette = NAN;
    state.solar_absorptivity = NAN;
    state.skin_resistance_s_m = NAN;
    state.skin_wet_fraction = NAN;
    return state;
}

// Values of an enum, each once, in the order given.
const u64 max_option_values = 16;
struct OptionList
{
    u32 values[max_option_values];
    u64 count;
};

struct ModelOptions
{
    Shape shape;
    ShapeSolid shape_solid;
    Conduction conduction;
    Convection convection;
    ThermalLayers thermal_layers;
    Appendages appendages;
    SkinRegions skin_regions;
    Turbulence turbulence;
    SkyRadiation sky_radiation;
    Orientation orientation;
    Silhouette silhouette;
    SkinHumidity skin_humidity;
    SkinBelowZero skin_below_zero;
    WaterPotential water_potential;
    SoilHydraulics soil_hydraulics;
    UptakeRadius uptake_radius;
    RegulationPriority regulation_priority;
    OptionList retreat_ground; // RetreatGround, in the order tried at each depth
    Metabolism metabolism;
    BehaviourActive behaviour_active;
    BehaviourShelter behaviour_shelter;
    OptionList refuges;         // Refuge, in the order the animal tries them
    OptionList active_periods;  // ActivePeriod
    OptionList foraging_places; // MicrohabitatKind
    OptionList spawning_places; // MicrohabitatKind
    OptionList active_places;   // ActivePlace, in the order tried
    WaterLight water_light;
    WaterProperties water_properties;
    OnDryPond on_dry_pond;
    Drinking drinking;
    WetGround wet_ground;
    IntegrationMethod solver;  // the setting solver, of transient runs
    OptionList drinking_water; // DrinkingWater; water is available when any holds
    // [0] "usual", those of body_states, and "pressed" (contact x 1.2, NicheMapR) unless defined
    BodyState body_states[16];
    u64 body_state_count;
    u64 body_state;
    u64 pressed_body_state;
};

static bool has_option(const OptionList *list, u32 value)
{
    for (u64 i = 0; i < list->count; ++i)
    {
        if (list->values[i] == value)
        {
            return true;
        }
    }
    return false;
}

// Fails on an unknown value or choices that do not go together.
static ModelOptions resolve_options(const Parameters *pars);

// Fails naming the field that is wrong.
static BodyState parse_body_state(const char *text);

// Whether the orientation to the sun changes the silhouette.
static bool orientation_matters(const ModelOptions *opts)
{
    return opts->shape != Shape_allometric || opts->silhouette != Silhouette_zenith;
}

#endif
