// The model's choices of formulation, resolved once from the text parameters.
// To add a formulation: add a value to its list here (its name is the parameter's text) and
// handle it in the dispatch function of its module.

#ifndef ECTOPHYS_PARAMETERS_OPTIONS_H
#define ECTOPHYS_PARAMETERS_OPTIONS_H

#include "../base/types.h"

#include <math.h>

#include "../animal/body_states.h"
#include "parameters.h"

// Each option family is a list X(type, name) that makes both its enum (type_name, ...,
// type_count) and its names, so they stay in step.
#define OPTION_VALUE(type, name) type##_##name,
#define OPTION_NAME(type, name) #name,
// the index of `text` in names, or fails listing them (`also`: names the caller accepts first, as "auto, ")
static u32 option_of_text(const char *parameter, const char *text, const char *const *names, u64 count,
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

// Values of an enum, each once, in the order given.
const u64 max_option_values = 16;
struct OptionList
{
    u32 values[max_option_values];
    u64 count;
};
// the indices of the given texts in names, each once; fails on an unknown name or one given twice
static OptionList options_of_texts(const char *parameter, const TextArray *given, const char *const *names, u64 count);

// the energy budget's options (deb/energy_budget.h, deb/reproduction.h)
#define DEB_MODEL_VALUES(X) X(DebModel, none) X(DebModel, std) X(DebModel, romoli) // the setting deb
enum DebModel : u32
{
    DEB_MODEL_VALUES(OPTION_VALUE) DebModel_count
};
const char *const deb_model_names[] = {DEB_MODEL_VALUES(OPTION_NAME)};
#define FEEDING_VALUES(X) X(Feeding, direct) X(Feeding, stomach) X(Feeding, stomach_nichemapr) // feeding
enum Feeding : u32
{
    FEEDING_VALUES(OPTION_VALUE) Feeding_count
};
const char *const feeding_names[] = {FEEDING_VALUES(OPTION_NAME)};
#define AGEING_DEATH_VALUES(X) X(AgeingDeath, none) X(AgeingDeath, median) // deb_ageing_death
enum AgeingDeath : u32
{
    AGEING_DEATH_VALUES(OPTION_VALUE) AgeingDeath_count
};
const char *const ageing_death_names[] = {AGEING_DEATH_VALUES(OPTION_NAME)};
#define TEMPERATURE_CORRECTION_VALUES(X) X(TemperatureCorrection, tempcorr) X(TemperatureCorrection, tempcorr_old)
enum TemperatureCorrection : u32 // deb_c_T
{
    TEMPERATURE_CORRECTION_VALUES(OPTION_VALUE) TemperatureCorrection_count
};
const char *const temperature_correction_names[] = {TEMPERATURE_CORRECTION_VALUES(OPTION_NAME)};
#define DEB_START_VALUES(X) X(DebStart, egg) X(DebStart, birth) X(DebStart, puberty) X(DebStart, given) // deb_start
enum DebStart : u32
{
    DEB_START_VALUES(OPTION_VALUE) DebStart_count
};
const char *const deb_start_names[] = {DEB_START_VALUES(OPTION_NAME)};
// clang-format would wrap the list
// clang-format off
#define CUE_KIND_VALUES(X)                                                                                             \
    X(CueKind, always) X(CueKind, never) X(CueKind, day)                                                               \
    X(CueKind, summer_solstice) X(CueKind, autumn_equinox) X(CueKind, winter_solstice) X(CueKind, spring_equinox)      \
    X(CueKind, warm) X(CueKind, cool) X(CueKind, buffer_empty)
// clang-format on
enum CueKind : u32
{
    CUE_KIND_VALUES(OPTION_VALUE) CueKind_count
};
const char *const cue_kind_names[] = {CUE_KIND_VALUES(OPTION_NAME)};
#define BATCH_RULE_VALUES(X) X(BatchRule, none) X(BatchRule, pecquerie) // deb_batch
enum BatchRule : u32
{
    BATCH_RULE_VALUES(OPTION_VALUE) BatchRule_count
};
const char *const batch_rule_names[] = {BATCH_RULE_VALUES(OPTION_NAME)};
#define BATCH_SIZE_VALUES(X) X(BatchSize, clutch) X(BatchSize, structure) // deb_batch_size
enum BatchSize : u32
{
    BATCH_SIZE_VALUES(OPTION_VALUE) BatchSize_count
};
const char *const batch_size_names[] = {BATCH_SIZE_VALUES(OPTION_NAME)};
#define REPRODUCTION_MODE_VALUES(X) X(ReproductionMode, oviparous) X(ReproductionMode, viviparous)
enum ReproductionMode : u32 // deb_reproduction_mode
{
    REPRODUCTION_MODE_VALUES(OPTION_VALUE) ReproductionMode_count
};
const char *const reproduction_mode_names[] = {REPRODUCTION_MODE_VALUES(OPTION_NAME)};
#define LAMBDA_CHANGE_VALUES(X) X(LambdaChange, none) X(LambdaChange, pregnancy) // deb_lambda_change
enum LambdaChange : u32
{
    LAMBDA_CHANGE_VALUES(OPTION_VALUE) LambdaChange_count
};
const char *const lambda_change_names[] = {LAMBDA_CHANGE_VALUES(OPTION_NAME)};
#define DEB_REPRODUCTION_VALUES(X) X(DebReproduction, clutches) X(DebReproduction, continuous) // deb_reproduction
enum DebReproduction : u32
{
    DEB_REPRODUCTION_VALUES(OPTION_VALUE) DebReproduction_count
};
const char *const deb_reproduction_names[] = {DEB_REPRODUCTION_VALUES(OPTION_NAME)};

// The usual place as microhabitat names it: its kind, and a retreat's ground and depth (cm); the
// microclimate's soil node of that depth is found with the habitat (place_microhabitat).
struct NamedPlace
{
    MicrohabitatKind kind;
    bool shaded_ground;
    f64 depth_cm;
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
    RunMode mode;
    OnLethalDehydration on_lethal_dehydration;
    NamedPlace microhabitat;
    BodyStates body_states;
    // the energy budget's
    DebModel deb; // DebModel_none: no energy budget
    Feeding feeding;
    DebStart deb_start;
    AgeingDeath ageing_death;
    TemperatureCorrection temperature_correction;
    BatchRule batch;
    BatchSize batch_size;
    LambdaChange lambda_change;
    ReproductionMode reproduction_mode;
    DebReproduction deb_reproduction;
    CueKind breeding_start, breeding_end;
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

// Whether the orientation to the sun changes the silhouette.
static bool orientation_matters(const ModelOptions *opts)
{
    return opts->shape != Shape_allometric || opts->silhouette != Silhouette_zenith;
}

#endif
