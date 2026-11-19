// The values a parameter may take, the words parameter_list.h is written in: a number's range
// (NumberRange: ANY, POSITIVE, ...) and a keyword's words (its family: an enum and its names, Shape,
// Refuge, ...). A value of type keyword holds its enum from the moment it is read (to_keyword,
// parameters.cpp), one of type keywords a KeywordArray (base/types.h); a number is checked against
// its range where it is read (to_number). The column allowed of the parameter table shows both.
// A new keyword: a value in its family's list here, and its case where the family is used.

#ifndef ECTOPHYS_PARAMETERS_ALLOWED_H
#define ECTOPHYS_PARAMETERS_ALLOWED_H

// ---- a number's range ----

// The values a number may take: from lowest to highest, each end in them or not; an infinite end
// in them lets the number be infinite (inf).
struct NumberRange
{
    f64 lowest, highest;
    bool lowest_in, highest_in;
};
// the ranges of parameter_list.h: {lowest, highest, lowest_in, highest_in}
#define ANY {-INFINITY, INFINITY, false, false}    // any finite number
#define POSITIVE {0.0, INFINITY, false, false}     // (0, inf)
#define AT_LEAST_ZERO {0.0, INFINITY, true, false} // [0, inf)
#define FRACTION {0.0, 1.0, true, true}            // [0, 1]
#define UNLIMITED {0.0, INFINITY, true, true}      // [0, inf]: inf allowed
#define RANGE(lowest, highest, lowest_in, highest_in) {lowest, highest, lowest_in, highest_in}

// ---- a keyword's words ----

// A family is a list X(Type, name) that makes both its enum (Type_name, ..., Type_count) and its
// names (Type_names), so that they stay in step.
#define KEYWORD_VALUE(Type, name) Type##_##name,
#define KEYWORD_NAME(Type, name) #name,
#define KEYWORD_FAMILY(Type, VALUES)                                                                                   \
    enum Type : u32                                                                                                    \
    {                                                                                                                  \
        VALUES(KEYWORD_VALUE) Type##_count                                                                             \
    };                                                                                                                 \
    const char *const Type##_names[] = {VALUES(KEYWORD_NAME)};

// whether a list of keywords (a value of type keywords) holds the keyword
static bool has_keyword(const KeywordArray *list, u32 keyword)
{
    for (u64 i = 0; i < list->count; ++i)
    {
        if (list->keywords[i] == keyword)
        {
            return true;
        }
    }
    return false;
}

#define SHAPE_VALUES(X) X(Shape, allometric) X(Shape, cylinder) X(Shape, ellipsoid)
KEYWORD_FAMILY(Shape, SHAPE_VALUES)
// the allometric body in internal conduction and free convection
#define SHAPE_SOLID_VALUES(X) X(ShapeSolid, sphere) X(ShapeSolid, cylinder)
KEYWORD_FAMILY(ShapeSolid, SHAPE_SOLID_VALUES)
#define CONDUCTION_VALUES(X) X(Conduction, tracy_hemisphere) X(Conduction, uniform_heat_generation)
KEYWORD_FAMILY(Conduction, CONDUCTION_VALUES)
#define CONVECTION_VALUES(X) X(Convection, tracy_frog) X(Convection, mixed)
KEYWORD_FAMILY(Convection, CONVECTION_VALUES)
// the nodes of the body (thermal_layers)
#define THERMAL_LAYERS_VALUES(X) X(ThermalLayers, core) X(ThermalLayers, core_shell)
KEYWORD_FAMILY(ThermalLayers, THERMAL_LAYERS_VALUES)
// appendages as a node of their own
#define APPENDAGES_VALUES(X) X(Appendages, none) X(Appendages, limbs)
KEYWORD_FAMILY(Appendages, APPENDAGES_VALUES)
// the skin as one surface or by medium (air, water)
#define SKIN_REGIONS_VALUES(X) X(SkinRegions, one) X(SkinRegions, by_medium)
KEYWORD_FAMILY(SkinRegions, SKIN_REGIONS_VALUES)
// natural turbulence in forced convection
#define TURBULENCE_VALUES(X) X(Turbulence, none) X(Turbulence, kowalski_mitchell)
KEYWORD_FAMILY(Turbulence, TURBULENCE_VALUES)
// the clear sky where none is given
#define SKY_RADIATION_VALUES(X) X(SkyRadiation, brunt) X(SkyRadiation, brutsaert)
KEYWORD_FAMILY(SkyRadiation, SKY_RADIATION_VALUES)
#define ORIENTATION_VALUES(X) X(Orientation, average) X(Orientation, normal_to_sun) X(Orientation, parallel_to_sun)
KEYWORD_FAMILY(Orientation, ORIENTATION_VALUES)
#define SILHOUETTE_VALUES(X) X(Silhouette, zenith) X(Silhouette, normal_parallel) X(Silhouette, allometric)
KEYWORD_FAMILY(Silhouette, SILHOUETTE_VALUES)
#define SKIN_HUMIDITY_VALUES(X) X(SkinHumidity, saturated) X(SkinHumidity, water_potential)
KEYWORD_FAMILY(SkinHumidity, SKIN_HUMIDITY_VALUES)
#define WATER_POTENTIAL_VALUES(X) X(WaterPotential, polynomial) X(WaterPotential, specific_hydration)
KEYWORD_FAMILY(WaterPotential, WATER_POTENTIAL_VALUES)
#define SOIL_HYDRAULICS_VALUES(X) X(SoilHydraulics, campbell) X(SoilHydraulics, skin_limited)
KEYWORD_FAMILY(SoilHydraulics, SOIL_HYDRAULICS_VALUES)
#define UPTAKE_RADIUS_VALUES(X) X(UptakeRadius, disk) X(UptakeRadius, printed)
KEYWORD_FAMILY(UptakeRadius, UPTAKE_RADIUS_VALUES)
#define REGULATION_PRIORITY_VALUES(X) X(RegulationPriority, hydration) X(RegulationPriority, temperature)
KEYWORD_FAMILY(RegulationPriority, REGULATION_PRIORITY_VALUES)
#define RETREAT_GROUND_VALUES(X) X(RetreatGround, open) X(RetreatGround, shaded)
KEYWORD_FAMILY(RetreatGround, RETREAT_GROUND_VALUES)
// auto: deb with the energy budget, else allometric (resolved by make_animal)
#define METABOLISM_VALUES(X) X(Metabolism, auto) X(Metabolism, allometric) X(Metabolism, deb) X(Metabolism, none)
KEYWORD_FAMILY(Metabolism, METABOLISM_VALUES)
#define BEHAVIOUR_ACTIVE_VALUES(X) X(BehaviourActive, target_range) X(BehaviourActive, thresholds)
KEYWORD_FAMILY(BehaviourActive, BEHAVIOUR_ACTIVE_VALUES)
#define BEHAVIOUR_SHELTER_VALUES(X)                                                                                    \
    X(BehaviourShelter, first_in_range) X(BehaviourShelter, wettest) X(BehaviourShelter, thresholds)
KEYWORD_FAMILY(BehaviourShelter, BEHAVIOUR_SHELTER_VALUES)
#define REFUGE_VALUES(X) X(Refuge, soil) X(Refuge, water)
KEYWORD_FAMILY(Refuge, REFUGE_VALUES)
#define ACTIVE_PERIOD_VALUES(X) X(ActivePeriod, day) X(ActivePeriod, twilight) X(ActivePeriod, night)
KEYWORD_FAMILY(ActivePeriod, ACTIVE_PERIOD_VALUES)
// the kinds of place: the surface, a retreat in the soil, the water (environment/microhabitats.h);
// the values of foraging_places and spawning_places
#define MICROHABITAT_KIND_VALUES(X) X(MicrohabitatKind, surface) X(MicrohabitatKind, retreat) X(MicrohabitatKind, water)
KEYWORD_FAMILY(MicrohabitatKind, MICROHABITAT_KIND_VALUES)
#define ACTIVE_PLACE_VALUES(X) X(ActivePlace, surface) X(ActivePlace, water)
KEYWORD_FAMILY(ActivePlace, ACTIVE_PLACE_VALUES)
// the sunlight on the submerged body
#define WATER_LIGHT_VALUES(X) X(WaterLight, none) X(WaterLight, attenuated)
KEYWORD_FAMILY(WaterLight, WATER_LIGHT_VALUES)
// of liquid water, in h_w
#define WATER_PROPERTIES_VALUES(X) X(WaterProperties, polynomials) X(WaterProperties, reference)
KEYWORD_FAMILY(WaterProperties, WATER_PROPERTIES_VALUES)
#define ON_DRY_POND_VALUES(X) X(OnDryPond, stop) X(OnDryPond, surface)
KEYWORD_FAMILY(OnDryPond, ON_DRY_POND_VALUES)
#define DRINKING_VALUES(X) X(Drinking, none) X(Drinking, rate) X(Drinking, refill)
KEYWORD_FAMILY(Drinking, DRINKING_VALUES)
// the setting solver: the integrator's method (numerics/ode_solver.h), hence not named Solver
#define INTEGRATION_METHOD_VALUES(X)                                                                                   \
    X(IntegrationMethod, dormand_prince) X(IntegrationMethod, rosenbrock) X(IntegrationMethod, automatic)
KEYWORD_FAMILY(IntegrationMethod, INTEGRATION_METHOD_VALUES)
// read before the animal is made (run/simulation.cpp)
#define RUN_MODE_VALUES(X) X(RunMode, transient) X(RunMode, steady_state) X(RunMode, given) // mode
KEYWORD_FAMILY(RunMode, RUN_MODE_VALUES)
// on_lethal_dehydration
#define ON_LETHAL_DEHYDRATION_VALUES(X) X(OnLethalDehydration, stop) X(OnLethalDehydration, rehydrate)
KEYWORD_FAMILY(OnLethalDehydration, ON_LETHAL_DEHYDRATION_VALUES)
// the ground at the surface where there is water
#define WET_GROUND_VALUES(X) X(WetGround, none) X(WetGround, water_available)
KEYWORD_FAMILY(WetGround, WET_GROUND_VALUES)
// drinking_water
#define DRINKING_WATER_VALUES(X)                                                                                       \
    X(DrinkingWater, always)                                                                                           \
    X(DrinkingWater, rain) X(DrinkingWater, dew) X(DrinkingWater, hours) X(DrinkingWater, given)
KEYWORD_FAMILY(DrinkingWater, DRINKING_WATER_VALUES)
// what the animal regulates by choosing its place (regulation)
#define REGULATION_VALUES(X) X(Regulation, temperature) X(Regulation, water)
KEYWORD_FAMILY(Regulation, REGULATION_VALUES)

// the energy budget's (deb/energy_budget.h, deb/reproduction.h)
#define DEB_MODEL_VALUES(X) X(DebModel, none) X(DebModel, std) X(DebModel, romoli) // the setting deb
KEYWORD_FAMILY(DebModel, DEB_MODEL_VALUES)
#define FEEDING_VALUES(X) X(Feeding, direct) X(Feeding, stomach) X(Feeding, stomach_nichemapr) // feeding
KEYWORD_FAMILY(Feeding, FEEDING_VALUES)
#define AGEING_DEATH_VALUES(X) X(AgeingDeath, none) X(AgeingDeath, median) // deb_ageing_death
KEYWORD_FAMILY(AgeingDeath, AGEING_DEATH_VALUES)
// deb_c_T
#define TEMPERATURE_CORRECTION_VALUES(X) X(TemperatureCorrection, tempcorr) X(TemperatureCorrection, tempcorr_old)
KEYWORD_FAMILY(TemperatureCorrection, TEMPERATURE_CORRECTION_VALUES)
#define DEB_START_VALUES(X) X(DebStart, egg) X(DebStart, birth) X(DebStart, puberty) X(DebStart, given) // deb_start
KEYWORD_FAMILY(DebStart, DEB_START_VALUES)
// clang-format off
#define CUE_KIND_VALUES(X)                                                                                             \
    X(CueKind, always) X(CueKind, never) X(CueKind, day)                                                               \
    X(CueKind, summer_solstice) X(CueKind, autumn_equinox) X(CueKind, winter_solstice) X(CueKind, spring_equinox)      \
    X(CueKind, warm) X(CueKind, cool) X(CueKind, buffer_empty)
// clang-format on
KEYWORD_FAMILY(CueKind, CUE_KIND_VALUES)
#define BATCH_RULE_VALUES(X) X(BatchRule, none) X(BatchRule, pecquerie) // deb_batch
KEYWORD_FAMILY(BatchRule, BATCH_RULE_VALUES)
#define BATCH_SIZE_VALUES(X) X(BatchSize, clutch) X(BatchSize, structure) // deb_batch_size
KEYWORD_FAMILY(BatchSize, BATCH_SIZE_VALUES)
// deb_reproduction_mode
#define REPRODUCTION_MODE_VALUES(X) X(ReproductionMode, oviparous) X(ReproductionMode, viviparous)
KEYWORD_FAMILY(ReproductionMode, REPRODUCTION_MODE_VALUES)
#define LAMBDA_CHANGE_VALUES(X) X(LambdaChange, none) X(LambdaChange, pregnancy) // deb_lambda_change
KEYWORD_FAMILY(LambdaChange, LAMBDA_CHANGE_VALUES)
#define DEB_REPRODUCTION_VALUES(X) X(DebReproduction, clutches) X(DebReproduction, continuous) // deb_reproduction
KEYWORD_FAMILY(DebReproduction, DEB_REPRODUCTION_VALUES)

#endif
