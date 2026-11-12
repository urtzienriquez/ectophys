// The places an animal can be at a site, built from the hourly microclimate of NicheMapR's
// microclimate model (Kearney and Porter 2017):
//   surface              any shade between the minimum and maximum of the microclimate:
//                        variables interpolated between the two outputs, sun reduced by shade
//   retreat_open_<d>cm   a burrow at soil depth d under open or shaded ground: air and
//   retreat_shade_<d>cm  substrate at the soil temperature, soil-air humidity, still air, no sun
//   water                a pond at depth fraction 0 (surface) to 1 (bottom), temperatures linear
//                        between evenly spaced fractions; the part above water has the surface
//                        at minimum shade; the water is also the substrate (potential 0); with
//                        an hourly pond depth, present only when the depth is above 0
// Each function returns one hour (one row of the environment table).

#ifndef ECTOPHYS_ENVIRONMENT_MICROHABITATS_H
#define ECTOPHYS_ENVIRONMENT_MICROHABITATS_H

#include "../base/types.h"

#include "../parameters/options.h"
#include "conditions.h"

// Hourly conditions above the surface at one shade level.
struct SurfaceWeather
{
    Numbers temperature_air_C;    // TALOC
    Numbers humidity_air_percent; // RHLOC
    Numbers wind_speed_m_s;       // VLOC
    Numbers temperature_sky_C;    // TSKYC
};

// Node j at hour i is values[j * hours + i] (the layout of an R hour x node matrix). No nodes:
// not given.
struct NodeTable
{
    const f64 *values;
    u64 node_count, hour_count;
};
static f64 node_value(const NodeTable *table, u64 node, u64 hour)
{
    return table->values[node * table->hour_count + hour];
}

// Water potential and conductivity may be empty.
struct SoilProfile
{
    NodeTable temperature_C;
    NodeTable humidity_air_percent;
    NodeTable water_potential_J_kg;
    NodeTable thermal_conductivity_W_m_K;
};

struct Microclimate
{
    Numbers shade_min_percent; // per hour
    Numbers shade_max_percent; // per hour
    Numbers solar_global_W_m2; // SOLR, unshaded horizontal plane
    Numbers zenith_deg;        // ZEN
    f64 elevation_m;
    f64 ground_reflectivity;
    f64 diffuse_fraction;        // of the global solar radiation
    Numbers depths_cm;           // of the soil nodes
    SurfaceWeather open, shaded; // shaded is empty without a shade run
    SoilProfile open_soil, shaded_soil;
    // empty without water; evenly spaced depth fractions (one point: uniform water)
    NodeTable temperature_water_profile_C;
    Numbers water_depth_cm; // empty: always water; 0: dry
    Numbers water_ice_m;    // empty: none
    // food density per hour (DEB); empty: the scalar environment conditions
    Numbers deb_X_surface, deb_X_retreat, deb_X_water;
    // empty: not given; dew is DEW of the micro output; drinking_water_available 0-1
    Numbers rainfall_mm, dew_mm_h, drinking_water_available;
    // DOY of the micro output; empty: not given
    Numbers day_of_year;
};

static u64 climate_hour_count(const Microclimate *climate)
{
    return climate->solar_global_W_m2.count;
}
static bool climate_has_water(const Microclimate *climate)
{
    return climate->temperature_water_profile_C.node_count > 0;
}
static bool climate_water_present(const Microclimate *climate, u64 hour)
{
    return climate_has_water(climate) &&
           (climate->water_depth_cm.count == 0 || climate->water_depth_cm.values[hour] > 0.0);
}
static bool climate_water_iced(const Microclimate *climate, u64 hour)
{
    return climate->water_ice_m.count > 0 && climate->water_ice_m.values[hour] > 0.0;
}

enum MicrohabitatKind : u32
{
    MicrohabitatKind_surface,
    MicrohabitatKind_retreat,
    MicrohabitatKind_water,
    MicrohabitatKind_count
};

struct Microhabitat
{
    MicrohabitatKind kind;
    u64 soil_node;      // soil node: of the substrate at the surface, or of the retreat
    bool shaded_ground; // retreats: under the maximum shade
};
// Fails when the microclimate has no shaded soil (a run with shade).
static bool shaded_ground_available(const Microclimate *climate);
// Fails, naming `what` and the node depths, when no node is at depth_cm.
static u64 soil_node_at(const Microclimate *climate, f64 depth_cm, const char *what);
// At most `most` depths into depths; returns how many.
static u64 soil_depths_below_surface(const Microclimate *climate, f64 *depths, u64 most);

// "surface" (substrate at soil node surface_node, 0: the surface), "water", or
// "retreat_open_<d>cm" / "retreat_shade_<d>cm".
static Microhabitat parse_microhabitat(const char *name, const Microclimate *climate, u64 surface_node);

// Without a microclimate; fails on an unknown name.
static MicrohabitatKind microhabitat_kind(const char *name);
// the kind of place of the options (foraging_places, spawning_places, ...)
static PlaceKind place_kind(MicrohabitatKind kind)
{
    return kind == MicrohabitatKind_surface   ? PlaceKind_surface
           : kind == MicrohabitatKind_retreat ? PlaceKind_retreat
                                              : PlaceKind_water;
}
// The food density: of the conditions, else of the kind of place, else deb_X.
static f64 food_density(const Parameters *pars, const Conditions *conditions, MicrohabitatKind kind);

// Fails if the shade is outside the range of every hour (each hour clamps to its own limits).
static void check_shade(const Microclimate *climate, f64 shade_percent);
static EnvironmentRow surface_row(const Microclimate *climate, u64 hour, f64 shade_percent, u64 substrate_node);
static EnvironmentRow retreat_row(const Microclimate *climate, u64 hour, u64 node, bool shaded_ground);
struct PondWater
{
    WaterProperties properties;
};
static EnvironmentRow water_row(const Microclimate *climate, u64 hour, f64 depth_fraction, const PondWater *water);
static f64 water_temperature_C(const Microclimate *climate, u64 hour, f64 depth_fraction);

// The whole environment table of a place; shade_percent at the surface only, depth_fraction in
// water only.
inline NamedColumns microhabitat_environment(const Microclimate *climate, const Microhabitat *microhabitat,
                                             f64 shade_percent, f64 depth_fraction, const PondWater *water,
                                             Arena *arena);

// Read-only once made, so that several runs can share it.
struct PlaceConditions
{
    const Microclimate *climate;
    PondWater water;
    Numbers times;            // of the hours, s
    Numbers drinking_surface; // water available at the surface per hour (water 1, retreat 0), or none
    WetGround wet_ground;     // water_available: surface soil water potential 0 while it is > 0
};
static PlaceConditions make_place_conditions(const Microclimate *climate, const PondWater *water, Arena *arena);

// The 64 rows built last, the oldest replaced first: the integrator and behaviour ask for the
// same rows repeatedly. Hours, keys and rows are separate arrays so the search scans hours only.
struct PlaceRowCache
{
    struct Key
    {
        Microhabitat microhabitat;
        f64 position;
        u64 hour;
    };
    u64 hours[64]; // [i] = keys[i].hour
    Key keys[64];
    Conditions rows[64];
    u64 count;
    u64 next; // the slot replaced next, once 64 are kept
    u64 last; // the slot found or built last
};

// Interpolated between hourly rows as the environment table is. position: shade (percent) at
// the surface, depth fraction in water, unused in a retreat.
static Conditions conditions_at(const PlaceConditions *places, PlaceRowCache *cache, const Microhabitat *microhabitat,
                                f64 position, f64 time_s);
static Conditions conditions_of_hour(const PlaceConditions *places, const Microhabitat *microhabitat, f64 position,
                                     u64 hour);

#endif
