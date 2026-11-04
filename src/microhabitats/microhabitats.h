// The places an animal can be at a site, and their environment, built from the hourly
// microclimate computed by NicheMapR's microclimate model (Kearney and Porter 2017):
//   surface                the soil surface at any shade between the minimum and maximum
//                          shade of the microclimate: air, wind, sky, soil surface and soil
//                          water are interpolated between the minimum- and maximum-shade
//                          outputs, and the solar radiation is reduced by
//                          the shade
//   retreat_open_<d>cm     a retreat (burrow) at the soil node of depth d cm under open
//   retreat_shade_<d>cm    ground (minimum shade) or under shaded ground (maximum shade): air
//                          and substrate at the soil temperature of the node, the humidity of
//                          the soil air, still air, and the thermal radiation of the
//                          surrounding soil (no sun)
//   water                  a pond or stream at any depth between its surface and its
//                          bottom (the depth fraction, 0 to 1), at the hourly water
//                          temperatures of the pond at evenly spaced depth fractions (from a
//                          pond model, aquaclim, or measured), linear between them: the
//                          submerged part of the body
//                          exchanges heat with the water, the rest (at the surface only) has
//                          the air, sky and sun of the surface at minimum shade; free water
//                          to take up. The water is also the substrate: the columns of the
//                          substrate and the soil hold the water's temperature, its
//                          conductivity (water_properties) and the potential of free water,
//                          0. With an hourly pond depth, the water is there only when the
//                          depth is above 0.
// Each function returns the environment of one hour (one row of the environment table),
// so that the same code builds whole tables and the environment of the hour chosen by
// behaviour.

#ifndef ECTOPHYS_MICROHABITATS_MICROHABITATS_H
#define ECTOPHYS_MICROHABITATS_MICROHABITATS_H

#include "../core/types.h"

#include <string>
#include <vector>

#include "../core/options.h"
#include "../io/environment.h"

// Hourly conditions above the surface at one shade level.
struct SurfaceWeather
{
    std::vector<f64> temperature_air_C;    // TALOC
    std::vector<f64> humidity_air_percent; // RHLOC
    std::vector<f64> wind_speed_m_s;       // VLOC
    std::vector<f64> temperature_sky_C;    // TSKYC
};

// Hourly soil profile under one shade level, [node][hour]. Water potential and
// conductivity may be empty.
// A variable at every soil node (or point of a profile) and every hour, in one array, node
// after node: node j at hour i is values[j * hours + i]. An R matrix of one row per hour and
// one column per node is stored the same way, so it is copied as it is. No nodes: not given.
struct NodeTable
{
    std::vector<f64> values;
    u64 nodes, hours;
};
static f64 node_value(const NodeTable *table, u64 node, u64 hour)
{
    return table->values[node * table->hours + hour];
}

struct SoilProfile
{
    NodeTable temperature_C;
    NodeTable air_humidity_percent;
    NodeTable water_potential_J_kg;
    NodeTable thermal_conductivity_W_m_K;
};

struct Microclimate
{
    std::vector<f64> shade_min_percent; // per hour
    std::vector<f64> shade_max_percent; // per hour
    std::vector<f64> solar_global_W_m2; // SOLR, unshaded horizontal plane
    std::vector<f64> zenith_deg;        // ZEN
    f64 elevation_m;
    f64 ground_reflectivity;
    f64 diffuse_fraction;        // of the global solar radiation
    std::vector<f64> depths_cm;  // of the soil nodes
    SurfaceWeather open, shaded; // shaded is empty without a shade run
    SoilProfile open_soil, shaded_soil;
    // the pond, per hour (empty without water): the water temperature at evenly spaced depth
    // fractions (0 surface to 1 bottom; one point = uniform water), as a pond model gives it
    // (aquaclim) or as measured, and the depth (cm; empty = always water, 0 = dry)
    NodeTable temperature_water_profile_C;
    std::vector<f64> water_depth_cm;
    std::vector<f64> water_ice_m; // the ice on the pond (m; empty = none)
    // the food density per hour at the surface, in the retreats and in the water (the energy
    // budget); empty = the scalar environment conditions
    std::vector<f64> deb_X_surface, deb_X_retreat, deb_X_water;
    // drinking (empty = not given): the rain of the hour (mm), the dew fall (mm/h; DEW of the
    // micro output) and the water to drink at the surface given by the user (0-1)
    std::vector<f64> rainfall_mm, dew_mm_h, drinking_water_available;
    // the day of the year of every hour (DOY of the micro output; empty = not given)
    std::vector<f64> day_of_year;
};

// the number of hours of a microclimate
static u64 climate_hours(const Microclimate *m)
{
    return m->solar_global_W_m2.size();
}
// whether it has a pond
static bool climate_has_water(const Microclimate *m)
{
    return m->temperature_water_profile_C.nodes > 0;
}
// whether its pond has water at an hour
static bool climate_water_present(const Microclimate *m, u64 hour)
{
    return climate_has_water(m) && (m->water_depth_cm.empty() || m->water_depth_cm[hour] > 0.0);
}
// whether ice covers its pond at an hour
static bool climate_water_iced(const Microclimate *m, u64 hour)
{
    return !m->water_ice_m.empty() && m->water_ice_m[hour] > 0.0;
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
    u64 node;           // soil node: of the substrate at the surface, of the retreat
    bool shaded_ground; // retreats: under the maximum shade
};
// The soil node of the microclimate at a depth (cm), or an error that names `what` asks for
// it and lists the depths of the nodes (DEP of the micro output).
static u64 soil_node_at(const Microclimate *climate, f64 depth_cm, const char *what_text);
// The depths of the soil nodes below the surface (the retreats an animal can use when
// retreat_depths_cm is empty: every one).
static std::vector<f64> soil_depths_below_surface(const Microclimate *climate);

// "surface" (with the substrate at soil node `surface_node`, 0 = the surface) or
// "retreat_open_<d>cm" / "retreat_shade_<d>cm" for a depth d of the microclimate.
static Microhabitat parse_microhabitat(const char *name_text, const Microclimate *climate, u64 surface_node);

// The kind of place a microhabitat name stands for (surface, water or retreat_*), without
// a microclimate; fails (core/errors.h) on an unknown name.
static MicrohabitatKind microhabitat_kind(const char *name_text);

// One environment row: column names and values, in the order of the environment table.
typedef std::vector<RowValue> EnvironmentRow;
// A column of an environment table, by its name.
struct NamedColumn
{
    std::string name;
    std::vector<f64> values;
};
// fails if the shade is beyond the minimum and the maximum shade of every hour (an hour
// whose limits do not reach a shade takes the nearest it has)
static void check_shade(const Microclimate *climate, f64 shade_percent);
static EnvironmentRow surface_row(const Microclimate *climate, u64 hour, f64 shade_percent, u64 substrate_node);
static EnvironmentRow retreat_row(const Microclimate *climate, u64 hour, u64 node, bool shaded_ground);
// The water of a pond: the properties of liquid water (water_properties; the conductivity of
// the water as the substrate of an animal in it).
struct PondWater
{
    WaterProperties properties;
};
// in water at depth fraction d (0 surface, 1 bottom)
static EnvironmentRow water_row(const Microclimate *climate, u64 hour, f64 depth_fraction, const PondWater *water);
// the water temperature at depth fraction d of the hour
static f64 water_temperature_C(const Microclimate *climate, u64 hour, f64 depth_fraction);

// The whole environment table (columns by name, in order) of a place; shade_percent is
// used at the surface only, depth_fraction in water only.
inline std::vector<NamedColumn> microhabitat_environment(const Microclimate *climate, const Microhabitat *place,
                                                         f64 shade_percent, f64 depth_fraction, const PondWater *water);

// The places of a microclimate: the microclimate, the properties of its water,
// the times of its hours and, with drinking or wet ground, the water available at the
// surface in every hour (physiology/drinking.h; in the water it is 1, in a retreat 0;
// empty: no column), and whether the surface is wet ground in the hours with water
// (wet_ground: the soil water potential at the surface 0 while a > 0).
// Read-only once made, so that several runs can share it.
struct PlaceConditions
{
    const Microclimate *climate;
    PondWater water;
    std::vector<f64> times;
    std::vector<f64> drinking_surface;
    WetGround wet_ground;
};
static PlaceConditions make_place_conditions(const Microclimate *climate, const PondWater *water);

// The rows of places built last, kept by whoever evaluates conditions (a run and its
// behaviour), because the integrator asks for the same hour many times and behaviour for
// the same places in consecutive hours: the 64 built last, the oldest replaced first. The keys
// are apart from the rows, and their hours apart again, so that the search compares 64 hours in
// a row and a whole key only where the hour is the same (a row of 264 bytes is not read).
struct PlaceRows
{
    struct Key
    {
        Microhabitat place;
        f64 position;
        u64 hour;
    };
    std::vector<u64> hours; // [i] = keys[i].hour
    std::vector<Key> keys;
    std::vector<Conditions> rows; // [i] that of keys[i]
    u64 next;                     // the slot replaced next, once 64 are kept
    u64 last;                     // the slot found or built last
};

// The conditions of a place at a time, interpolated between the hourly rows as the
// environment table does (io/environment.h), from the rows kept or built now. `position` is
// the shade (percent) at the surface and the depth fraction in water; it is not used in a
// retreat.
static Conditions conditions_at(const PlaceConditions *places, PlaceRows *rows, const Microhabitat *place, f64 position,
                                f64 time_s);
// The conditions of a place at an hour of the microclimate, built now.
static Conditions hourly_row(const PlaceConditions *places, const Microhabitat *place, f64 position, u64 hour);

#endif
