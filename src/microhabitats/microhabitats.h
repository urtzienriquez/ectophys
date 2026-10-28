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
//                          temperatures of the microclimate at the surface and at the bottom
//                          (water_profile between them): the submerged part of the body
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

#include <string>
#include <utility>
#include <vector>

#include "../core/options.h"
#include "../io/environment.h"

namespace ectophys
{

// Hourly conditions above the surface at one shade level.
struct SurfaceWeather
{
    std::vector<double> temperature_air_C;    // TALOC
    std::vector<double> humidity_air_percent; // RHLOC
    std::vector<double> wind_speed_m_s;       // VLOC
    std::vector<double> temperature_sky_C;    // TSKYC
};

// Hourly soil profile under one shade level, [node][hour]. Water potential and
// conductivity may be empty.
struct SoilProfile
{
    std::vector<std::vector<double>> temperature_C;
    std::vector<std::vector<double>> air_humidity_percent;
    std::vector<std::vector<double>> water_potential_J_kg;
    std::vector<std::vector<double>> thermal_conductivity_W_m_K;
};

struct Microclimate
{
    std::vector<double> shade_min_percent; // per hour
    std::vector<double> shade_max_percent; // per hour
    std::vector<double> solar_global_W_m2; // SOLR, unshaded horizontal plane
    std::vector<double> zenith_deg;        // ZEN
    double elevation_m = 0.0;
    double ground_reflectivity = 0.2;
    double diffuse_fraction = 0.15; // of the global solar radiation
    std::vector<double> depths_cm;  // of the soil nodes
    SurfaceWeather open, shaded;    // shaded is empty without a shade run
    SoilProfile open_soil, shaded_soil;
    // the pond, per hour (empty without water): the water temperature at the surface and at
    // the bottom, and the depth (cm; empty = always water, 0 = dry)
    std::vector<double> temperature_water_surface_C, temperature_water_bottom_C;
    // optionally, the water temperature at evenly spaced depth fractions (0 surface to 1
    // bottom), [fraction][hour], as a pond model gives it (aquaclim): then the temperature at
    // a depth is linear between these points, whatever water_profile
    std::vector<std::vector<double>> temperature_water_profile_C;
    std::vector<double> water_depth_cm;
    // the food density per hour at the surface, in the retreats and in the water (the energy
    // budget); empty = the scalar environment conditions
    std::vector<double> deb_X_surface, deb_X_retreat, deb_X_water;
    // drinking (empty = not given): the rain of the hour (mm), the dew fall (mm/h; DEW of the
    // micro output) and the water to drink at the surface given by the user (0-1)
    std::vector<double> rainfall_mm, dew_mm_h, drinking_water_available;
    // the day of the year of every hour (DOY of the micro output; empty = not given)
    std::vector<double> day_of_year;
    size_t hours() const
    {
        return solar_global_W_m2.size();
    }
    bool has_water() const
    {
        return !temperature_water_surface_C.empty();
    }
    bool water_present(size_t hour) const
    {
        return has_water() && (water_depth_cm.empty() || water_depth_cm[hour] > 0.0);
    }
};

enum class MicrohabitatKind
{
    surface,
    retreat,
    water
};

struct Microhabitat
{
    MicrohabitatKind kind = MicrohabitatKind::surface;
    size_t node = 0;            // soil node: of the substrate at the surface, of the retreat
    bool shaded_ground = false; // retreats: under the maximum shade
};
// The soil node of the microclimate at a depth (cm), or an error that names `what` asks for
// it and lists the depths of the nodes (DEP of the micro output).
size_t soil_node_at(const Microclimate &climate, double depth_cm, const std::string &what);
// The depths of the soil nodes below the surface (the retreats an animal can use when
// retreat_depths_cm is empty: every one).
std::vector<double> soil_depths_below_surface(const Microclimate &climate);

// "surface" (with the substrate at soil node `surface_node`, 0 = the surface) or
// "retreat_open_<d>cm" / "retreat_shade_<d>cm" for a depth d of the microclimate.
Microhabitat parse_microhabitat(const std::string &name, const Microclimate &climate, size_t surface_node = 0);

// The kind of place a microhabitat name stands for (surface, water or retreat_*), without
// a microclimate; throws on an unknown name.
MicrohabitatKind microhabitat_kind(const std::string &name);

// One environment row: column names and values, in the order of the environment table.
using EnvironmentRow = std::vector<std::pair<const char *, double>>;
EnvironmentRow surface_row(const Microclimate &climate, size_t hour, double shade_percent, size_t substrate_node);
EnvironmentRow retreat_row(const Microclimate &climate, size_t hour, size_t node, bool shaded_ground);
// How the water of a pond is computed: its temperature between the surface and the bottom
// (water_profile) and the properties of liquid water (water_properties; the conductivity of
// the water as the substrate of an animal in it).
struct PondWater
{
    WaterProfile profile;
    WaterProperties properties;
};
// in water at depth fraction d (0 surface, 1 bottom)
EnvironmentRow water_row(const Microclimate &climate, size_t hour, double depth_fraction, const PondWater &water);
// the water temperature at depth fraction d of the hour
double water_temperature_C(const Microclimate &climate, size_t hour, double depth_fraction, WaterProfile profile);

// The whole environment table (columns by name, in order) of a place; shade_percent is
// used at the surface only, depth_fraction in water only.
std::vector<std::pair<std::string, std::vector<double>>> microhabitat_environment(const Microclimate &climate,
                                                                                  const Microhabitat &place,
                                                                                  double shade_percent,
                                                                                  double depth_fraction,
                                                                                  const PondWater &water);

// The places of a microclimate: the microclimate, how its water is computed,
// the times of its hours and, with drinking or wet ground, the water available at the
// surface in every hour (physiology/drinking.h; in the water it is 1, in a retreat 0;
// empty: no column), and whether the surface is wet ground in the hours with water
// (wet_ground: the soil water potential at the surface 0 while a > 0).
// Read-only once made, so that several runs can share it.
struct PlaceConditions
{
    const Microclimate &climate;
    PondWater water;
    std::vector<double> times;
    std::vector<double> drinking_surface;
    WetGround wet_ground = WetGround::none;
};
PlaceConditions make_place_conditions(const Microclimate &climate, const PondWater &water);

// The rows of places built last, kept by whoever evaluates conditions (a run and its
// behaviour), because the integrator asks for the same hour many times and behaviour for
// the same places in consecutive hours: the 64 built last, the oldest replaced first.
struct PlaceRows
{
    struct Kept
    {
        Microhabitat place;
        double position;
        size_t hour;
        Conditions row;
    };
    std::vector<Kept> kept;
    size_t next = 0;
};

// The conditions of a place at a time, interpolated between the hourly rows as the
// environment table does (io/environment.h), from the rows kept or built now. `position` is
// the shade (percent) at the surface and the depth fraction in water; it is not used in a
// retreat.
Conditions conditions_at(const PlaceConditions &places, PlaceRows &rows, const Microhabitat &place, double position,
                         double time_s);
// The conditions of a place at an hour of the microclimate, built now.
Conditions hourly_row(const PlaceConditions &places, const Microhabitat &place, double position, size_t hour);

} // namespace ectophys

#endif
