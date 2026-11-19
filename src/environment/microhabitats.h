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
//
// Space:  the Habitat of a run (its microclimate, every hour)
//           > a Microhabitat (the surface, a retreat at a soil depth, the water)
//             > a Place (+ the shade at the surface, the depth fraction in water)
//         Behaviour chooses a place and a posture each hour (Choice, behaviour/behaviour.h): the
//         conditions are those of the place, the posture changes only the body.
// Time:   the microclimate of the hours -> the Conditions of a place at an hour
//         (conditions_of_place, kept in a ConditionsCache) -> at any time (conditions_at,
//         interpolated). A run without a microclimate has one place, given as an EnvironmentTable.

#ifndef ECTOPHYS_ENVIRONMENT_MICROHABITATS_H
#define ECTOPHYS_ENVIRONMENT_MICROHABITATS_H

#include "../base/types.h"

#include <assert.h>
#include <math.h>

#include "../base/arena.h"
#include "../base/csv.h"
#include "../base/numbers.h"
#include "conditions.h"
#include "../parameters/keywords.h"
#include "../parameters/parameters.h"

// Hourly conditions above the surface at one shade level.
struct SurfaceWeather
{
    F64Array temperature_air_C;    // TALOC
    F64Array humidity_air_percent; // RHLOC
    F64Array wind_speed_m_s;       // VLOC
    F64Array temperature_sky_C;    // TSKYC
};

// Values by depth and hour: the soil at the microclimate's depths, or the pond at evenly spaced
// depth fractions. Depth j at hour i is values[j * hours + i] (the layout of an R hour x depth
// matrix). No depths: not given.
struct DepthTable
{
    const f64 *values;
    u64 depth_count, hour_count;
};
static f64 depth_value(const DepthTable *table, u64 depth_index, u64 hour)
{
    return table->values[depth_index * table->hour_count + hour];
}

// Water potential and conductivity may be empty.
struct SoilProfile
{
    DepthTable temperature_C;
    DepthTable humidity_air_percent;
    DepthTable water_potential_J_kg;
    DepthTable thermal_conductivity_W_m_K;
};

// The soil's Campbell hydraulics at each depth of depths_cm (empty: the parameters of the same
// names): what the conditions of a place take at its depth.
struct CampbellSoil
{
    F64Array air_entry_J_kg;
    F64Array campbell_b;
    F64Array saturated_conductivity_kg_s_per_m3;
    F64Array bulk_density_Mg_m3;
    F64Array mineral_density_Mg_m3;
};

struct Microclimate
{
    F64Array shade_min_percent; // per hour
    F64Array shade_max_percent; // per hour
    F64Array solar_global_W_m2; // SOLR, unshaded horizontal plane
    F64Array zenith_deg;        // ZEN
    f64 pressure_Pa;            // of the air at the elevation, the same every hour
    f64 ground_reflectivity;
    f64 diffuse_fraction;        // of the global solar radiation
    F64Array depths_cm;          // of the soil (the microclimate model's soil nodes)
    SurfaceWeather open, shaded; // shaded is empty without a shade run
    SoilProfile open_soil, shaded_soil;
    CampbellSoil campbell_soil; // the same under open and shaded ground
    // empty without water; evenly spaced depth fractions (one point: uniform water)
    DepthTable temperature_water_profile_C;
    F64Array water_depth_cm; // empty: always water; 0: dry
    F64Array water_ice_m;    // empty: none
    // food density per hour (DEB) everywhere, deb_X, and at each kind of place, deb_X_<kind>;
    // empty: not given
    F64Array deb_X, deb_X_by_kind[MicrohabitatKind_count];
    // empty: not given; dew is DEW of the micro output; drinking_water_available 0-1
    F64Array rainfall_mm, dew_mm_h, drinking_water_available;
    // the calendar of the hours (DOY and TIME of the micro output, its dates as seconds since
    // 1970-01-01 on the clock of the site); empty: not given
    F64Array day_of_year, hour, date_s;
};

static u64 climate_hour_count(const Microclimate *climate)
{
    return climate->solar_global_W_m2.count;
}
static bool climate_has_water(const Microclimate *climate)
{
    return climate->temperature_water_profile_C.depth_count > 0;
}
static bool pond_has_water(const Microclimate *climate, u64 hour)
{
    return climate_has_water(climate) &&
           (climate->water_depth_cm.count == 0 || climate->water_depth_cm.numbers[hour] > 0.0);
}
// a shade at the surface as the hour allows it: within the hour's minimum and maximum shade
static f64 shade_of_hour(const Microclimate *climate, u64 hour, f64 shade_percent)
{
    return minimum(maximum(shade_percent, climate->shade_min_percent.numbers[hour]),
                   climate->shade_max_percent.numbers[hour]);
}
static bool pond_is_iced(const Microclimate *climate, u64 hour)
{
    return climate->water_ice_m.count > 0 && climate->water_ice_m.numbers[hour] > 0.0;
}

// The food density of each kind of place, in the order of the kinds: its name deb_X_<kind> (a
// value of the microclimate, and a parameter), and the parameter, with the condition of the hour
// of the same name (a kind without all three does not compile).
#define DEB_X_NAME(type, kind) "deb_X_" #kind,
const char *const deb_X_names[] = {MICROHABITAT_KIND_VALUES(DEB_X_NAME)};
#undef DEB_X_NAME
#define DEB_X_OF_KIND(type, kind) &Parameters::deb_X_##kind,
const f64 Parameters::*const deb_X_of_kind[] = {MICROHABITAT_KIND_VALUES(DEB_X_OF_KIND)};
#undef DEB_X_OF_KIND

struct Microhabitat
{
    MicrohabitatKind kind;
    u64 soil_depth_index; // into the microclimate's depths_cm: of the ground at the surface, or of the retreat
    bool shaded_ground;   // retreats: under the maximum shade
};
// A point of a microhabitat: at the surface how much shade, in water how deep (in a retreat
// neither counts). The conditions of an hour are those of a place.
struct Place
{
    Microhabitat microhabitat;
    f64 shade_percent;        // at the surface
    f64 water_depth_fraction; // in water: 0 at the surface, 1 at the bottom
};
// the place as the hour allows it: at the surface, its shade within the hour's limits
static void place_at_hour(Place *place, const Microclimate *climate, u64 hour)
{
    if (place->microhabitat.kind == MicrohabitatKind_surface)
    {
        place->shade_percent = shade_of_hour(climate, hour, place->shade_percent);
    }
}
// the same soil under it: kind, depth and the shade of the ground (a new contact elsewhere)
static bool same_soil(const Place *a, const Place *b)
{
    return a->microhabitat.kind == b->microhabitat.kind &&
           a->microhabitat.soil_depth_index == b->microhabitat.soil_depth_index &&
           a->microhabitat.shaded_ground == b->microhabitat.shaded_ground;
}

// the same place: the same microhabitat and, at the surface, the same shade, in water the same depth
static bool same_place(const Place *a, const Place *b)
{
    if (!same_soil(a, b))
    {
        return false;
    }
    const MicrohabitatKind kind = a->microhabitat.kind;
    switch (kind)
    {
        case MicrohabitatKind_surface:
        {
            return a->shade_percent == b->shade_percent;
        }
        case MicrohabitatKind_retreat:
        {
            return true;
        }
        case MicrohabitatKind_water:
        {
            return a->water_depth_fraction == b->water_depth_fraction;
        }
        case MicrohabitatKind_count:
        {
            assert(false && "not a microhabitat");
            break;
        }
    }
    return false;
}
// the kind of place of a table's row for an animal whose usual place is of `kind`: in water where the
// row gives the water's temperature, else, from water (a dry pond's bed), the surface
static MicrohabitatKind table_place_kind(MicrohabitatKind kind, const Conditions *row)
{
    return kind == MicrohabitatKind_water && isnan(row->temperature_water_C) ? MicrohabitatKind_surface : kind;
}
// the water to drink in a kind of place (0-1): all of it in water, none in a retreat, at the surface
// the surface's
static f64 drinking_water_in(MicrohabitatKind kind, f64 at_surface)
{
    switch (kind)
    {
        case MicrohabitatKind_surface:
        {
            return at_surface;
        }
        case MicrohabitatKind_retreat:
        {
            return 0.0;
        }
        case MicrohabitatKind_water:
        {
            return 1.0;
        }
        case MicrohabitatKind_count:
        {
            assert(false && "not a microhabitat");
            break;
        }
    }
    return 0.0;
}
// A table's row as the animal sees it, whose usual place is of `usual`: its kind of place
// (table_place_kind), and in the row that place's share of the water (drinking_water_in).
static MicrohabitatKind table_place(MicrohabitatKind usual, Conditions *row)
{
    const MicrohabitatKind kind = table_place_kind(usual, row);
    row->drinking_water_available = drinking_water_in(kind, row->drinking_water_available);
    return kind;
}
// The soil temperature of a retreat in an hour (C).
static f64 retreat_temperature_C(const Microclimate *climate, const Microhabitat *retreat, u64 hour);
// Fails, naming what needs it, when the microclimate has no water temperature (no pond).
static bool require_water(const Microclimate *climate, const char *what);
// Fails when the microclimate has no shaded soil (a run with shade).
static bool require_shaded_ground(const Microclimate *climate);
// A place as its name reads: its kind, and a retreat's ground and depth (cm); the microclimate's
// soil node of that depth is found with the habitat (place_microhabitat).
struct NamedPlace
{
    MicrohabitatKind kind;
    bool shaded_ground;
    f64 depth_cm;
};
// A place named "surface", "water", or "retreat_open_<d>cm" / "retreat_shade_<d>cm" (the usual
// place, checked by check_parameters and kept by make_animal; the moment of explain); fails on an
// unknown name.
static NamedPlace parse_place_name(const char *name);
// The index of the soil depth depth_cm in depths_cm; fails, naming `what` and the depths, when there is none.
static u64 find_soil_depth_index(const Microclimate *climate, f64 depth_cm, const char *what);
// At most `most` depths into depths; returns how many.
static u64 soil_depths_below_surface(const Microclimate *climate, f64 *depths, u64 most);
// The place in the microclimate: the surface with its ground at soil depth substrate_depth_index
// (0: the surface), a retreat at the soil depth of its name, or the water; fails where the
// microclimate has no such depth, no shaded ground or no water.
static Microhabitat place_microhabitat(const NamedPlace *place, const Microclimate *climate, u64 substrate_depth_index);
// The ground of the surface, substrate_soil_node (1 = the soil surface), as an index into depths_cm.
static u64 substrate_depth_index(const Parameters *pars);
// The animal's usual place in the microclimate: microhabitat (place_microhabitat), at shade_percent
// at the surface and water_depth_fraction in water.
static Place usual_place(const Parameters *pars, const Microclimate *climate);
// ... and back: its name, as parse_place_name reads it
static ShortText microhabitat_name(const Microhabitat *microhabitat, const Microclimate *climate);

// Fails if the shade is outside the range of every hour (each hour clamps to its own limits).
static void check_shade(const Microclimate *climate, f64 shade_percent);

// The environment of a place, every hour of the microclimate, as columns: those the microclimate
// gives that kind of place (for R). Where the place is a pond that is dry, as a run without
// behaviour settles it (on_dry_pond): the dry bed, the surface at the place's shade (kept while the
// pond refills under ice, unless enters_water_under_ice); or the table ends at the first dry hour (stop).
static NamedColumns place_environment(const Microclimate *climate, const Place *place, OnDryPond on_dry_pond,
                                      bool enters_water_under_ice, WaterProperties water_properties, Arena *arena);

// The habitat of a run with a microclimate: the microclimate, and what turns it into the
// conditions of any place at any hour. Read-only once made, so that several runs can share it.
struct Habitat
{
    const Microclimate *microclimate;
    WaterProperties water_properties; // of the pond (its conductivity)
    F64Array times_s;                 // of the hours
    F64Array drinking_surface;        // water available at the surface per hour (water 1, retreat 0), or none
};
static Habitat make_habitat(const Microclimate *microclimate, WaterProperties water_properties, Arena *arena);

// The conditions of the 64 place-hours computed last, the oldest replaced first: the integrator
// and behaviour ask for the same ones repeatedly. Hours, places and conditions are separate arrays
// so that the search scans the hours only. One per run.
struct ConditionsCache
{
    u64 hours[64];
    Place places[64];
    Conditions conditions[64];
    u64 count;
    u64 next;      // the slot replaced next, once 64 are kept
    u64 last;      // the slot found or computed last
    u64 time_hint; // where the last time fell (find_time_interval)
};

// ... at any time: interpolated between the hours, as in an environment table.
static Conditions conditions_at(const Habitat *habitat, ConditionsCache *cache, const Place *place, f64 time_s);
// The food density where the animal is: that of its kind of place (deb_X_<kind>, of the hour,
// else the parameter), else that of everywhere (deb_X, of the hour, else the parameter).
static f64 food_density(const Parameters *pars, const Conditions *conditions, MicrohabitatKind kind);

// The hour of the microclimate at a day of the year and an hour of the day; fails when there is
// none, or more than one (several years).
static u64 hour_at(const Microclimate *climate, f64 day_of_year, f64 hour);
// The light of an hour of the microclimate: night (no global radiation), twilight (light with
// the sun below the horizon) or day.
static ActivePeriod period_of_hour(const Microclimate *climate, u64 hour);

#endif
