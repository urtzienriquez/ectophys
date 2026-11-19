// The places an animal can be at a site (surface, retreats at soil depths, water), and their
// conditions at any time, from NicheMapR's hourly microclimate (Kearney and Porter 2017).
// Habitat > Microhabitat > Place (plus shade at the surface, depth fraction in water).

#ifndef ECTOPHYS_ENVIRONMENT_MICROHABITATS_H
#define ECTOPHYS_ENVIRONMENT_MICROHABITATS_H

// Hourly conditions above the surface at one shade level.
struct SurfaceWeather
{
    F64Array temperature_air_C;    // TALOC
    F64Array humidity_air_percent; // RHLOC
    F64Array wind_speed_m_s;       // VLOC
    F64Array temperature_sky_C;    // TSKYC
};

// The soil at the microclimate's depths, or the pond at evenly spaced depth fractions. Depth j at
// hour i is values[j * hours + i] (an R hour x depth matrix). No depths: not given.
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

// Campbell hydraulics at each depth of depths_cm (empty: the parameters of the same names).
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
    f64 pressure_Pa;            // at the elevation, constant
    f64 ground_reflectivity;
    f64 diffuse_fraction;        // of the global solar radiation
    F64Array depths_cm;          // the microclimate model's soil nodes
    SurfaceWeather open, shaded; // shaded is empty without a shade run
    SoilProfile open_soil, shaded_soil;
    CampbellSoil campbell_soil; // the same under open and shaded ground
    // empty without water; evenly spaced depth fractions (one point: uniform water)
    DepthTable temperature_water_profile_C;
    F64Array water_depth_cm; // empty: always water; 0: dry
    F64Array water_ice_m;    // empty: none
    // food density per hour, everywhere and at each kind of place (deb_X_<kind>); empty: not given
    F64Array deb_X, deb_X_by_kind[MicrohabitatKind_count];
    // empty: not given; dew is DEW of the micro output
    F64Array rainfall_mm, dew_mm_h, drinking_water_available;
    // DOY and TIME of the micro output, dates as seconds since 1970-01-01 on the site's clock;
    // empty: not given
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
// clamped to the hour's minimum and maximum shade
static f64 shade_of_hour(const Microclimate *climate, u64 hour, f64 shade_percent)
{
    return minimum(maximum(shade_percent, climate->shade_min_percent.numbers[hour]),
                   climate->shade_max_percent.numbers[hour]);
}
static bool pond_is_iced(const Microclimate *climate, u64 hour)
{
    return climate->water_ice_m.count > 0 && climate->water_ice_m.numbers[hour] > 0.0;
}

// Per kind of place: the name deb_X_<kind> and its parameter; a kind without both does not compile.
#define DEB_X_NAME(type, kind) "deb_X_" #kind,
const char *const deb_X_names[] = {MICROHABITAT_KIND_VALUES(DEB_X_NAME)};
#undef DEB_X_NAME
#define DEB_X_OF_KIND(type, kind) &Parameters::deb_X_##kind,
const f64 Parameters::*const deb_X_of_kind[] = {MICROHABITAT_KIND_VALUES(DEB_X_OF_KIND)};
#undef DEB_X_OF_KIND

struct Microhabitat
{
    MicrohabitatKind kind;
    u64 soil_depth_index; // into depths_cm: the ground at the surface, or the retreat
    bool shaded_ground;   // retreats: under the maximum shade
};
// A point of a microhabitat: shade at the surface, depth in water (neither counts in a retreat).
struct Place
{
    Microhabitat microhabitat;
    f64 shade_percent;        // at the surface
    f64 water_depth_fraction; // in water: 0 at the surface, 1 at the bottom
};
// at the surface, clamps the shade to the hour's limits
static void place_at_hour(Place *place, const Microclimate *climate, u64 hour)
{
    if (place->microhabitat.kind == MicrohabitatKind_surface)
    {
        place->shade_percent = shade_of_hour(climate, hour, place->shade_percent);
    }
}
// same kind, depth and ground shade; otherwise contact with the soil starts anew
static bool same_soil(const Place *a, const Place *b)
{
    return a->microhabitat.kind == b->microhabitat.kind &&
           a->microhabitat.soil_depth_index == b->microhabitat.soil_depth_index &&
           a->microhabitat.shaded_ground == b->microhabitat.shaded_ground;
}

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
// An animal whose usual place is water is at the surface (a dry pond's bed) in a row without water
// temperature.
static MicrohabitatKind table_place_kind(MicrohabitatKind kind, const Conditions *row)
{
    return kind == MicrohabitatKind_water && isnan(row->temperature_water_C) ? MicrohabitatKind_surface : kind;
}
// 0-1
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
// The row's kind of place (table_place_kind); sets the row's drinking water for that kind.
static MicrohabitatKind table_place(MicrohabitatKind usual, Conditions *row)
{
    const MicrohabitatKind kind = table_place_kind(usual, row);
    row->drinking_water_available = drinking_water_in(kind, row->drinking_water_available);
    return kind;
}
static f64 retreat_temperature_C(const Microclimate *climate, const Microhabitat *retreat, u64 hour);
// Fails, naming what needs it, when the microclimate has no pond.
static bool require_water(const Microclimate *climate, const char *what);
// Fails when the microclimate has no shaded soil (no shade run).
static bool require_shaded_ground(const Microclimate *climate);
// A place as named, before its soil node is found in the microclimate (place_microhabitat).
struct NamedPlace
{
    MicrohabitatKind kind;
    bool shaded_ground;
    f64 depth_cm;
};
// "surface", "water", "retreat_open_<d>cm" or "retreat_shade_<d>cm"; fails on another name.
static NamedPlace parse_place_name(const char *name);
// Fails, naming `what` and the depths, when depth_cm is not in depths_cm.
static u64 find_soil_depth_index(const Microclimate *climate, f64 depth_cm, const char *what);
// At most `most` depths into depths; returns how many.
static u64 soil_depths_below_surface(const Microclimate *climate, f64 *depths, u64 most);
// The surface with its ground at substrate_depth_index (0: soil surface), a retreat at its named
// depth, or the water. Fails when the microclimate lacks that depth, shaded ground or water.
static Microhabitat place_microhabitat(const NamedPlace *place, const Microclimate *climate, u64 substrate_depth_index);
// substrate_soil_node (1: the soil surface) as an index into depths_cm
static u64 substrate_depth_index(const Parameters *pars);
// At shade_percent at the surface, water_depth_fraction in water.
static Place usual_place(const Parameters *pars, const Microclimate *climate);
// the name as parse_place_name reads it
static ShortText microhabitat_name(const Microhabitat *microhabitat, const Microclimate *climate);

// Fails if the shade is outside the range of every hour (each hour clamps to its own limits).
static void check_shade(const Microclimate *climate, f64 shade_percent);

// The columns the microclimate gives the place, every hour. A dry pond follows on_dry_pond: the
// surface at the place's shade (also while refilled and iced, unless enters_water_under_ice), or stop.
static NamedColumns place_environment(const Microclimate *climate, const Place *place, OnDryPond on_dry_pond,
                                      bool enters_water_under_ice, WaterProperties water_properties, Arena *arena);

// Read-only once made, so that several runs can share it.
struct Habitat
{
    const Microclimate *microclimate;
    WaterProperties water_properties; // of the pond
    F64Array times_s;                 // of the hours
    F64Array drinking_surface;        // water available at the surface per hour (water 1, retreat 0), or none
};
static Habitat make_habitat(const Microclimate *microclimate, WaterProperties water_properties, Arena *arena);

// The last 64 place-hours, oldest replaced first, since the same ones are asked repeatedly. Hours in
// their own array so the search scans only them. One per run.
struct ConditionsCache
{
    u64 hours[64];
    Place places[64];
    Conditions conditions[64];
    u64 count;
    u64 next;      // slot replaced next once full
    u64 last;      // slot found or computed last
    u64 time_hint; // find_time_interval
};

// interpolated between the hours, as in an environment table
static Conditions conditions_at(const Habitat *habitat, ConditionsCache *cache, const Place *place, f64 time_s);
// deb_X_<kind> of the hour, else that parameter, else deb_X of the hour, else that parameter.
static f64 food_density(const Parameters *pars, const Conditions *conditions, MicrohabitatKind kind);

// Fails when there is none, or more than one (several years).
static u64 hour_at(const Microclimate *climate, f64 day_of_year, f64 hour);
// night (no global radiation), twilight (light with the sun below the horizon) or day
static ActivePeriod period_of_hour(const Microclimate *climate, u64 hour);

#endif
