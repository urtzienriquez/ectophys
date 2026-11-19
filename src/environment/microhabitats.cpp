#include "microhabitats.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "../base/csv.h"
#include "../base/text.h"
#include "../physics/constants.h"
#include "../physics/radiation.h"
#include "../physics/water_properties.h"

// the food density of each kind of place in the conditions of the hour (deb_X_of_kind,
// microhabitats.h)
#define DEB_X_OF_KIND_CONDITIONS(type, kind) &Conditions::deb_X_##kind,
f64 Conditions::*const deb_X_of_kind_conditions[] = {MICROHABITAT_KIND_VALUES(DEB_X_OF_KIND_CONDITIONS)};
#undef DEB_X_OF_KIND_CONDITIONS

// a value the microclimate gives (its hourly or per-depth values; none: to is kept)
static void take_value(f64 *to, const F64Array *values, u64 index)
{
    if (values->count > 0)
    {
        *to = values->numbers[index];
    }
}
// a soil table given (one is empty or hours x depths, and a place's depth is one of them)
static bool has_depth_values(const DepthTable *table)
{
    return table->depth_count > 0;
}

// shaded soil exists only with a shade run (checked by require_shaded_ground)
static const SoilProfile *soil_under(const Microclimate *climate, bool shaded_ground)
{
    if (!shaded_ground)
    {
        return &climate->open_soil;
    }
    assert(climate->shaded_soil.temperature_C.depth_count > 0);
    return &climate->shaded_soil;
}

static f64 retreat_temperature_C(const Microclimate *climate, const Microhabitat *retreat, u64 hour)
{
    return depth_value(&soil_under(climate, retreat->shaded_ground)->temperature_C, retreat->soil_depth_index, hour);
}

static bool require_water(const Microclimate *climate, const char *what)
{
    if (!climate_has_water(climate))
    {
        fail("%s needs the water temperature in the microclimate", what);
    }
    return climate_has_water(climate);
}

static bool require_shaded_ground(const Microclimate *climate)
{
    if (climate->shaded_soil.temperature_C.depth_count == 0)
    {
        fail("a retreat under shaded ground needs a microclimate run with shade");
        return false;
    }
    return true;
}

// retreat_open_<depth>cm or retreat_shade_<depth>cm: the depth and whether the ground is shaded
static bool parse_retreat_name(const char *name, f64 *depth, bool *shaded)
{
    const char *open = "retreat_open_", *shade = "retreat_shade_";
    const bool is_open = strncmp(name, open, strlen(open)) == 0;
    const bool is_shade = strncmp(name, shade, strlen(shade)) == 0;
    const u64 length = strlen(name);
    const u64 start = is_open ? strlen(open) : strlen(shade);
    char depth_text[64] = {};
    if ((is_open || is_shade) && length > 2 + start && length - 2 - start < sizeof(depth_text))
    {
        memcpy(depth_text, name + start, length - 2 - start);
    }
    *shaded = is_shade;
    return (is_open || is_shade) && length > 2 && same_text(name + length - 2, "cm") &&
           parse_decimal(depth_text, false, depth);
}

// the name of a retreat, as parse_retreat_name reads it: retreat_open_<depth>cm or retreat_shade_<depth>cm
static ShortText retreat_name(bool shaded_ground, f64 depth_cm)
{
    ShortText name = {};
    snprintf(name.chars, sizeof(name.chars), "retreat_%s_%gcm", shaded_ground ? "shade" : "open", depth_cm);
    return name;
}

// a retreat by its name with ground and depth, any other kind by its own name
static NamedPlace parse_place_name(const char *name)
{
    NamedPlace place = {};
    if (parse_retreat_name(name, &place.depth_cm, &place.shaded_ground))
    {
        place.kind = MicrohabitatKind_retreat;
        return place;
    }
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        if (kind != MicrohabitatKind_retreat && same_text(name, MicrohabitatKind_names[kind]))
        {
            place.kind = (MicrohabitatKind)kind;
            return place;
        }
    }
    const char *forms[MicrohabitatKind_count]; // "surface, retreat_open_<depth>cm, ... or water"
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        forms[kind] = kind == MicrohabitatKind_retreat ? "retreat_open_<depth>cm, retreat_shade_<depth>cm"
                                                       : MicrohabitatKind_names[kind];
    }
    fail("microhabitat must be %s, not %s", names_text(forms, MicrohabitatKind_count, "or").chars, name);
    return {};
}

static u64 find_soil_depth_index(const Microclimate *climate, f64 depth_cm, const char *what)
{
    for (u64 depth_index = 0; depth_index < climate->depths_cm.count; ++depth_index)
    {
        if (fabs(climate->depths_cm.numbers[depth_index] - depth_cm) < 1e-9)
        {
            return depth_index;
        }
    }
    LongText depths = {};
    for (u64 depth_index = 0; depth_index < climate->depths_cm.count; ++depth_index)
    {
        append_long_text(&depths, "%s%g", depth_index ? ", " : "", climate->depths_cm.numbers[depth_index]);
    }
    fail("%s: no soil depth of %g cm; the microclimate's depths are %s cm (DEP of the micro output)", what, depth_cm,
         depths.chars);
    return {};
}

static u64 soil_depths_below_surface(const Microclimate *climate, f64 *depths, u64 most)
{
    u64 count = 0;
    for (u64 depth_index = 0; depth_index < climate->depths_cm.count && count < most; ++depth_index)
    {
        f64 depth = climate->depths_cm.numbers[depth_index];
        if (depth > 0.0)
        {
            depths[count++] = depth;
        }
    }
    return count;
}

static Microhabitat place_microhabitat(const NamedPlace *place, const Microclimate *climate, u64 substrate_depth_index)
{
    Microhabitat microhabitat = {};
    microhabitat.kind = place->kind;
    switch (microhabitat.kind)
    {
        case MicrohabitatKind_surface:
        {
            if (substrate_depth_index >= climate->depths_cm.count)
            {
                fail("substrate_soil_node must be the index of a soil depth of the microclimate (1 to %s)",
                     count_text(climate->depths_cm.count).chars);
                return {};
            }
            microhabitat.soil_depth_index = substrate_depth_index;
            break;
        }
        case MicrohabitatKind_retreat:
        {
            microhabitat.shaded_ground = place->shaded_ground;
            char what[128];
            snprintf(what, sizeof(what), "microhabitat %s", retreat_name(place->shaded_ground, place->depth_cm).chars);
            microhabitat.soil_depth_index = find_soil_depth_index(climate, place->depth_cm, what);
            if (failed())
            {
                return {};
            }
            if (microhabitat.shaded_ground && !require_shaded_ground(climate))
            {
                return {};
            }
            break;
        }
        case MicrohabitatKind_water:
        {
            if (!require_water(climate, "microhabitat water"))
            {
                return {};
            }
            break;
        }
        case MicrohabitatKind_count:
        {
            assert(false && "not a microhabitat");
            break;
        }
    }
    return microhabitat;
}

static u64 substrate_depth_index(const Parameters *pars)
{
    return (u64)pars->substrate_soil_node - 1; // a whole number from 1 (check_each_value)
}

static Place usual_place(const Parameters *pars, const Microclimate *climate)
{
    Place place = {};
    const NamedPlace named = parse_place_name(pars->microhabitat);
    place.microhabitat = place_microhabitat(&named, climate, substrate_depth_index(pars));
    place.shade_percent = pars->shade_percent;
    place.water_depth_fraction = pars->water_depth_fraction;
    return place;
}

static ShortText microhabitat_name(const Microhabitat *microhabitat, const Microclimate *climate)
{
    ShortText name = {};
    switch (microhabitat->kind)
    {
        case MicrohabitatKind_surface:
        case MicrohabitatKind_water:
        {
            snprintf(name.chars, sizeof(name.chars), "%s", MicrohabitatKind_names[microhabitat->kind]);
            break;
        }
        case MicrohabitatKind_retreat:
        {
            name =
                retreat_name(microhabitat->shaded_ground, climate->depths_cm.numbers[microhabitat->soil_depth_index]);
            break;
        }
        case MicrohabitatKind_count:
        {
            assert(false && "not a microhabitat");
            break;
        }
    }
    return name;
}

// weight: of the minimum-shade value; without shaded values, the open one
static f64 mix_shade(f64 weight, u64 hour, const F64Array *open, const F64Array *shaded)
{
    return shaded->count > 0 ? weight * open->numbers[hour] + (1.0 - weight) * shaded->numbers[hour]
                             : open->numbers[hour];
}
static f64 mix_soil_shade(f64 weight, u64 depth_index, u64 hour, const DepthTable *open, const DepthTable *shaded)
{
    return has_depth_values(shaded)
               ? weight * depth_value(open, depth_index, hour) + (1.0 - weight) * depth_value(shaded, depth_index, hour)
               : depth_value(open, depth_index, hour);
}

static void check_shade(const Microclimate *climate, f64 shade_percent)
{
    f64 lowest = INFINITY, highest = -INFINITY;
    for (u64 i = 0; i < climate_hour_count(climate); ++i)
    {
        lowest = minimum(lowest, climate->shade_min_percent.numbers[i]);
        highest = maximum(highest, climate->shade_max_percent.numbers[i]);
    }
    if (!(shade_percent >= lowest - 1e-9 && shade_percent <= highest + 1e-9))
    {
        fail("shade_percent must be between the microclimate's minimum and maximum shade (%g and %g%%), not %g", lowest,
             highest, shade_percent);
    }
}

// the soil's hydraulics at a depth, those the microclimate gives
static void soil_hydraulics_at(Conditions *conditions, const CampbellSoil *soil, u64 depth_index)
{
    take_value(&conditions->soil_air_entry_J_kg, &soil->air_entry_J_kg, depth_index);
    take_value(&conditions->soil_campbell_b, &soil->campbell_b, depth_index);
    take_value(&conditions->soil_saturated_conductivity_kg_s_per_m3, &soil->saturated_conductivity_kg_s_per_m3,
               depth_index);
    take_value(&conditions->soil_bulk_density_Mg_m3, &soil->bulk_density_Mg_m3, depth_index);
    take_value(&conditions->soil_mineral_density_Mg_m3, &soil->mineral_density_Mg_m3, depth_index);
}

// The members a microclimate gives the conditions of a place at an hour. Each kind of place writes
// its own; the caller starts from the defaults (conditions_of_place) or from missing values
// (place_environment: the columns with a value are those the microclimate gives).

static void surface_conditions(Conditions *conditions, const Microclimate *climate, u64 hour, f64 shade_wanted,
                               u64 substrate_depth_index)
{
    // the shade limits change from hour to hour: take the nearest this hour has
    const f64 shade_min = climate->shade_min_percent.numbers[hour],
              shade_max = climate->shade_max_percent.numbers[hour];
    const f64 shade = shade_of_hour(climate, hour, shade_wanted);
    // w = (s_max - s) / (s_max - s_min), x = w x_open + (1 - w) x_shaded (NicheMapR's ectotherm
    // takes (s_max - s) / s_max, the same when the minimum shade is 0; for the humidity it keeps the
    // open vapour pressure at the mixed temperature, about 1% of humidity apart at half shade)
    const f64 weight = shade_max > shade_min ? (shade_max - shade) / (shade_max - shade_min) : 1.0;
    // direct normal S = SOLR (1 - d) / cos(z) (at most 1367 W/m2), scattered SOLR d, both
    // x (1 - shade/100); sky sigma T_sky^4. The beam itself is bounded by the solar constant;
    // NicheMapR (SOLAR.f) bounds SOLR (1 - shade/100) / cos(z) and then takes out d, which differs
    // only when the sun is low enough for SOLR / cos(z) to exceed 1367 W/m2
    const f64 zenith = minimum(climate->zenith_deg.numbers[hour], 90.0);
    const f64 cos_zenith = cos(zenith * pi / 180.0);
    const f64 solar = climate->solar_global_W_m2.numbers[hour];
    const f64 direct_normal =
        zenith < 90.0 && cos_zenith > 0.0 ? solar * (1.0 - climate->diffuse_fraction) / cos_zenith : 0.0;
    const f64 open_sky = 1.0 - shade / 100.0;
    const SurfaceWeather *open = &climate->open, *shaded = &climate->shaded;
    const SoilProfile *open_soil = &climate->open_soil, *shaded_soil = &climate->shaded_soil;

    conditions->time_s = (f64)hour * seconds_per_hour;
    conditions->temperature_air_C = mix_shade(weight, hour, &open->temperature_air_C, &shaded->temperature_air_C);
    // at most saturation (a microclimate's 100% may come a hair above it)
    conditions->humidity_air_percent = minimum(
        maximum(mix_shade(weight, hour, &open->humidity_air_percent, &shaded->humidity_air_percent), 0.0), 100.0);
    conditions->wind_speed_m_s = maximum(mix_shade(weight, hour, &open->wind_speed_m_s, &shaded->wind_speed_m_s), 0.01);
    conditions->temperature_substrate_C =
        mix_soil_shade(weight, substrate_depth_index, hour, &open_soil->temperature_C, &shaded_soil->temperature_C);
    // the ground radiates from its surface, whatever the node it conducts through (as NicheMapR)
    conditions->temperature_ground_C =
        mix_soil_shade(weight, 0, hour, &open_soil->temperature_C, &shaded_soil->temperature_C);
    conditions->pressure_Pa = climate->pressure_Pa;
    conditions->solar_direct_W_m2 = minimum(direct_normal, 1367.0) * open_sky;
    conditions->solar_scattered_W_m2 = solar * climate->diffuse_fraction * open_sky;
    conditions->zenith_deg = zenith;
    conditions->longwave_sky_W_m2 =
        emitted_longwave_W_m2(1.0, mix_shade(weight, hour, &open->temperature_sky_C, &shaded->temperature_sky_C));
    conditions->ground_reflectivity = climate->ground_reflectivity;
    if (has_depth_values(&open_soil->water_potential_J_kg))
    {
        conditions->soil_water_potential_J_kg = mix_soil_shade(
            weight, substrate_depth_index, hour, &open_soil->water_potential_J_kg, &shaded_soil->water_potential_J_kg);
    }
    if (has_depth_values(&open_soil->thermal_conductivity_W_m_K))
    {
        conditions->substrate_conductivity_W_m_K =
            mix_soil_shade(weight, substrate_depth_index, hour, &open_soil->thermal_conductivity_W_m_K,
                           &shaded_soil->thermal_conductivity_W_m_K);
    }
    soil_hydraulics_at(conditions, &climate->campbell_soil, substrate_depth_index);
    take_value(&conditions->rainfall_mm, &climate->rainfall_mm, hour);
    take_value(&conditions->dew_mm_h, &climate->dew_mm_h, hour);
    take_value(&conditions->drinking_water_available, &climate->drinking_water_available, hour);
}

// a retreat: the soil around it is the air, the ground and the sky; still air, no sun
static void retreat_conditions(Conditions *conditions, const Microclimate *climate, u64 hour, u64 depth_index,
                               bool shaded_ground)
{
    const SoilProfile *soil = soil_under(climate, shaded_ground);
    const f64 temperature = depth_value(&soil->temperature_C, depth_index, hour);
    const f64 soil_radiation = emitted_longwave_W_m2(1.0, temperature);
    const f64 humidity = has_depth_values(&soil->humidity_air_percent)
                             ? minimum(maximum(depth_value(&soil->humidity_air_percent, depth_index, hour), 0.0), 100.0)
                             : 100.0;
    conditions->time_s = (f64)hour * seconds_per_hour;
    conditions->temperature_air_C = temperature;
    conditions->humidity_air_percent = humidity;
    conditions->wind_speed_m_s = 0.01; // still air (the surface minimum)
    conditions->temperature_substrate_C = temperature;
    conditions->pressure_Pa = climate->pressure_Pa;
    conditions->solar_direct_W_m2 = 0.0;
    conditions->solar_scattered_W_m2 = 0.0;
    conditions->zenith_deg = 90.0;
    conditions->longwave_sky_W_m2 = soil_radiation; // enclosed by soil
    conditions->longwave_ground_W_m2 = soil_radiation;
    conditions->ground_reflectivity = climate->ground_reflectivity;
    if (has_depth_values(&soil->water_potential_J_kg))
    {
        conditions->soil_water_potential_J_kg = depth_value(&soil->water_potential_J_kg, depth_index, hour);
    }
    if (has_depth_values(&soil->thermal_conductivity_W_m_K))
    {
        conditions->substrate_conductivity_W_m_K = depth_value(&soil->thermal_conductivity_W_m_K, depth_index, hour);
    }
    soil_hydraulics_at(conditions, &climate->campbell_soil, depth_index);
}

// linear between the profile points, at depth fractions j / (n - 1)
static f64 water_temperature_C(const Microclimate *climate, u64 hour, f64 depth_fraction)
{
    const DepthTable *points = &climate->temperature_water_profile_C;
    const u64 point_count = points->depth_count;
    if (point_count == 1)
    {
        return depth_value(points, 0, hour);
    }
    const f64 position = minimum(maximum(depth_fraction, 0.0), 1.0) * (f64)(point_count - 1);
    const u64 lower_point = minimum((u64)position, point_count - 2);
    const f64 weight = position - (f64)lower_point;
    return (1.0 - weight) * depth_value(points, lower_point, hour) +
           weight * depth_value(points, lower_point + 1, hour);
}

// the water at a depth: the air above is the surface at minimum shade; the water is the ground
static void water_conditions(Conditions *conditions, const Microclimate *climate, u64 hour, f64 depth_fraction,
                             WaterProperties water_properties)
{
    // a place in water is only made where the pond has a temperature every hour (microclimate_from_values,
    // place_microhabitat, behaviour)
    assert(climate->temperature_water_profile_C.depth_count > 0 &&
           climate->temperature_water_profile_C.hour_count == climate_hour_count(climate));
    const f64 water = water_temperature_C(climate, hour, depth_fraction);
    surface_conditions(conditions, climate, hour, climate->shade_min_percent.numbers[hour], 0);
    conditions->temperature_substrate_C = water;
    conditions->temperature_ground_C = NAN;      // the ground is the water
    conditions->soil_water_potential_J_kg = 0.0; // free water
    // around the skin: its uptake is limited by the skin alone, at once (Eq. 2 with k_soil
    // unlimited and D = 0, the equilibrium flux), not by the hydraulics of a soil
    conditions->soil_conductivity_kg_s_per_m3 = INFINITY;
    conditions->soil_diffusivity_m2_s = 0.0;
    conditions->substrate_conductivity_W_m_K = liquid_water(water_properties, water).conductivity_W_m_K;
    conditions->temperature_water_C = water;
    conditions->water_depth_fraction = depth_fraction;
    // z = d D, D the pond depth of the hour
    if (climate->water_depth_cm.count > 0)
    {
        conditions->submersion_depth_m = depth_fraction * climate->water_depth_cm.numbers[hour] / 100.0;
    }
}

static void microclimate_conditions(Conditions *conditions, const Microclimate *climate,
                                    WaterProperties water_properties, const Place *place, u64 hour)
{
    switch (place->microhabitat.kind)
    {
        case MicrohabitatKind_surface:
        {
            surface_conditions(conditions, climate, hour, place->shade_percent, place->microhabitat.soil_depth_index);
            break;
        }
        case MicrohabitatKind_retreat:
        {
            retreat_conditions(conditions, climate, hour, place->microhabitat.soil_depth_index,
                               place->microhabitat.shaded_ground);
            break;
        }
        case MicrohabitatKind_water:
        {
            water_conditions(conditions, climate, hour, place->water_depth_fraction, water_properties);
            break;
        }
        case MicrohabitatKind_count:
        {
            assert(false && "not a microhabitat");
            break;
        }
    }
    // the food of everywhere and of each kind of place, as a table gives them (a kind takes only its
    // own: food_density; in water, not the surface's above), for the plans of every kind
    take_value(&conditions->deb_X, &climate->deb_X, hour);
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        take_value(&(conditions->*deb_X_of_kind_conditions[kind]), &climate->deb_X_by_kind[kind], hour);
    }
    take_value(&conditions->day_of_year, &climate->day_of_year, hour);
    take_value(&conditions->hour, &climate->hour, hour);
    take_value(&conditions->date_s, &climate->date_s, hour);
}

static NamedColumns place_environment(const Microclimate *climate, const Place *place, OnDryPond on_dry_pond,
                                      bool enters_water_under_ice, WaterProperties water_properties, Arena *arena)
{
    if (place->microhabitat.kind == MicrohabitatKind_surface)
    {
        check_shade(climate, place->shade_percent);
    }
    if (failed())
    {
        return {};
    }
    // every hour from missing conditions: the columns the microclimate gives are those with a value
    u64 hours = climate_hour_count(climate);
    Conditions *rows = push_array(arena, Conditions, hours);
    const Conditions none_given = missing_conditions();
    Place dry_bed = {}; // its shade within each hour's limits, as in the run (shade_of_hour)
    dry_bed.microhabitat.kind = MicrohabitatKind_surface;
    dry_bed.shade_percent = place->shade_percent;
    bool on_bed = false;
    for (u64 i = 0; i < hours; ++i)
    {
        const bool dry = place->microhabitat.kind == MicrohabitatKind_water && !pond_has_water(climate, i);
        if (dry && on_dry_pond == OnDryPond_stop)
        {
            hours = i + 1; // the run stops at this hour: its last row, in the water
        }
        // on the bed while dry, and while the refilled pond is under ice it does not enter (settle_choice)
        on_bed = on_dry_pond == OnDryPond_surface &&
                 (dry || (on_bed && pond_is_iced(climate, i) && !enters_water_under_ice));
        rows[i] = none_given;
        microclimate_conditions(&rows[i], climate, water_properties, on_bed ? &dry_bed : place, i);
    }
    return columns_with_values(rows, hours, arena);
}

static Habitat make_habitat(const Microclimate *microclimate, WaterProperties water_properties, Arena *arena)
{
    Habitat habitat = {microclimate, water_properties, {}, {}};
    const u64 hours = climate_hour_count(microclimate);
    f64 *times = push_array(arena, f64, hours);
    for (u64 i = 0; i < hours; ++i)
    {
        times[i] = (f64)i * seconds_per_hour;
    }
    habitat.times_s.numbers = times;
    habitat.times_s.count = hours;
    return habitat;
}

// The conditions of a place at an hour of the habitat.
static Conditions conditions_of_place(const Habitat *habitat, const Place *place, u64 hour)
{
    // from the defaults: what the microclimate writes is a number (microclimate_from_values; the
    // food may be infinite), or NaN where the default is NaN, so no default needs filling in again
    Conditions conditions = default_conditions();
    microclimate_conditions(&conditions, habitat->microclimate, habitat->water_properties, place, hour);
    if (!check_conditions(&conditions)) // the microclimate's values as they reach the animal
    {
        add_to_error(" (in hour %s of the microclimate)", count_text(hour + 1).chars);
    }
    if (habitat->drinking_surface.count > 0)
    {
        const MicrohabitatKind kind = place->microhabitat.kind;
        conditions.drinking_water_available = drinking_water_in(kind, habitat->drinking_surface.numbers[hour]);
    }
    return conditions;
}

static const Conditions *cached_conditions(const Habitat *habitat, ConditionsCache *cache, const Place *place, u64 hour)
{
    const u64 kept = cache->count;
    // the conditions found last first (a place-hour is kept once, so the order does not change the result)
    if (kept > 0 && cache->hours[cache->last] == hour && same_place(&cache->places[cache->last], place))
    {
        return &cache->conditions[cache->last];
    }
    const u64 *hours = cache->hours;
    for (u64 i = 0; i < kept; ++i)
    {
        if (hours[i] == hour && same_place(&cache->places[i], place))
        {
            cache->last = i;
            return &cache->conditions[i];
        }
    }
    const u64 most_kept = array_count(cache->hours);
    u64 slot = kept;
    if (kept < most_kept)
    {
        cache->count = kept + 1;
    }
    else
    {
        slot = cache->next;
        cache->next = (cache->next + 1) % most_kept;
    }
    cache->hours[slot] = hour;
    cache->places[slot] = *place;
    cache->conditions[slot] = conditions_of_place(habitat, place, hour);
    cache->last = slot;
    return &cache->conditions[slot];
}

static Conditions conditions_at(const Habitat *habitat, ConditionsCache *cache, const Place *place, f64 time_s)
{
    const TimeInterval interval = find_time_interval(&habitat->times_s, time_s, &cache->time_hint);
    if (!interval.between)
    {
        return *cached_conditions(habitat, cache, place, interval.upper);
    }
    // copied: the second lookup can evict it
    const Conditions start = *cached_conditions(habitat, cache, place, interval.upper - 1);
    return interpolate_conditions(&start, cached_conditions(habitat, cache, place, interval.upper), time_s);
}

static f64 food_density(const Parameters *pars, const Conditions *conditions, MicrohabitatKind kind)
{
    const f64 kind_hourly = conditions->*deb_X_of_kind_conditions[kind];
    if (!isnan(kind_hourly))
    {
        return kind_hourly;
    }
    const f64 kind_parameter = pars->*deb_X_of_kind[kind];
    if (!isnan(kind_parameter))
    {
        return kind_parameter;
    }
    return row_or_default(conditions->deb_X, pars->deb_X);
}

// the hour of the microclimate at a day of the year and an hour of the day
static u64 hour_at(const Microclimate *climate, f64 day_of_year, f64 hour)
{
    if (climate->day_of_year.count == 0 || climate->hour.count == 0)
    {
        fail("the microclimate has no day_of_year and hour to find the hour in");
        return 0;
    }
    u64 found = 0, found_count = 0;
    for (u64 i = 0; i < climate_hour_count(climate); ++i)
    {
        if (climate->day_of_year.numbers[i] == day_of_year && climate->hour.numbers[i] == hour)
        {
            found = found_count++ == 0 ? i : found;
        }
    }
    if (found_count != 1)
    {
        fail(found_count == 0 ? "no hour of the microclimate at day_of_year %g and hour %g"
                              : "day_of_year %g and hour %g are in the microclimate more than once (several years): "
                                "explain a year's microclimate",
             day_of_year, hour);
    }
    return found;
}

static ActivePeriod period_of_hour(const Microclimate *climate, u64 hour)
{
    if (climate->solar_global_W_m2.numbers[hour] <= 0.0)
    {
        return ActivePeriod_night;
    }
    if (climate->zenith_deg.numbers[hour] >= 90.0)
    {
        return ActivePeriod_twilight;
    }
    return ActivePeriod_day;
}
