#include "microhabitats.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "../base/numbers.h"
#include "../physics/air_properties.h"
#include "../physics/constants.h"
#include "../physics/powers.h"
#include "../physics/water_properties.h"

// sigma T^4, W/m2
static f64 blackbody_W_m2(f64 temperature_C)
{
    return stefan_boltzmann_constant * fourth_power(temperature_C + kelvin_offset);
}

static bool has(const Numbers *values)
{
    return values->count > 0;
}
static bool has(const NodeTable *table, u64 node)
{
    return node < table->node_count && table->hour_count > 0;
}

// shaded soil exists only with a shade run (checked by shaded_ground_available)
static const SoilProfile *soil_under(const Microclimate *climate, bool shaded_ground)
{
    if (!shaded_ground)
        return &climate->open_soil;
    assert(climate->shaded_soil.temperature_C.node_count > 0);
    return &climate->shaded_soil;
}

static bool shaded_ground_available(const Microclimate *climate)
{
    if (climate->shaded_soil.temperature_C.node_count == 0)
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
    u64 used = 0;
    char depth_text[64] = {};
    if ((is_open || is_shade) && length > 2 + start && length - 2 - start < sizeof(depth_text))
        memcpy(depth_text, name + start, length - 2 - start);
    *shaded = is_shade;
    return (is_open || is_shade) && length > 2 && strcmp(name + length - 2, "cm") == 0 &&
           read_number(depth_text, depth, &used) && used == strlen(depth_text);
}

static MicrohabitatKind microhabitat_kind(const char *name)
{
    f64 depth = 0.0;
    bool shaded = false;
    if (same_text(name, "surface"))
        return MicrohabitatKind_surface;
    if (same_text(name, "water"))
        return MicrohabitatKind_water;
    if (parse_retreat_name(name, &depth, &shaded))
        return MicrohabitatKind_retreat;
    fail("microhabitat must be surface, water, retreat_open_<depth>cm or retreat_shade_<depth>cm, not %s", name);
    return {};
}

static u64 soil_node_at(const Microclimate *climate, f64 depth_cm, const char *what)
{
    for (u64 node = 0; node < climate->depths_cm.count; ++node)
    {
        if (fabs(climate->depths_cm.values[node] - depth_cm) < 1e-9)
            return node;
    }
    LongText nodes = {};
    u64 used = 0;
    for (u64 node = 0; node < climate->depths_cm.count && used < sizeof(nodes.chars); ++node)
        used += (u64)maximum(snprintf(nodes.chars + used, sizeof(nodes.chars) - used, "%s%g", node ? ", " : "",
                                      climate->depths_cm.values[node]),
                             0);
    fail("%s: no soil node at %g cm; the microclimate's nodes are at %s cm (DEP of the micro output)", what, depth_cm,
         nodes.chars);
    return {};
}

static u64 soil_depths_below_surface(const Microclimate *climate, f64 *depths, u64 most)
{
    u64 count = 0;
    for (u64 depth_index = 0; depth_index < climate->depths_cm.count && count < most; ++depth_index)
    {
        f64 depth = climate->depths_cm.values[depth_index];
        if (depth > 0.0)
            depths[count++] = depth;
    }
    return count;
}

static Microhabitat parse_microhabitat(const char *name, const Microclimate *climate, u64 surface_node)
{
    Microhabitat place = {};
    if (same_text(name, "surface"))
    {
        if (surface_node > 0 && surface_node >= climate->open_soil.temperature_C.node_count)
        {
            fail("substrate_soil_node must be a soil node of the microclimate (1 to %llu)",
                 (unsigned long long)climate->open_soil.temperature_C.node_count);
            return {};
        }
        place.kind = MicrohabitatKind_surface;
        place.soil_node = surface_node;
        return place;
    }
    if (same_text(name, "water"))
    {
        if (!climate_has_water(climate))
        {
            fail("microhabitat water needs the water temperature in the microclimate");
            return {};
        }
        place.kind = MicrohabitatKind_water;
        place.soil_node = 0;
        return place;
    }
    f64 depth = 0.0;
    bool is_shade = false;
    if (parse_retreat_name(name, &depth, &is_shade))
    {
        place.kind = MicrohabitatKind_retreat;
        char what[128];
        snprintf(what, sizeof(what), "microhabitat %s", name);
        place.soil_node = soil_node_at(climate, depth, what);
        if (is_shade && !shaded_ground_available(climate))
            return {};
        place.shaded_ground = is_shade;
        return place;
    }
    fail("microhabitat must be surface, water, retreat_open_<depth>cm or retreat_shade_<depth>cm, not %s", name);
    return {};
}

// weight: of the minimum-shade value; without shaded values, the open one
static f64 mix_shade(f64 weight, u64 i, const Numbers *open, const Numbers *shaded)
{
    return has(shaded) ? weight * open->values[i] + (1.0 - weight) * shaded->values[i] : open->values[i];
}
static f64 mix_soil_shade(f64 weight, u64 node, u64 i, const NodeTable *open, const NodeTable *shaded)
{
    return has(shaded, node) ? weight * node_value(open, node, i) + (1.0 - weight) * node_value(shaded, node, i)
                             : node_value(open, node, i);
}

static void check_shade(const Microclimate *climate, f64 shade)
{
    f64 lowest = INFINITY, highest = -INFINITY;
    for (u64 i = 0; i < climate_hour_count(climate); ++i)
    {
        lowest = minimum(lowest, climate->shade_min_percent.values[i]);
        highest = maximum(highest, climate->shade_max_percent.values[i]);
    }
    if (!(shade >= lowest - 1e-9 && shade <= highest + 1e-9))
    {
        fail("shade_percent must be between the microclimate's minimum and maximum shade (%g and %g%%), not %g", lowest,
             highest, shade);
    }
}

static EnvironmentRow surface_row(const Microclimate *climate, u64 i, f64 shade_wanted, u64 node)
{
    // the shade limits change from hour to hour: take the nearest this hour has
    const f64 shade_min = climate->shade_min_percent.values[i], shade_max = climate->shade_max_percent.values[i];
    const f64 shade = minimum(maximum(shade_wanted, shade_min), shade_max);
    // w = (s_max - s) / (s_max - s_min), x = w x_open + (1 - w) x_shaded (as NicheMapR's ectotherm)
    const f64 weight = shade_max > shade_min ? (shade_max - shade) / (shade_max - shade_min) : 1.0;
    // direct normal S = SOLR (1 - d) / cos(z) (at most 1367 W/m2), scattered SOLR d, both
    // x (1 - shade/100); sky sigma T_sky^4
    const f64 zenith = minimum(climate->zenith_deg.values[i], 90.0);
    const f64 cos_zenith = cos(zenith * pi / 180.0);
    const f64 solar = climate->solar_global_W_m2.values[i];
    const f64 direct_normal =
        zenith < 90.0 && cos_zenith > 0.0 ? solar * (1.0 - climate->diffuse_fraction) / cos_zenith : 0.0;
    const f64 open_sky = 1.0 - shade / 100.0;

    EnvironmentRow row = {};
    append_value(&row, {COLUMN(time_s), (f64)i * 3600.0});
    append_value(&row, {COLUMN(temperature_air_C),
                        mix_shade(weight, i, &climate->open.temperature_air_C, &climate->shaded.temperature_air_C)});
    append_value(
        &row, {COLUMN(humidity_air_percent), minimum(maximum(mix_shade(weight, i, &climate->open.humidity_air_percent,
                                                                       &climate->shaded.humidity_air_percent),
                                                             0.0),
                                                     100.0)});
    append_value(&row,
                 {COLUMN(wind_speed_m_s),
                  maximum(mix_shade(weight, i, &climate->open.wind_speed_m_s, &climate->shaded.wind_speed_m_s), 0.01)});
    append_value(&row,
                 {COLUMN(temperature_substrate_C), mix_soil_shade(weight, node, i, &climate->open_soil.temperature_C,
                                                                  &climate->shaded_soil.temperature_C)});
    append_value(&row, {COLUMN(pressure_Pa), pressure_at_elevation(climate->elevation_m)});
    append_value(&row, {COLUMN(solar_direct_W_m2), minimum(direct_normal, 1367.0) * open_sky});
    append_value(&row, {COLUMN(solar_scattered_W_m2), solar * climate->diffuse_fraction * open_sky});
    append_value(&row, {COLUMN(zenith_deg), zenith});
    append_value(&row, {COLUMN(longwave_sky_W_m2), blackbody_W_m2(mix_shade(weight, i, &climate->open.temperature_sky_C,
                                                                            &climate->shaded.temperature_sky_C))});
    append_value(&row, {COLUMN(ground_reflectivity), climate->ground_reflectivity});
    if (has(&climate->open_soil.water_potential_J_kg, node))
    {
        append_value(&row, {COLUMN(soil_water_potential_J_kg),
                            mix_soil_shade(weight, node, i, &climate->open_soil.water_potential_J_kg,
                                           &climate->shaded_soil.water_potential_J_kg)});
    }
    if (has(&climate->open_soil.thermal_conductivity_W_m_K, node))
    {
        append_value(&row, {COLUMN(substrate_conductivity_W_m_K),
                            mix_soil_shade(weight, node, i, &climate->open_soil.thermal_conductivity_W_m_K,
                                           &climate->shaded_soil.thermal_conductivity_W_m_K)});
    }
    if (has(&climate->deb_X_surface))
        append_value(&row, {COLUMN(deb_X), climate->deb_X_surface.values[i]});
    if (has(&climate->rainfall_mm))
        append_value(&row, {COLUMN(rainfall_mm), climate->rainfall_mm.values[i]});
    if (has(&climate->dew_mm_h))
        append_value(&row, {COLUMN(dew_mm_h), climate->dew_mm_h.values[i]});
    if (has(&climate->drinking_water_available))
        append_value(&row, {COLUMN(drinking_water_available), climate->drinking_water_available.values[i]});
    return row;
}

static EnvironmentRow retreat_row(const Microclimate *climate, u64 i, u64 node, bool shaded_ground)
{
    const SoilProfile *soil = soil_under(climate, shaded_ground);
    const f64 temperature = node_value(&soil->temperature_C, node, i);
    const f64 soil_radiation = blackbody_W_m2(temperature);
    const f64 humidity = has(&soil->humidity_air_percent, node)
                             ? minimum(maximum(node_value(&soil->humidity_air_percent, node, i), 0.0), 100.0)
                             : 100.0;
    EnvironmentRow row = {};
    append_value(&row, {COLUMN(time_s), (f64)i * 3600.0});
    append_value(&row, {COLUMN(temperature_air_C), temperature});
    append_value(&row, {COLUMN(humidity_air_percent), humidity});
    append_value(&row, {COLUMN(wind_speed_m_s), 0.01}); // still air (the surface minimum)
    append_value(&row, {COLUMN(temperature_substrate_C), temperature});
    append_value(&row, {COLUMN(pressure_Pa), pressure_at_elevation(climate->elevation_m)});
    append_value(&row, {COLUMN(solar_direct_W_m2), 0.0});
    append_value(&row, {COLUMN(solar_scattered_W_m2), 0.0});
    append_value(&row, {COLUMN(zenith_deg), 90.0});
    append_value(&row, {COLUMN(longwave_sky_W_m2), soil_radiation}); // enclosed by soil
    append_value(&row, {COLUMN(longwave_ground_W_m2), soil_radiation});
    append_value(&row, {COLUMN(ground_reflectivity), climate->ground_reflectivity});
    if (has(&soil->water_potential_J_kg, node))
    {
        append_value(&row, {COLUMN(soil_water_potential_J_kg), node_value(&soil->water_potential_J_kg, node, i)});
    }
    if (has(&soil->thermal_conductivity_W_m_K, node))
    {
        append_value(&row,
                     {COLUMN(substrate_conductivity_W_m_K), node_value(&soil->thermal_conductivity_W_m_K, node, i)});
    }
    if (has(&climate->deb_X_retreat))
        append_value(&row, {COLUMN(deb_X), climate->deb_X_retreat.values[i]});
    return row;
}

// linear between the profile points, at depth fractions j / (n - 1)
static f64 water_temperature_C(const Microclimate *climate, u64 i, f64 d)
{
    const NodeTable *points = &climate->temperature_water_profile_C;
    const u64 n = points->node_count;
    if (n == 1)
        return node_value(points, 0, i);
    const f64 position = minimum(maximum(d, 0.0), 1.0) * (f64)(n - 1);
    const u64 j = minimum((u64)position, n - 2);
    const f64 w = position - (f64)j;
    return (1.0 - w) * node_value(points, j, i) + w * node_value(points, j + 1, i);
}

static EnvironmentRow water_row(const Microclimate *climate, u64 i, f64 depth_fraction, const PondWater *pond)
{
    if (climate->temperature_water_profile_C.node_count == 0 ||
        climate->temperature_water_profile_C.hour_count != climate_hour_count(climate))
    {
        fail("the microclimate has no water temperature for every hour");
        return {};
    }
    const f64 water = water_temperature_C(climate, i, depth_fraction);
    const f64 water_conductivity = liquid_water(pond->properties, water).conductivity_W_m_K;
    // above the water: the surface at minimum shade
    EnvironmentRow row = surface_row(climate, i, climate->shade_min_percent.values[i], 0);
    for (u64 value_index = 0; value_index < row.count; ++value_index)
    {
        RowValue *entry = &row.values[value_index];
        if (entry->conditions_member == &Conditions::temperature_substrate_C)
            entry->value = water;
        if (entry->conditions_member == &Conditions::soil_water_potential_J_kg)
            entry->value = 0.0; // free water
        if (entry->conditions_member == &Conditions::substrate_conductivity_W_m_K)
            entry->value = water_conductivity;
    }
    bool has_potential = false, has_conductivity = false;
    for (u64 value_index = 0; value_index < row.count; ++value_index)
    {
        const RowValue *entry = &row.values[value_index];
        has_potential = has_potential || entry->conditions_member == &Conditions::soil_water_potential_J_kg;
        has_conductivity = has_conductivity || entry->conditions_member == &Conditions::substrate_conductivity_W_m_K;
    }
    if (!has_potential)
        append_value(&row, {COLUMN(soil_water_potential_J_kg), 0.0});
    if (!has_conductivity)
        append_value(&row, {COLUMN(substrate_conductivity_W_m_K), water_conductivity});
    append_value(&row, {COLUMN(temperature_water_C), water});
    append_value(&row, {COLUMN(water_depth_fraction), depth_fraction});
    // z = d D, D the pond depth of the hour
    if (has(&climate->water_depth_cm))
        append_value(&row, {COLUMN(submersion_depth_m), depth_fraction * climate->water_depth_cm.values[i] / 100.0});
    // the food of the water, not of the surface above
    for (u64 value_index = 0; value_index < row.count; ++value_index)
    {
        RowValue *entry = &row.values[value_index];
        if (entry->conditions_member == &Conditions::deb_X)
            entry->value = NAN;
    }
    if (has(&climate->deb_X_water))
    {
        bool replaced = false;
        for (u64 value_index = 0; value_index < row.count; ++value_index)
        {
            RowValue *entry = &row.values[value_index];
            if (entry->conditions_member == &Conditions::deb_X)
            {
                entry->value = climate->deb_X_water.values[i];
                replaced = true;
            }
        }
        if (!replaced)
            append_value(&row, {COLUMN(deb_X), climate->deb_X_water.values[i]});
    }
    return row;
}

static EnvironmentRow place_row(const Microclimate *climate, const Microhabitat *microhabitat, f64 position, u64 i,
                                const PondWater *water)
{
    EnvironmentRow row = {};
    switch (microhabitat->kind)
    {
        case MicrohabitatKind_surface:
            row = surface_row(climate, i, position, microhabitat->soil_node);
            break;
        case MicrohabitatKind_retreat:
            row = retreat_row(climate, i, microhabitat->soil_node, microhabitat->shaded_ground);
            break;
        case MicrohabitatKind_water:
            row = water_row(climate, i, position, water);
            break;
        case MicrohabitatKind_count:
            assert(false && "not a microhabitat");
            break;
    }
    if (has(&climate->day_of_year))
        append_value(&row, {"doy", &Conditions::day_of_year, climate->day_of_year.values[i]});
    return row;
}

inline NamedColumns microhabitat_environment(const Microclimate *climate, const Microhabitat *microhabitat,
                                             f64 shade_percent, f64 depth_fraction, const PondWater *water,
                                             Arena *arena)
{
    NamedColumns environment = {};
    if (microhabitat->kind == MicrohabitatKind_surface)
        check_shade(climate, shade_percent);
    if (microhabitat->kind == MicrohabitatKind_water && !(depth_fraction >= 0.0 && depth_fraction <= 1.0))
        fail("water_depth_fraction must be between 0 and 1: %g", depth_fraction);
    if (failed())
        return {};
    const f64 position = microhabitat->kind == MicrohabitatKind_water ? depth_fraction : shade_percent;
    for (u64 i = 0; i < climate_hour_count(climate); ++i)
    {
        const EnvironmentRow row = place_row(climate, microhabitat, position, i, water);
        if (failed())
            return {};
        if (i == 0)
        {
            for (u64 value_index = 0; value_index < row.count; ++value_index)
                named_column(&environment, row.values[value_index].name);
        }
        for (u64 j = 0; j < row.count; ++j)
            append(arena, &environment.columns[j].list, row.values[j].value);
    }
    return environment;
}

static PlaceConditions make_place_conditions(const Microclimate *climate, const PondWater *water, Arena *arena)
{
    PlaceConditions places = {climate, *water, {}, {}, WetGround_none};
    const u64 hours = climate_hour_count(climate);
    f64 *times = push_array(arena, f64, hours);
    for (u64 i = 0; i < hours; ++i)
        times[i] = (f64)i * 3600.0;
    places.times.values = times;
    places.times.count = hours;
    return places;
}

static Conditions conditions_of_hour(const PlaceConditions *places, const Microhabitat *microhabitat, f64 position,
                                     u64 hour)
{
    const EnvironmentRow row = place_row(places->climate, microhabitat, position, hour, &places->water);
    Conditions conditions = conditions_from_row(&row);
    if (places->drinking_surface.count > 0)
    {
        conditions.drinking_water_available = microhabitat->kind == MicrohabitatKind_surface
                                                  ? places->drinking_surface.values[hour]
                                              : microhabitat->kind == MicrohabitatKind_water ? 1.0
                                                                                             : 0.0;
        if (places->wet_ground == WetGround_water_available && microhabitat->kind == MicrohabitatKind_surface &&
            conditions.drinking_water_available > 0.0)
        {
            conditions.soil_water_potential_J_kg = 0.0;
        }
    }
    return conditions;
}

static bool same_key(const PlaceRowCache::Key *key, const Microhabitat *microhabitat, f64 position, u64 hour)
{
    return key->hour == hour && key->microhabitat.kind == microhabitat->kind &&
           key->microhabitat.soil_node == microhabitat->soil_node &&
           key->microhabitat.shaded_ground == microhabitat->shaded_ground &&
           (microhabitat->kind == MicrohabitatKind_retreat || key->position == position);
}

static const Conditions *cached_row(const PlaceConditions *places, PlaceRowCache *cache,
                                    const Microhabitat *microhabitat, f64 position, u64 hour)
{
    const u64 kept = cache->count;
    // the row found last first (a key is kept once, so the order does not change the result)
    if (kept > 0 && same_key(&cache->keys[cache->last], microhabitat, position, hour))
        return &cache->rows[cache->last];
    const u64 *hours = cache->hours;
    for (u64 i = 0; i < kept; ++i)
    {
        if (hours[i] == hour && same_key(&cache->keys[i], microhabitat, position, hour))
        {
            cache->last = i;
            return &cache->rows[i];
        }
    }
    const u64 most_kept = 64;
    if (kept < most_kept)
    {
        cache->hours[kept] = hour;
        cache->keys[kept] = {*microhabitat, position, hour};
        cache->rows[kept] = conditions_of_hour(places, microhabitat, position, hour);
        cache->count = kept + 1;
        cache->last = kept;
        return &cache->rows[kept];
    }
    const u64 slot = cache->next;
    cache->next = (cache->next + 1) % most_kept;
    cache->hours[slot] = hour;
    cache->keys[slot] = {*microhabitat, position, hour};
    cache->rows[slot] = conditions_of_hour(places, microhabitat, position, hour);
    cache->last = slot;
    return &cache->rows[slot];
}

static Conditions conditions_at(const PlaceConditions *places, PlaceRowCache *cache, const Microhabitat *microhabitat,
                                f64 position, f64 time_s)
{
    const TimeInterval interval = find_time_interval(&places->times, time_s);
    if (interval.position != TimePosition_between)
        return *cached_row(places, cache, microhabitat, position, interval.upper);
    // copied: the second lookup can evict it
    const Conditions start = *cached_row(places, cache, microhabitat, position, interval.upper - 1);
    return interpolate_conditions(&start, cached_row(places, cache, microhabitat, position, interval.upper), time_s);
}

static f64 food_density(const Parameters *pars, const Conditions *conditions, MicrohabitatKind kind)
{
    if (!isnan(conditions->deb_X))
        return conditions->deb_X;
    const f64 place = kind == MicrohabitatKind_surface   ? pars->deb_X_surface
                      : kind == MicrohabitatKind_retreat ? pars->deb_X_retreat
                                                         : pars->deb_X_water;
    return place >= 0.0 ? place : pars->deb_X;
}
