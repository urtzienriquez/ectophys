#include "microhabitats.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string>
#include <string.h>
#include <vector>

#include "../core/numbers.h"
#include "../physics/air_properties.h"
#include "../physics/constants.h"
#include "../physics/powers.h"
#include "../physics/water_properties.h"

// black-body radiation, sigma T^4 (W/m2)
static f64 blackbody_W_m2(f64 temperature_C)
{
    return stefan_boltzmann_constant * fourth_power(temperature_C + kelvin_offset);
}

static bool has(const std::vector<f64> *values)
{
    return !values->empty();
}
static bool has(const NodeTable *table, u64 node)
{
    return node < table->nodes && table->hours > 0;
}

// the soil of a retreat; one under shaded ground exists only with a microclimate run with
// shade, which the retreat's maker checks (shaded_ground_available)
static const SoilProfile *soil_under(const Microclimate *climate, bool shaded_ground)
{
    if (!shaded_ground)
        return &climate->open_soil;
    assert(climate->shaded_soil.temperature_C.nodes > 0);
    return &climate->shaded_soil;
}

// whether a retreat under shaded ground can be made: an error if not
static bool shaded_ground_available(const Microclimate *climate)
{
    if (climate->shaded_soil.temperature_C.nodes == 0)
    {
        fail("a retreat under shaded ground needs a microclimate run with shade");
        return false;
    }
    return true;
}

static MicrohabitatKind microhabitat_kind(const char *name_text)
{
    const std::string name = name_text;
    if (name == "surface")
        return MicrohabitatKind_surface;
    if (name == "water")
        return MicrohabitatKind_water;
    if (name.compare(0, 8, "retreat_") == 0)
        return MicrohabitatKind_retreat;
    fail("microhabitat must be surface, water, retreat_open_<depth>cm or retreat_shade_<depth>cm, not %s",
         name.c_str());
    return {};
}

static u64 soil_node_at(const Microclimate *climate, f64 depth_cm, const char *what_text)
{
    const std::string what = what_text;
    for (u64 node = 0; node < climate->depths_cm.size(); ++node)
    {
        if (fabs(climate->depths_cm[node] - depth_cm) < 1e-9)
            return node;
    }
    // the depths as a reader writes them (2.5, not 2.500000: %g)
    std::string nodes;
    for (u64 node = 0; node < climate->depths_cm.size(); ++node)
    {
        char depth[32];
        snprintf(depth, sizeof(depth), "%s%g", node ? ", " : "", climate->depths_cm[node]);
        nodes += depth;
    }
    fail("%s: no soil node at %g cm; the microclimate's nodes are at %s cm (DEP of the micro output)", what.c_str(),
         depth_cm, nodes.c_str());
    return {};
}

static std::vector<f64> soil_depths_below_surface(const Microclimate *climate)
{
    std::vector<f64> depths;
    for (f64 depth : climate->depths_cm)
    {
        if (depth > 0.0)
            depths.push_back(depth);
    }
    return depths;
}

static Microhabitat parse_microhabitat(const char *name_text, const Microclimate *climate, u64 surface_node)
{
    const std::string name = name_text;
    Microhabitat place = {};
    if (name == "surface")
    {
        if (surface_node > 0 && surface_node >= climate->open_soil.temperature_C.nodes)
        {
            fail("substrate_soil_node must be a soil node of the microclimate (1 to %llu)",
                 (unsigned long long)climate->open_soil.temperature_C.nodes);
            return {};
        }
        place.kind = MicrohabitatKind_surface;
        place.node = surface_node;
        return place;
    }
    if (name == "water")
    {
        if (!climate_has_water(climate))
        {
            fail("microhabitat water needs the water temperature in the microclimate");
            return {};
        }
        place.kind = MicrohabitatKind_water;
        place.node = 0;
        return place;
    }
    const std::string open = "retreat_open_", shade = "retreat_shade_";
    const bool is_open = name.compare(0, open.size(), open) == 0;
    const bool is_shade = name.compare(0, shade.size(), shade) == 0;
    const u64 length = name.size();
    const u64 start = is_open ? open.size() : shade.size();
    f64 depth = 0.0;
    u64 used = 0;
    const std::string depth_text =
        (is_open || is_shade) && length > 2 + start ? name.substr(start, length - 2 - start) : "";
    if ((is_open || is_shade) && length > 2 && name.compare(length - 2, 2, "cm") == 0 &&
        read_number(depth_text.c_str(), &depth, &used) && used == depth_text.size())
    {
        place.kind = MicrohabitatKind_retreat;
        place.node = soil_node_at(climate, depth, ("microhabitat " + name).c_str());
        if (is_shade && !shaded_ground_available(climate))
            return {};
        place.shaded_ground = is_shade;
        return place;
    }
    fail("microhabitat must be surface, water, retreat_open_<depth>cm or retreat_shade_<depth>cm, not %s",
         name.c_str());
    return {};
}

// a variable at hour i between its values at the minimum and the maximum shade, with the weight
// of the minimum; without shaded values, the open one
static f64 mix(f64 weight, u64 i, const std::vector<f64> *open, const std::vector<f64> *shaded)
{
    return has(shaded) ? weight * (*open)[i] + (1.0 - weight) * (*shaded)[i] : (*open)[i];
}
static f64 mix_soil(f64 weight, u64 node, u64 i, const NodeTable *open, const NodeTable *shaded)
{
    return has(shaded, node) ? weight * node_value(open, node, i) + (1.0 - weight) * node_value(shaded, node, i)
                             : node_value(open, node, i);
}

static void check_shade(const Microclimate *m, f64 shade)
{
    f64 lowest = INFINITY, highest = -INFINITY;
    for (u64 i = 0; i < climate_hours(m); ++i)
    {
        lowest = minimum(lowest, m->shade_min_percent[i]);
        highest = maximum(highest, m->shade_max_percent[i]);
    }
    if (!(shade >= lowest - 1e-9 && shade <= highest + 1e-9))
    {
        fail("shade_percent must be between the microclimate's minimum and maximum shade (%g and %g%%), not %g", lowest,
             highest, shade);
    }
}

static EnvironmentRow surface_row(const Microclimate *m, u64 i, f64 shade_wanted, u64 node)
{
    // the nearest shade the hour has: a shade chosen in another hour (the shade limits can
    // change from day to day) or one beyond the limits of a few hours
    const f64 shade_min = m->shade_min_percent[i], shade_max = m->shade_max_percent[i];
    const f64 shade = minimum(maximum(shade_wanted, shade_min), shade_max);
    // weight of the minimum-shade outputs: w = (s_max - s) / (s_max - s_min); every
    // variable x is interpolated linearly, x = w x_open + (1 - w) x_shaded (as NicheMapR's
    // ectotherm model does)
    const f64 weight = shade_max > shade_min ? (shade_max - shade) / (shade_max - shade_min) : 1.0;
    // global radiation split into the direct beam on a surface normal to the sun,
    // S = SOLR (1 - d) / cos(z) (at most 1367 W/m2, zero with the sun at or below the
    // horizon), and scattered skylight, s = SOLR d; both reduced by the shade, x (1 - s/100);
    // the sky radiates as a black body at the sky temperature, sigma T_sky^4
    const f64 zenith = minimum(m->zenith_deg[i], 90.0);
    const f64 cos_zenith = cos(zenith * pi / 180.0);
    const f64 solar = m->solar_global_W_m2[i];
    const f64 direct_normal =
        zenith < 90.0 && cos_zenith > 0.0 ? solar * (1.0 - m->diffuse_fraction) / cos_zenith : 0.0;
    const f64 open_sky = 1.0 - shade / 100.0;

    EnvironmentRow row = {
        {COLUMN(time_s), (f64)i * 3600.0},
        {COLUMN(temperature_air_C), mix(weight, i, &m->open.temperature_air_C, &m->shaded.temperature_air_C)},
        {COLUMN(humidity_air_percent),
         minimum(maximum(mix(weight, i, &m->open.humidity_air_percent, &m->shaded.humidity_air_percent), 0.0), 100.0)},
        {COLUMN(wind_speed_m_s), maximum(mix(weight, i, &m->open.wind_speed_m_s, &m->shaded.wind_speed_m_s), 0.01)},
        {COLUMN(temperature_substrate_C),
         mix_soil(weight, node, i, &m->open_soil.temperature_C, &m->shaded_soil.temperature_C)},
        {COLUMN(pressure_Pa), pressure_at_elevation(m->elevation_m)},
        {COLUMN(solar_direct_W_m2), minimum(direct_normal, 1367.0) * open_sky},
        {COLUMN(solar_scattered_W_m2), solar * m->diffuse_fraction * open_sky},
        {COLUMN(zenith_deg), zenith},
        {COLUMN(longwave_sky_W_m2),
         blackbody_W_m2(mix(weight, i, &m->open.temperature_sky_C, &m->shaded.temperature_sky_C))},
        {COLUMN(ground_reflectivity), m->ground_reflectivity}};
    if (has(&m->open_soil.water_potential_J_kg, node))
    {
        row.push_back({COLUMN(soil_water_potential_J_kg), mix_soil(weight, node, i, &m->open_soil.water_potential_J_kg,
                                                                   &m->shaded_soil.water_potential_J_kg)});
    }
    if (has(&m->open_soil.thermal_conductivity_W_m_K, node))
    {
        row.push_back(
            {COLUMN(substrate_conductivity_W_m_K), mix_soil(weight, node, i, &m->open_soil.thermal_conductivity_W_m_K,
                                                            &m->shaded_soil.thermal_conductivity_W_m_K)});
    }
    if (has(&m->deb_X_surface))
        row.push_back({COLUMN(deb_X), m->deb_X_surface[i]});
    if (has(&m->rainfall_mm))
        row.push_back({COLUMN(rainfall_mm), m->rainfall_mm[i]});
    if (has(&m->dew_mm_h))
        row.push_back({COLUMN(dew_mm_h), m->dew_mm_h[i]});
    if (has(&m->drinking_water_available))
        row.push_back({COLUMN(drinking_water_available), m->drinking_water_available[i]});
    return row;
}

static EnvironmentRow retreat_row(const Microclimate *m, u64 i, u64 node, bool shaded_ground)
{
    const SoilProfile &soil = *soil_under(m, shaded_ground);
    const f64 temperature = node_value(&soil.temperature_C, node, i);
    const f64 soil_radiation = blackbody_W_m2(temperature);
    const f64 humidity = has(&soil.air_humidity_percent, node)
                             ? minimum(maximum(node_value(&soil.air_humidity_percent, node, i), 0.0), 100.0)
                             : 100.0;
    EnvironmentRow row = {{COLUMN(time_s), (f64)i * 3600.0},
                          {COLUMN(temperature_air_C), temperature},
                          {COLUMN(humidity_air_percent), humidity},
                          {COLUMN(wind_speed_m_s), 0.01}, // still air (the minimum wind speed at the surface)
                          {COLUMN(temperature_substrate_C), temperature},
                          {COLUMN(pressure_Pa), pressure_at_elevation(m->elevation_m)},
                          {COLUMN(solar_direct_W_m2), 0.0},
                          {COLUMN(solar_scattered_W_m2), 0.0},
                          {COLUMN(zenith_deg), 90.0},
                          {COLUMN(longwave_sky_W_m2), soil_radiation}, // enclosed by soil at its temperature
                          {COLUMN(longwave_ground_W_m2), soil_radiation},
                          {COLUMN(ground_reflectivity), m->ground_reflectivity}};
    if (has(&soil.water_potential_J_kg, node))
    {
        row.push_back({COLUMN(soil_water_potential_J_kg), node_value(&soil.water_potential_J_kg, node, i)});
    }
    if (has(&soil.thermal_conductivity_W_m_K, node))
    {
        row.push_back({COLUMN(substrate_conductivity_W_m_K), node_value(&soil.thermal_conductivity_W_m_K, node, i)});
    }
    if (has(&m->deb_X_retreat))
        row.push_back({COLUMN(deb_X), m->deb_X_retreat[i]});
    return row;
}

// linear between the points of the profile, at depth fractions j / (n - 1)
static f64 water_temperature_C(const Microclimate *m, u64 i, f64 d)
{
    const NodeTable *points = &m->temperature_water_profile_C;
    const u64 n = points->nodes;
    if (n == 1)
        return node_value(points, 0, i);
    const f64 position = minimum(maximum(d, 0.0), 1.0) * (f64)(n - 1);
    const u64 j = minimum((u64)position, n - 2);
    const f64 w = position - (f64)j;
    return (1.0 - w) * node_value(points, j, i) + w * node_value(points, j + 1, i);
}

static EnvironmentRow water_row(const Microclimate *m, u64 i, f64 depth_fraction, const PondWater *pond)
{
    if (m->temperature_water_profile_C.nodes == 0 || m->temperature_water_profile_C.hours != climate_hours(m))
    {
        fail("the microclimate has no water temperature for every hour");
        return {};
    }
    const f64 water = water_temperature_C(m, i, depth_fraction);
    // the water as the substrate: its conductivity at its temperature (water_properties.h)
    const f64 water_conductivity = liquid_water(pond->properties, water).conductivity_W_m_K;
    // above the water: the air, sky and sun of the surface at minimum shade
    EnvironmentRow row = surface_row(m, i, m->shade_min_percent[i], 0);
    for (RowValue &value : row)
    {
        if (value.member == &Conditions::temperature_substrate_C)
            value.value = water; // the bottom and the water around
        if (value.member == &Conditions::soil_water_potential_J_kg)
            value.value = 0.0; // free water
        if (value.member == &Conditions::substrate_conductivity_W_m_K)
            value.value = water_conductivity;
    }
    bool has_potential = false, has_conductivity = false;
    for (const RowValue &value : row)
    {
        has_potential = has_potential || value.member == &Conditions::soil_water_potential_J_kg;
        has_conductivity = has_conductivity || value.member == &Conditions::substrate_conductivity_W_m_K;
    }
    if (!has_potential)
        row.push_back({COLUMN(soil_water_potential_J_kg), 0.0});
    if (!has_conductivity)
        row.push_back({COLUMN(substrate_conductivity_W_m_K), water_conductivity});
    row.push_back({COLUMN(temperature_water_C), water});
    row.push_back({COLUMN(water_depth_fraction), depth_fraction});
    // the depth below the surface, z = d D (D the pond depth of the hour; not known without it)
    if (has(&m->water_depth_cm))
        row.push_back({COLUMN(submersion_depth_m), depth_fraction * m->water_depth_cm[i] / 100.0});
    // the food of the water, not that of the surface above it
    for (RowValue &value : row)
    {
        if (value.member == &Conditions::deb_X)
            value.value = NAN;
    }
    if (has(&m->deb_X_water))
    {
        bool replaced = false;
        for (RowValue &value : row)
        {
            if (value.member == &Conditions::deb_X)
            {
                value.value = m->deb_X_water[i];
                replaced = true;
            }
        }
        if (!replaced)
            row.push_back({COLUMN(deb_X), m->deb_X_water[i]});
    }
    return row;
}

static EnvironmentRow place_row(const Microclimate *m, const Microhabitat *place, f64 position, u64 i,
                                const PondWater *water)
{
    EnvironmentRow row;
    switch (place->kind)
    {
        case MicrohabitatKind_surface:
            row = surface_row(m, i, position, place->node);
            break;
        case MicrohabitatKind_retreat:
            row = retreat_row(m, i, place->node, place->shaded_ground);
            break;
        case MicrohabitatKind_water:
            row = water_row(m, i, position, water);
            break;
        case MicrohabitatKind_count: // the count, not a value
            break;
    }
    // the day of the year, in every place
    if (has(&m->day_of_year))
        row.push_back({"doy", &Conditions::day_of_year, m->day_of_year[i]});
    return row;
}

inline std::vector<NamedColumn> microhabitat_environment(const Microclimate *climate, const Microhabitat *place,
                                                         f64 shade_percent, f64 depth_fraction, const PondWater *water)
{
    std::vector<NamedColumn> columns;
    if (place->kind == MicrohabitatKind_surface)
        check_shade(climate, shade_percent);
    if (failed())
        return {};
    const f64 position = place->kind == MicrohabitatKind_water ? depth_fraction : shade_percent;
    for (u64 i = 0; i < climate_hours(climate); ++i)
    {
        const EnvironmentRow row = place_row(climate, place, position, i, water);
        if (failed())
            return {};
        if (i == 0)
        {
            for (const RowValue &value : row)
                columns.push_back({value.name, {}});
        }
        for (u64 j = 0; j < row.size(); ++j)
            columns[j].values.push_back(row[j].value);
    }
    return columns;
}

static PlaceConditions make_place_conditions(const Microclimate *climate, const PondWater *water)
{
    PlaceConditions places = {climate, *water, {}, {}, WetGround_none};
    for (u64 i = 0; i < climate_hours(climate); ++i)
        places.times.push_back((f64)i * 3600.0);
    return places;
}

static Conditions hourly_row(const PlaceConditions *places, const Microhabitat *place, f64 position, u64 hour)
{
    const EnvironmentRow row = place_row(places->climate, place, position, hour, &places->water);
    Conditions c = conditions_from_row(&row);
    if (!places->drinking_surface.empty())
    {
        // the water to drink: that of the surface, free water in the water, none in a retreat
        c.drinking_water_available = place->kind == MicrohabitatKind_surface ? places->drinking_surface[hour]
                                     : place->kind == MicrohabitatKind_water ? 1.0
                                                                             : 0.0;
        // wet ground: in the hours with water at the surface the skin takes up free water there
        if (places->wet_ground == WetGround_water_available && place->kind == MicrohabitatKind_surface &&
            c.drinking_water_available > 0.0)
        {
            c.soil_water_potential_J_kg = 0.0;
        }
    }
    return c;
}

static bool same_key(const PlaceRows::Key *key, const Microhabitat *place, f64 position, u64 hour)
{
    return key->hour == hour && key->place.kind == place->kind && key->place.node == place->node &&
           key->place.shaded_ground == place->shaded_ground &&
           (place->kind == MicrohabitatKind_retreat || key->position == position);
}

// the row of a place and hour, from those kept (the 64 built last) or built now
static const Conditions *kept_row(const PlaceConditions *places, PlaceRows *rows, const Microhabitat *place,
                                  f64 position, u64 hour)
{
    const u64 kept = rows->keys.size();
    // the row found last first, then every row of the hour (a key is kept once: the order does
    // not change the row found)
    if (kept > 0 && same_key(&rows->keys[rows->last], place, position, hour))
        return &rows->rows[rows->last];
    const u64 *hours = rows->hours.data();
    for (u64 i = 0; i < kept; ++i)
    {
        if (hours[i] == hour && same_key(&rows->keys[i], place, position, hour))
        {
            rows->last = i;
            return &rows->rows[i];
        }
    }
    const u64 most_kept = 64;
    if (kept < most_kept)
    {
        if (kept == 0)
        {
            rows->hours.reserve(most_kept);
            rows->keys.reserve(most_kept); // the pointers returned stay valid while rows are added
            rows->rows.reserve(most_kept);
        }
        rows->hours.push_back(hour);
        rows->keys.push_back({*place, position, hour});
        rows->rows.push_back(hourly_row(places, place, position, hour));
        rows->last = kept;
        return &rows->rows.back();
    }
    // replaces the row kept longest
    const u64 slot = rows->next;
    rows->next = (rows->next + 1) % most_kept;
    rows->hours[slot] = hour;
    rows->keys[slot] = {*place, position, hour};
    rows->rows[slot] = hourly_row(places, place, position, hour);
    rows->last = slot;
    return &rows->rows[slot];
}

static Conditions conditions_at(const PlaceConditions *places, PlaceRows *rows, const Microhabitat *place, f64 position,
                                f64 time_s)
{
    const TimeInterval interval = find_time_interval(&places->times, time_s);
    if (interval.position != TimePosition_between)
        return *kept_row(places, rows, place, position, interval.upper);
    // (the first row is copied: the second can replace it among those kept)
    const Conditions start = *kept_row(places, rows, place, position, interval.upper - 1);
    return interpolate_conditions(&start, kept_row(places, rows, place, position, interval.upper), time_s);
}
