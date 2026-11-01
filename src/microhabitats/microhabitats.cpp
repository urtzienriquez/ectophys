#include "microhabitats.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "../physics/air_properties.h"
#include "../physics/constants.h"
#include "../physics/water_properties.h"

namespace ectophys
{

namespace
{

// black-body radiation, sigma T^4 (W/m2)
double blackbody_W_m2(double temperature_C)
{
    return stefan_boltzmann_constant * std::pow(temperature_C + kelvin_offset, 4.0);
}

bool has(const std::vector<double> *values)
{
    return !values->empty();
}
bool has(const std::vector<std::vector<double>> *values, size_t node)
{
    return node < values->size() && !(*values)[node].empty();
}

const SoilProfile *soil_under(const Microclimate *climate, bool shaded_ground)
{
    if (!shaded_ground)
        return &climate->open_soil;
    if (climate->shaded_soil.temperature_C.empty())
    {
        throw std::invalid_argument("a retreat under shaded ground needs a microclimate run with shade");
    }
    return &climate->shaded_soil;
}

} // namespace

MicrohabitatKind microhabitat_kind(const char *name_text)
{
    const std::string name = name_text;
    if (name == "surface")
        return MicrohabitatKind::surface;
    if (name == "water")
        return MicrohabitatKind::water;
    if (name.compare(0, 8, "retreat_") == 0)
        return MicrohabitatKind::retreat;
    throw std::invalid_argument("microhabitat must be surface, water, retreat_open_<depth>cm or "
                                "retreat_shade_<depth>cm, not " +
                                name);
}

size_t soil_node_at(const Microclimate *climate, double depth_cm, const char *what_text)
{
    const std::string what = what_text;
    for (size_t node = 0; node < climate->depths_cm.size(); ++node)
    {
        if (std::fabs(climate->depths_cm[node] - depth_cm) < 1e-9)
            return node;
    }
    // the depths as a reader writes them (2.5, not 2.500000)
    std::ostringstream message;
    message << what << ": no soil node at " << depth_cm << " cm; the microclimate's nodes are at ";
    for (size_t node = 0; node < climate->depths_cm.size(); ++node)
    {
        message << (node ? ", " : "") << climate->depths_cm[node];
    }
    message << " cm (DEP of the micro output)";
    throw std::invalid_argument(message.str());
}

std::vector<double> soil_depths_below_surface(const Microclimate *climate)
{
    std::vector<double> depths;
    for (double depth : climate->depths_cm)
    {
        if (depth > 0.0)
            depths.push_back(depth);
    }
    return depths;
}

Microhabitat parse_microhabitat(const char *name_text, const Microclimate *climate, size_t surface_node)
{
    const std::string name = name_text;
    Microhabitat place = {};
    if (name == "surface")
    {
        place.kind = MicrohabitatKind::surface;
        place.node = surface_node;
        return place;
    }
    if (name == "water")
    {
        if (!climate->has_water())
        {
            throw std::invalid_argument("microhabitat water needs the water temperature in the microclimate");
        }
        place.kind = MicrohabitatKind::water;
        place.node = 0;
        return place;
    }
    const std::string open = "retreat_open_", shade = "retreat_shade_";
    const bool is_open = name.compare(0, open.size(), open) == 0;
    const bool is_shade = name.compare(0, shade.size(), shade) == 0;
    const size_t length = name.size();
    if ((is_open || is_shade) && length > 2 && name.compare(length - 2, 2, "cm") == 0)
    {
        const size_t start = is_open ? open.size() : shade.size();
        const double depth = std::stod(name.substr(start, length - 2 - start));
        place.kind = MicrohabitatKind::retreat;
        place.node = soil_node_at(climate, depth, ("microhabitat " + name).c_str());
        place.shaded_ground = is_shade;
        return place;
    }
    throw std::invalid_argument("microhabitat must be surface, water, retreat_open_<depth>cm or "
                                "retreat_shade_<depth>cm, not " +
                                name);
}

EnvironmentRow surface_row(const Microclimate *m, size_t i, double shade, size_t node)
{
    const double minimum = m->shade_min_percent[i], maximum = m->shade_max_percent[i];
    if (shade < minimum - 1e-9 || shade > maximum + 1e-9)
    {
        throw std::invalid_argument("shade must be between the microclimate's minimum and maximum shade");
    }
    // weight of the minimum-shade outputs: w = (s_max - s) / (s_max - s_min); every
    // variable x is interpolated linearly, x = w x_open + (1 - w) x_shaded (as NicheMapR's
    // ectotherm model does)
    const double weight = maximum > minimum ? (maximum - shade) / (maximum - minimum) : 1.0;
    auto mix = [&](const std::vector<double> *open, const std::vector<double> *shaded)
    { return has(shaded) ? weight * (*open)[i] + (1.0 - weight) * (*shaded)[i] : (*open)[i]; };
    auto mix_soil = [&](const std::vector<std::vector<double>> *open, const std::vector<std::vector<double>> *shaded)
    { return has(shaded, node) ? weight * (*open)[node][i] + (1.0 - weight) * (*shaded)[node][i] : (*open)[node][i]; };
    // global radiation split into the direct beam on a surface normal to the sun,
    // S = SOLR (1 - d) / cos(z) (at most 1367 W/m2, zero with the sun at or below the
    // horizon), and scattered skylight, s = SOLR d; both reduced by the shade, x (1 - s/100);
    // the sky radiates as a black body at the sky temperature, sigma T_sky^4
    const double zenith = std::min(m->zenith_deg[i], 90.0);
    const double cos_zenith = std::cos(zenith * pi / 180.0);
    const double solar = m->solar_global_W_m2[i];
    const double direct_normal =
        zenith < 90.0 && cos_zenith > 0.0 ? solar * (1.0 - m->diffuse_fraction) / cos_zenith : 0.0;
    const double open_sky = 1.0 - shade / 100.0;

    EnvironmentRow row = {
        {"time_s", static_cast<double>(i) * 3600.0},
        {"temperature_air_C", mix(&m->open.temperature_air_C, &m->shaded.temperature_air_C)},
        {"humidity_air_percent",
         std::min(std::max(mix(&m->open.humidity_air_percent, &m->shaded.humidity_air_percent), 0.0), 100.0)},
        {"wind_speed_m_s", std::max(mix(&m->open.wind_speed_m_s, &m->shaded.wind_speed_m_s), 0.01)},
        {"temperature_substrate_C", mix_soil(&m->open_soil.temperature_C, &m->shaded_soil.temperature_C)},
        {"pressure_Pa", pressure_at_elevation(m->elevation_m)},
        {"solar_direct_W_m2", std::min(direct_normal, 1367.0) * open_sky},
        {"solar_scattered_W_m2", solar * m->diffuse_fraction * open_sky},
        {"zenith_deg", zenith},
        {"longwave_sky_W_m2", blackbody_W_m2(mix(&m->open.temperature_sky_C, &m->shaded.temperature_sky_C))},
        {"ground_reflectivity", m->ground_reflectivity}};
    if (has(&m->open_soil.water_potential_J_kg, node))
    {
        row.push_back({"soil_water_potential_J_kg",
                       mix_soil(&m->open_soil.water_potential_J_kg, &m->shaded_soil.water_potential_J_kg)});
    }
    if (has(&m->open_soil.thermal_conductivity_W_m_K, node))
    {
        row.push_back({"substrate_conductivity_W_m_K",
                       mix_soil(&m->open_soil.thermal_conductivity_W_m_K, &m->shaded_soil.thermal_conductivity_W_m_K)});
    }
    if (has(&m->deb_X_surface))
        row.push_back({"deb_X", m->deb_X_surface[i]});
    if (has(&m->rainfall_mm))
        row.push_back({"rainfall_mm", m->rainfall_mm[i]});
    if (has(&m->dew_mm_h))
        row.push_back({"dew_mm_h", m->dew_mm_h[i]});
    if (has(&m->drinking_water_available))
        row.push_back({"drinking_water_available", m->drinking_water_available[i]});
    return row;
}

EnvironmentRow retreat_row(const Microclimate *m, size_t i, size_t node, bool shaded_ground)
{
    const SoilProfile &soil = *soil_under(m, shaded_ground);
    const double temperature = soil.temperature_C[node][i];
    const double soil_radiation = blackbody_W_m2(temperature);
    const double humidity = has(&soil.air_humidity_percent, node)
                                ? std::min(std::max(soil.air_humidity_percent[node][i], 0.0), 100.0)
                                : 100.0;
    EnvironmentRow row = {{"time_s", static_cast<double>(i) * 3600.0},
                          {"temperature_air_C", temperature},
                          {"humidity_air_percent", humidity},
                          {"wind_speed_m_s", 0.01}, // still air (the minimum wind speed at the surface)
                          {"temperature_substrate_C", temperature},
                          {"pressure_Pa", pressure_at_elevation(m->elevation_m)},
                          {"solar_direct_W_m2", 0.0},
                          {"solar_scattered_W_m2", 0.0},
                          {"zenith_deg", 90.0},
                          {"longwave_sky_W_m2", soil_radiation}, // enclosed by soil at its temperature
                          {"longwave_ground_W_m2", soil_radiation},
                          {"ground_reflectivity", m->ground_reflectivity}};
    if (has(&soil.water_potential_J_kg, node))
    {
        row.push_back({"soil_water_potential_J_kg", soil.water_potential_J_kg[node][i]});
    }
    if (has(&soil.thermal_conductivity_W_m_K, node))
    {
        row.push_back({"substrate_conductivity_W_m_K", soil.thermal_conductivity_W_m_K[node][i]});
    }
    if (has(&m->deb_X_retreat))
        row.push_back({"deb_X", m->deb_X_retreat[i]});
    return row;
}

double water_temperature_C(const Microclimate *m, size_t i, double d, WaterProfile profile)
{
    if (!m->temperature_water_profile_C.empty())
    {
        // the profile of a pond model: linear between its points at fractions j / (n - 1)
        const std::vector<std::vector<double>> &points = m->temperature_water_profile_C;
        const size_t n = points.size();
        if (n == 1)
            return points[0][i];
        const double position = std::min(std::max(d, 0.0), 1.0) * static_cast<double>(n - 1);
        const size_t j = std::min(static_cast<size_t>(position), n - 2);
        const double w = position - static_cast<double>(j);
        return (1.0 - w) * points[j][i] + w * points[j + 1][i];
    }
    const double surface = m->temperature_water_surface_C[i], bottom = m->temperature_water_bottom_C[i];
    // water is densest at about 3.98 C (density about rho_max (1 - a (T - 3.98)^2)), so the
    // surface water is the denser when |T_surface - 3.98| < |T_bottom - 3.98|: then a pond
    // overturns, and "mixed" takes it uniform at the mean, (T_surface + T_bottom) / 2
    if (profile == WaterProfile::mixed && std::fabs(surface - 3.98) < std::fabs(bottom - 3.98))
    {
        return 0.5 * (surface + bottom);
    }
    // linear in the depth: T(d) = T_surface + d (T_bottom - T_surface)
    return surface + d * (bottom - surface);
}

EnvironmentRow water_row(const Microclimate *m, size_t i, double depth_fraction, const PondWater *pond)
{
    if (m->temperature_water_surface_C.size() != m->hours() || m->temperature_water_bottom_C.size() != m->hours())
    {
        throw std::invalid_argument("the microclimate has no water temperature for every hour");
    }
    const double water = water_temperature_C(m, i, depth_fraction, pond->profile);
    // the water as the substrate: its conductivity at its temperature (water_properties.h)
    const double water_conductivity = liquid_water(pond->properties, water).conductivity_W_m_K;
    // above the water: the air, sky and sun of the surface at minimum shade
    EnvironmentRow row = surface_row(m, i, m->shade_min_percent[i], 0);
    for (auto &value : row)
    {
        const std::string name = value.first;
        if (name == "temperature_substrate_C")
            value.second = water; // the bottom and the water around
        if (name == "soil_water_potential_J_kg")
            value.second = 0.0; // free water
        if (name == "substrate_conductivity_W_m_K")
            value.second = water_conductivity;
    }
    bool has_potential = false, has_conductivity = false;
    for (const auto &value : row)
    {
        has_potential = has_potential || std::string(value.first) == "soil_water_potential_J_kg";
        has_conductivity = has_conductivity || std::string(value.first) == "substrate_conductivity_W_m_K";
    }
    if (!has_potential)
        row.push_back({"soil_water_potential_J_kg", 0.0});
    if (!has_conductivity)
        row.push_back({"substrate_conductivity_W_m_K", water_conductivity});
    row.push_back({"temperature_water_C", water});
    row.push_back({"water_depth_fraction", depth_fraction});
    // the depth below the surface, z = d D (D the pond depth of the hour; not known without it)
    if (has(&m->water_depth_cm))
        row.push_back({"submersion_depth_m", depth_fraction * m->water_depth_cm[i] / 100.0});
    // the food of the water, not that of the surface above it
    for (auto &value : row)
    {
        if (std::string(value.first) == "deb_X")
            value.second = std::numeric_limits<double>::quiet_NaN();
    }
    if (has(&m->deb_X_water))
    {
        bool replaced = false;
        for (auto &value : row)
        {
            if (std::string(value.first) == "deb_X")
            {
                value.second = m->deb_X_water[i];
                replaced = true;
            }
        }
        if (!replaced)
            row.push_back({"deb_X", m->deb_X_water[i]});
    }
    return row;
}

static EnvironmentRow place_row(const Microclimate *m, const Microhabitat *place, double position, size_t i,
                                const PondWater *water)
{
    EnvironmentRow row;
    switch (place->kind)
    {
    case MicrohabitatKind::surface:
        row = surface_row(m, i, position, place->node);
        break;
    case MicrohabitatKind::retreat:
        row = retreat_row(m, i, place->node, place->shaded_ground);
        break;
    case MicrohabitatKind::water:
        row = water_row(m, i, position, water);
        break;
    }
    // the day of the year, in every place
    if (has(&m->day_of_year))
        row.push_back({"doy", m->day_of_year[i]});
    return row;
}

std::vector<std::pair<std::string, std::vector<double>>> microhabitat_environment(const Microclimate *climate,
                                                                                  const Microhabitat *place,
                                                                                  double shade_percent,
                                                                                  double depth_fraction,
                                                                                  const PondWater *water)
{
    std::vector<std::pair<std::string, std::vector<double>>> columns;
    const double position = place->kind == MicrohabitatKind::water ? depth_fraction : shade_percent;
    for (size_t i = 0; i < climate->hours(); ++i)
    {
        const EnvironmentRow row = place_row(climate, place, position, i, water);
        if (i == 0)
        {
            for (const auto &value : row)
                columns.push_back({value.first, {}});
        }
        for (size_t j = 0; j < row.size(); ++j)
            columns[j].second.push_back(row[j].second);
    }
    return columns;
}

PlaceConditions make_place_conditions(const Microclimate *climate, const PondWater *water)
{
    PlaceConditions places{*climate, *water, {}, {}, WetGround::none};
    for (size_t i = 0; i < climate->hours(); ++i)
        places.times.push_back(static_cast<double>(i) * 3600.0);
    return places;
}

Conditions hourly_row(const PlaceConditions *places, const Microhabitat *place, double position, size_t hour)
{
    const EnvironmentRow row = place_row(&places->climate, place, position, hour, &places->water);
    Conditions c = conditions_from_row(&row);
    if (!places->drinking_surface.empty())
    {
        // the water to drink: that of the surface, free water in the water, none in a retreat
        c.drinking_water_available = place->kind == MicrohabitatKind::surface ? places->drinking_surface[hour]
                                     : place->kind == MicrohabitatKind::water ? 1.0
                                                                             : 0.0;
        // wet ground: in the hours with water at the surface the skin takes up free water there
        if (places->wet_ground == WetGround::water_available && place->kind == MicrohabitatKind::surface &&
            c.drinking_water_available > 0.0)
        {
            c.soil_water_potential_J_kg = 0.0;
        }
    }
    return c;
}

namespace
{

// the row of a place and hour, from those kept (the 64 built last) or built now
const Conditions *kept_row(const PlaceConditions *places, PlaceRows *rows, const Microhabitat *place, double position,
                           size_t hour)
{
    auto same = [&](const PlaceRows::Kept *kept)
    {
        return kept->hour == hour && kept->place.kind == place->kind && kept->place.node == place->node &&
               kept->place.shaded_ground == place->shaded_ground &&
               (place->kind == MicrohabitatKind::retreat || kept->position == position);
    };
    for (const PlaceRows::Kept &kept : rows->kept)
    {
        if (same(&kept))
            return &kept.row;
    }
    const size_t most_kept = 64;
    PlaceRows::Kept fresh{*place, position, hour, hourly_row(places, place, position, hour)};
    if (rows->kept.size() < most_kept)
    {
        rows->kept.push_back(fresh);
        return &rows->kept.back().row;
    }
    // replaces the row kept longest
    PlaceRows::Kept &slot = rows->kept[rows->next];
    rows->next = (rows->next + 1) % most_kept;
    slot = fresh;
    return &slot.row;
}

} // namespace

Conditions conditions_at(const PlaceConditions *places, PlaceRows *rows, const Microhabitat *place, double position,
                         double time_s)
{
    const TimeInterval interval = find_time_interval(&places->times, time_s);
    if (interval.position != TimeInterval::Position::between)
        return *kept_row(places, rows, place, position, interval.upper);
    // (the first row is copied: the second can replace it among those kept)
    const Conditions start = *kept_row(places, rows, place, position, interval.upper - 1);
    return interpolate_conditions(&start, kept_row(places, rows, place, position, interval.upper), time_s);
}

} // namespace ectophys
