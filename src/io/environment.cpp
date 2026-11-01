#include "environment.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "../core/profiler.h"

namespace ectophys
{

namespace
{

const double missing = std::numeric_limits<double>::quiet_NaN();
const double infinity = std::numeric_limits<double>::infinity();

std::string clean(std::string text)
{
    text.erase(std::remove(text.begin(), text.end(), '"'), text.end());
    const size_t first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return "";
    const size_t last = text.find_last_not_of(" \t\r\n");
    return text.substr(first, last - first + 1);
}

std::vector<std::string> split(const char *line_text)
{
    const std::string line = line_text;
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ','))
        fields.push_back(clean(field));
    if (!line.empty() && line.back() == ',')
        fields.push_back("");
    return fields;
}

double parse_value(const char *text_text)
{
    const std::string text = text_text;
    if (text.empty() || text == "NA" || text == "NaN" || text == "nan")
        return missing;
    if (text == "Inf" || text == "inf")
        return infinity;
    if (text == "-Inf" || text == "-inf")
        return -infinity;
    size_t used = 0;
    const double value = std::stod(text, &used);
    if (used != text.size())
        throw std::invalid_argument("bad number in environment: " + text);
    return value;
}

// Value of the field [begin, end) of a line: a plain number is read directly; anything
// else (NA, Inf, quotes, spaces) goes through parse_value.
double parse_field(const char *begin, const char *end)
{
    double value;
    const std::from_chars_result read = std::from_chars(begin, end, value);
    if (read.ec == std::errc() && read.ptr == end)
        return value;
    return parse_value(clean(std::string(begin, end)).c_str());
}

// column name -> member, with the default used when the column is absent
struct Column
{
    double Conditions::*member;
    double default_value;
    bool required;
};

// (std::less<> finds a name given as text without making a std::string of it)
const std::map<std::string, Column, std::less<>> *columns()
{
    static const std::map<std::string, Column, std::less<>> table = {
        {"time_s", {&Conditions::time_s, 0.0, false}},
        {"temperature_air_C", {&Conditions::temperature_air_C, missing, true}},
        {"humidity_air_percent", {&Conditions::humidity_air_percent, missing, true}},
        {"wind_speed_m_s", {&Conditions::wind_speed_m_s, missing, true}},
        {"temperature_substrate_C", {&Conditions::temperature_substrate_C, missing, false}},
        {"pressure_Pa", {&Conditions::pressure_Pa, 101325.0, false}},
        {"radiation_absorbed_W_m2", {&Conditions::radiation_absorbed_W_m2, missing, false}},
        {"solar_direct_W_m2", {&Conditions::solar_direct_W_m2, 0.0, false}},
        {"solar_scattered_W_m2", {&Conditions::solar_scattered_W_m2, 0.0, false}},
        {"zenith_deg", {&Conditions::zenith_deg, 90.0, false}},
        {"longwave_sky_W_m2", {&Conditions::longwave_sky_W_m2, missing, false}},
        {"longwave_ground_W_m2", {&Conditions::longwave_ground_W_m2, missing, false}},
        {"ground_reflectivity", {&Conditions::ground_reflectivity, 0.2, false}},
        {"cover_fraction", {&Conditions::cover_fraction, 0.0, false}},
        {"cover_transmissivity", {&Conditions::cover_transmissivity, 0.0, false}},
        {"soil_water_potential_J_kg", {&Conditions::soil_water_potential_J_kg, missing, false}},
        {"soil_conductivity_kg_s_m3", {&Conditions::soil_conductivity_kg_s_m3, missing, false}},
        {"soil_diffusivity_m2_s", {&Conditions::soil_diffusivity_m2_s, missing, false}},
        {"soil_contact_start_s", {&Conditions::soil_contact_start_s, missing, false}},
        {"substrate_conductivity_W_m_K", {&Conditions::substrate_conductivity_W_m_K, missing, false}},
        {"standard_mass_g", {&Conditions::standard_mass_g, missing, false}},
        {"hydration", {&Conditions::hydration, missing, false}},
        {"temperature_skin_C", {&Conditions::temperature_skin_C, missing, false}},
        {"temperature_water_C", {&Conditions::temperature_water_C, missing, false}},
        {"water_depth_fraction", {&Conditions::water_depth_fraction, 0.0, false}},
        {"submersion_depth_m", {&Conditions::submersion_depth_m, missing, false}},
        {"deb_X", {&Conditions::deb_X, missing, false}},
        {"rainfall_mm", {&Conditions::rainfall_mm, missing, false}},
        {"dew_mm_h", {&Conditions::dew_mm_h, missing, false}},
        {"drinking_water_available", {&Conditions::drinking_water_available, missing, false}},
        {"doy", {&Conditions::day_of_year, missing, false}},
        {"temperature_core_C", {&Conditions::temperature_core_C, missing, false}},
        {"foraging", {&Conditions::foraging, 1.0, false}}};
    return &table;
}

// the members of Conditions, as a plain list for the interpolation in conditions_at()
const std::vector<double Conditions::*> *members()
{
    static const std::vector<double Conditions::*> list = []
    {
        std::vector<double Conditions::*> result;
        for (const auto &column : *columns())
            result.push_back(column.second.member);
        return result;
    }();
    return &list;
}

} // namespace

EnvironmentTable read_environment_table(const char *csv_path_text, bool needs_time, bool needs_weather)
{
    const std::string csv_path = csv_path_text;
    TimeBlock("read environment");
    std::ifstream file(csv_path);
    if (!file)
        throw std::runtime_error("cannot open environment file: " + csv_path);
    std::string line;
    if (!std::getline(file, line))
        throw std::runtime_error("environment file is empty");
    const std::vector<std::string> header = split(line.c_str());
    std::map<std::string, std::vector<double>> data;
    std::vector<std::vector<double> *> column_of_field; // the column of each field of a line
    for (const std::string &name : header)
        column_of_field.push_back(&data[name]);
    while (std::getline(file, line))
    {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.find_first_not_of(" \t") == std::string::npos)
            continue;
        // fields separated by commas, read in place; missing trailing fields are NA
        const char *field = line.c_str();
        const char *line_end = field + line.size();
        for (size_t i = 0; i < header.size(); ++i)
        {
            double value = missing;
            if (field <= line_end)
            {
                const char *comma = std::find(field, line_end, ',');
                value = parse_field(field, comma);
                field = comma + 1;
            }
            column_of_field[i]->push_back(value);
        }
    }
    return environment_table(&data, needs_time, needs_weather);
}

EnvironmentTable environment_table(const std::map<std::string, std::vector<double>> *data, bool needs_time,
                                   bool needs_weather)
{
    EnvironmentTable table = {};
    std::vector<Conditions> &rows = table.rows;
    // the number of rows is that of the known columns given; unknown columns are ignored
    size_t n = 0;
    bool first = true;
    for (const auto &column : *columns())
    {
        const auto found = data->find(column.first);
        if (found == data->end())
        {
            if ((column.second.required && needs_weather) || (needs_time && column.first == "time_s"))
            {
                throw std::runtime_error("environment is missing column: " + column.first);
            }
            continue;
        }
        if (first)
        {
            n = found->second.size();
            first = false;
        }
        else if (found->second.size() != n)
        {
            throw std::runtime_error("environment columns differ in length: " + column.first);
        }
    }
    if (n == 0)
        throw std::runtime_error("environment has no rows");
    rows.assign(n, Conditions());
    for (const auto &column : *columns())
    {
        const auto found = data->find(column.first);
        for (size_t i = 0; i < n; ++i)
        {
            double value = column.second.default_value;
            if (found != data->end())
            {
                value = found->second[i];
                if (std::isnan(value) && column.second.required && needs_weather)
                {
                    throw std::runtime_error("missing value in required column " + column.first);
                }
                if (std::isnan(value))
                    value = column.second.default_value;
            }
            rows[i].*(column.second.member) = value;
        }
    }
    for (Conditions &conditions : rows)
    {
        if (std::isnan(conditions.temperature_substrate_C))
        {
            conditions.temperature_substrate_C = conditions.temperature_air_C;
        }
    }
    for (const Conditions &conditions : rows)
        table.times.push_back(conditions.time_s);
    if (needs_time)
    {
        for (size_t i = 1; i < rows.size(); ++i)
        {
            if (!(rows[i].time_s > rows[i - 1].time_s))
            {
                throw std::runtime_error("environment time_s must be strictly increasing");
            }
        }
    }
    return table;
}

TimeInterval find_time_interval(const std::vector<double> *times, double time_s)
{
    if (times->size() == 1 || time_s <= times->front())
        return {0, TimeInterval::Position::first_row};
    if (time_s >= times->back())
        return {times->size() - 1, TimeInterval::Position::last_row};
    // first row with time_s >= the requested time
    const size_t upper = std::lower_bound(times->begin() + 1, times->end() - 1, time_s) - times->begin();
    return {upper, TimeInterval::Position::between};
}

Conditions interpolate_conditions(const Conditions *a, const Conditions *b, double time_s)
{
    // linear interpolation between the rows at t_a and t_b:
    //   x(t) = x_a + w (x_b - x_a),  w = (t - t_a) / (t_b - t_a)
    const double weight = (time_s - a->time_s) / (b->time_s - a->time_s);
    Conditions result = {};
    for (double Conditions::*member : *members())
    {
        const double va = a->*member;
        const double vb = b->*member;
        double value;
        if (std::isnan(va) || std::isnan(vb))
        {
            value = weight < 0.5 ? va : vb; // missing values are not interpolated
        }
        else if (std::isinf(va) || std::isinf(vb))
        {
            value = weight < 0.5 ? va : vb;
        }
        else
        {
            value = va + weight * (vb - va);
        }
        result.*member = value;
    }
    result.time_s = time_s;
    // the water to drink holds over the hour that starts at the row (not interpolated)
    result.drinking_water_available = weight < 1.0 ? a->drinking_water_available : b->drinking_water_available;
    result.day_of_year = weight < 1.0 ? a->day_of_year : b->day_of_year; // and so does the day
    return result;
}

Conditions conditions_from_row(const std::vector<std::pair<const char *, double>> *row)
{
    Conditions conditions = {};
    for (const auto &column : *columns())
        conditions.*(column.second.member) = column.second.default_value;
    for (const auto &value : *row)
    {
        const auto found = columns()->find(value.first);
        if (found == columns()->end())
            throw std::invalid_argument(std::string("unknown environment column ") + value.first);
        if (!std::isnan(value.second))
            conditions.*(found->second.member) = value.second;
    }
    if (std::isnan(conditions.temperature_substrate_C))
    {
        conditions.temperature_substrate_C = conditions.temperature_air_C;
    }
    return conditions;
}

Conditions conditions_at(const EnvironmentTable *table, double time_s)
{
    const TimeInterval interval = find_time_interval(&table->times, time_s);
    if (interval.position != TimeInterval::Position::between)
        return table->rows[interval.upper];
    return interpolate_conditions(&table->rows[interval.upper - 1], &table->rows[interval.upper], time_s);
}

} // namespace ectophys
