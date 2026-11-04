#include "environment.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <assert.h>
#include <charconv>
#include <map>
#include <math.h>
#include <stdio.h>
#include <string>
#include <vector>

#include "../core/files.h"
#include "../core/numbers.h"
#include "../core/profiler.h"
#include "../core/text.h"

const f64 missing = NAN;
const f64 infinity = INFINITY;

static std::string clean(std::string text)
{
    u64 kept = 0; // without its quotes
    for (char c : text)
        if (c != '"')
            text[kept++] = c;
    text.resize(kept);
    const u64 first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return "";
    const u64 last = text.find_last_not_of(" \t\r\n");
    return text.substr(first, last - first + 1);
}

static std::vector<std::string> split(const char *line_text)
{
    const std::string line = line_text;
    std::vector<std::string> fields;
    for (const std::string &field : split_text(line_text, ','))
        fields.push_back(clean(field));
    if (!line.empty() && line.back() == ',')
        fields.push_back("");
    return fields;
}

static f64 parse_value(const char *text_text)
{
    const std::string text = text_text;
    if (text.empty() || text == "NA" || text == "NaN" || text == "nan")
        return missing;
    if (text == "Inf" || text == "inf")
        return infinity;
    if (text == "-Inf" || text == "-inf")
        return -infinity;
    u64 used = 0;
    f64 value = 0.0;
    if (!read_number(text.c_str(), &value, &used) || used != text.size())
    {
        fail("bad number in environment: %s", text.c_str());
        return {};
    }
    return value;
}

// Value of the field [begin, end) of a line: a plain number is read directly, with
// std::from_chars (the fastest exact conversion: strtod took twice as long to read a year);
// anything else (NA, Inf, quotes, spaces) goes through parse_value.
static f64 parse_field(const char *begin, const char *end)
{
    f64 value;
    const std::from_chars_result read = std::from_chars(begin, end, value);
    if (read.ec == std::errc() && read.ptr == end)
        return value;
    return parse_value(clean(std::string(begin, end)).c_str());
}

// column name -> member, with the default used when the column is absent
struct Column
{
    f64 Conditions::*member;
    f64 default_value;
    bool required;
};

// (std::less<> finds a name given as text without making a std::string of it)
const std::map<std::string, Column, std::less<>> column_table = {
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
static const std::map<std::string, Column, std::less<>> *columns()
{
    return &column_table;
}

// the members of Conditions, as a plain list for the interpolation in conditions_at()
static std::vector<f64 Conditions::*> member_list()
{
    std::vector<f64 Conditions::*> result;
    for (const std::pair<const std::string, Column> &column : *columns())
        result.push_back(column.second.member);
    return result;
}
const std::vector<f64 Conditions::*> member_table = member_list(); // made once, at the start
static const std::vector<f64 Conditions::*> *members()
{
    return &member_table;
}

inline EnvironmentTable read_environment_table(const char *csv_path_text, bool needs_time, bool needs_weather)
{
    const std::string csv_path = csv_path_text;
    TimeBlock("read environment");
    std::string text;
    if (!read_entire_file(csv_path.c_str(), &text))
    {
        fail("cannot open environment file: %s", csv_path.c_str());
        return {};
    }
    if (text.empty())
    {
        fail("environment file is empty");
        return {};
    }
    const char *at = text.data(), *const text_end = at + text.size();
    const char *header_end = end_of_line(at, text_end, &at);
    const std::vector<std::string> header = split(std::string((const char *)text.data(), header_end).c_str());
    std::map<std::string, std::vector<f64>> data;
    std::vector<std::vector<f64> *> column_of_field; // the column of each field of a line
    for (const std::string &name : header)
        column_of_field.push_back(&data[name]);
    while (at < text_end)
    {
        const char *field = at;
        const char *end = end_of_line(at, text_end, &at);
        if (end > field && end[-1] == '\r')
            --end;
        const char *visible = field; // the first character that is not a space or a tab
        while (visible < end && (*visible == ' ' || *visible == '\t'))
            ++visible;
        if (visible == end)
            continue;
        // fields separated by commas, read in place; missing trailing fields are NA
        const char *line_end = end;
        for (u64 i = 0; i < header.size(); ++i)
        {
            f64 value = missing;
            if (field <= line_end)
            {
                const char *comma = field;
                while (comma < line_end && *comma != ',')
                    ++comma;
                value = parse_field(field, comma);
                field = comma + 1;
            }
            column_of_field[i]->push_back(value);
        }
    }
    return environment_table(&data, needs_time, needs_weather);
}

static EnvironmentTable environment_table(const std::map<std::string, std::vector<f64>> *data, bool needs_time,
                                          bool needs_weather)
{
    EnvironmentTable table = {};
    std::vector<Conditions> &rows = table.rows;
    // the number of rows is that of the known columns given; unknown columns are ignored
    u64 n = 0;
    bool first = true;
    for (const std::pair<const std::string, Column> &column : *columns())
    {
        const std::map<std::string, std::vector<f64>>::const_iterator found = data->find(column.first);
        if (found == data->end())
        {
            if ((column.second.required && needs_weather) || (needs_time && column.first == "time_s"))
            {
                fail("environment is missing column: %s", column.first.c_str());
                return {};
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
            fail("environment columns differ in length: %s", column.first.c_str());
            return {};
        }
    }
    if (n == 0)
    {
        fail("environment has no rows");
        return {};
    }
    rows.assign(n, Conditions());
    for (const std::pair<const std::string, Column> &column : *columns())
    {
        const std::map<std::string, std::vector<f64>>::const_iterator found = data->find(column.first);
        for (u64 i = 0; i < n; ++i)
        {
            f64 value = column.second.default_value;
            if (found != data->end())
            {
                value = found->second[i];
                if (isnan(value) && column.second.required && needs_weather)
                {
                    fail("missing value in required column %s", column.first.c_str());
                    return {};
                }
                if (!isfinite(value) && needs_time && column.first == "time_s")
                {
                    fail("time_s must be a finite number in every row");
                    return {};
                }
                if (isnan(value))
                    value = column.second.default_value;
            }
            rows[i].*(column.second.member) = value;
        }
    }
    for (Conditions &conditions : rows)
    {
        if (isnan(conditions.temperature_substrate_C))
        {
            conditions.temperature_substrate_C = conditions.temperature_air_C;
        }
    }
    for (const Conditions &conditions : rows)
        table.times.push_back(conditions.time_s);
    if (needs_time)
    {
        for (u64 i = 1; i < rows.size(); ++i)
        {
            if (!(rows[i].time_s > rows[i - 1].time_s))
            {
                fail("environment time_s must be strictly increasing");
                return {};
            }
        }
    }
    return table;
}

static TimeInterval find_time_interval(const std::vector<f64> *times, f64 time_s)
{
    assert(!times->empty());
    if (times->size() == 1 || time_s <= times->front())
        return {0, TimePosition_first_row};
    if (time_s >= times->back())
        return {times->size() - 1, TimePosition_last_row};
    // first row with time_s >= the requested time
    const u64 upper = 1 + first_not_below(times->data() + 1, times->size() - 2, time_s);
    return {upper, TimePosition_between};
}

static Conditions interpolate_conditions(const Conditions *a, const Conditions *b, f64 time_s)
{
    // linear interpolation between the rows at t_a and t_b:
    //   x(t) = x_a + w (x_b - x_a),  w = (t - t_a) / (t_b - t_a)
    assert(b->time_s > a->time_s);
    const f64 weight = (time_s - a->time_s) / (b->time_s - a->time_s);
    assert(weight >= 0.0 && weight <= 1.0);
    Conditions result = {};
    for (f64 Conditions::*member : *members())
    {
        const f64 va = a->*member;
        const f64 vb = b->*member;
        f64 value;
        if (isnan(va) || isnan(vb))
        {
            value = weight < 0.5 ? va : vb; // missing values are not interpolated
        }
        else if (isinf(va) || isinf(vb))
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

// the conditions of a row with every column at its default
static Conditions default_conditions_of_columns()
{
    Conditions conditions = {};
    for (const std::pair<const std::string, Column> &column : column_table)
        conditions.*(column.second.member) = column.second.default_value;
    return conditions;
}
const Conditions default_conditions = default_conditions_of_columns(); // made once, at the start

static Conditions conditions_from_row(const std::vector<RowValue> *row)
{
    Conditions conditions = default_conditions;
    for (const RowValue &value : *row)
    {
        // (the member is that of the column of the name: COLUMN() writes both from one spelling)
        if (!isnan(value.value))
            conditions.*(value.member) = value.value;
    }
    if (isnan(conditions.temperature_substrate_C))
    {
        conditions.temperature_substrate_C = conditions.temperature_air_C;
    }
    return conditions;
}

static Conditions conditions_at(const EnvironmentTable *table, f64 time_s)
{
    const TimeInterval interval = find_time_interval(&table->times, time_s);
    if (interval.position != TimePosition_between)
        return table->rows[interval.upper];
    return interpolate_conditions(&table->rows[interval.upper - 1], &table->rows[interval.upper], time_s);
}
