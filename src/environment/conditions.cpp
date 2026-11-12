#include "conditions.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <charconv>
#include <math.h>
#include <string.h>

#include "../base/files.h"
#include "../base/numbers.h"
#include "../base/profiler.h"
#include "../base/text.h"

const f64 missing = NAN;
const f64 infinity = INFINITY;

// text without its quotes and its leading and trailing spaces, tabs and line ends, in place
static void clean(char *text)
{
    u64 kept = 0;
    for (const char *c = text; *c; ++c)
        if (*c != '"')
            text[kept++] = *c;
    text[kept] = 0;
    u64 first = 0;
    while (text[first] == ' ' || text[first] == '\t' || text[first] == '\r' || text[first] == '\n')
        ++first;
    u64 end = kept;
    while (end > first &&
           (text[end - 1] == ' ' || text[end - 1] == '\t' || text[end - 1] == '\r' || text[end - 1] == '\n'))
        --end;
    memmove(text, text + first, end - first);
    text[end - first] = 0;
}

// the fields of a line, cleaned, in the arena (a line that ends with a comma ends with an empty
// field)
static TextList split(const char *line, Arena *arena)
{
    TextList items = split_text(arena, line, ',');
    const u64 length = strlen(line);
    if (length > 0 && line[length - 1] == ',')
    {
        const char **texts = push_array(arena, const char *, items.count + 1);
        memcpy(texts, items.texts, items.count * sizeof(const char *));
        texts[items.count++] = copy_part(arena, "", 0);
        items.texts = texts;
    }
    for (u64 i = 0; i < items.count; ++i)
        clean((char *)items.texts[i]);
    return items;
}

static f64 parse_value(const char *text)
{
    if (!text[0] || same_text(text, "NA") || same_text(text, "NaN") || same_text(text, "nan"))
        return missing;
    if (same_text(text, "Inf") || same_text(text, "inf"))
        return infinity;
    if (same_text(text, "-Inf") || same_text(text, "-inf"))
        return -infinity;
    u64 used = 0;
    f64 value = 0.0;
    if (!read_number(text, &value, &used) || used != strlen(text))
    {
        fail("bad number in environment: %s", text);
        return {};
    }
    return value;
}

// the value of the field [begin, end): a plain number read directly; anything else (NA, Inf,
// quotes, spaces) cleaned in a copy and read by parse_value
static f64 parse_field(const char *begin, const char *end)
{
    f64 value;
    const std::from_chars_result read = std::from_chars(begin, end, value);
    if (read.ec == std::errc() && read.ptr == end)
        return value;
    char text[256];
    const u64 length = (u64)(end - begin);
    if (length >= sizeof(text))
    {
        fail("environment: a field of more than %d characters", (s32)sizeof(text) - 1);
        return {};
    }
    memcpy(text, begin, length);
    text[length] = 0;
    u64 quotes = 0;
    for (u64 i = 0; i < length; ++i)
        quotes += text[i] == '"';
    if (quotes % 2)
    {
        fail("environment: a field with an unmatched quote (a quoted field may not hold a comma): %s", text);
        return {};
    }
    clean(text);
    return parse_value(text);
}

// name, member, default when the column is absent, and whether a run with the weather needs it;
// sorted by name (the order of the checks, so the first missing column is named)
struct Column
{
    const char *name;
    f64 Conditions::*member;
    f64 default_value;
    bool required;
};
const Column column_table[] = {
    {"cover_fraction", &Conditions::cover_fraction, 0.0, false},
    {"cover_transmissivity", &Conditions::cover_transmissivity, 0.0, false},
    {"deb_X", &Conditions::deb_X, missing, false},
    {"dew_mm_h", &Conditions::dew_mm_h, missing, false},
    {"doy", &Conditions::day_of_year, missing, false},
    {"drinking_water_available", &Conditions::drinking_water_available, missing, false},
    {"foraging", &Conditions::foraging, 1.0, false},
    {"ground_reflectivity", &Conditions::ground_reflectivity, 0.2, false},
    {"humidity_air_percent", &Conditions::humidity_air_percent, missing, true},
    {"hydration", &Conditions::hydration, missing, false},
    {"longwave_ground_W_m2", &Conditions::longwave_ground_W_m2, missing, false},
    {"longwave_sky_W_m2", &Conditions::longwave_sky_W_m2, missing, false},
    {"pressure_Pa", &Conditions::pressure_Pa, 101325.0, false},
    {"radiation_absorbed_W_m2", &Conditions::radiation_absorbed_W_m2, missing, false},
    {"rainfall_mm", &Conditions::rainfall_mm, missing, false},
    {"soil_conductivity_kg_s_m3", &Conditions::soil_conductivity_kg_s_m3, missing, false},
    {"soil_contact_start_s", &Conditions::soil_contact_start_s, missing, false},
    {"soil_diffusivity_m2_s", &Conditions::soil_diffusivity_m2_s, missing, false},
    {"soil_water_potential_J_kg", &Conditions::soil_water_potential_J_kg, missing, false},
    {"solar_direct_W_m2", &Conditions::solar_direct_W_m2, 0.0, false},
    {"solar_scattered_W_m2", &Conditions::solar_scattered_W_m2, 0.0, false},
    {"standard_mass_g", &Conditions::standard_mass_g, missing, false},
    {"submersion_depth_m", &Conditions::submersion_depth_m, missing, false},
    {"substrate_conductivity_W_m_K", &Conditions::substrate_conductivity_W_m_K, missing, false},
    {"temperature_air_C", &Conditions::temperature_air_C, missing, true},
    {"temperature_core_C", &Conditions::temperature_core_C, missing, false},
    {"temperature_skin_C", &Conditions::temperature_skin_C, missing, false},
    {"temperature_substrate_C", &Conditions::temperature_substrate_C, missing, false},
    {"temperature_water_C", &Conditions::temperature_water_C, missing, false},
    {"time_s", &Conditions::time_s, 0.0, false},
    {"water_depth_fraction", &Conditions::water_depth_fraction, 0.0, false},
    {"wind_speed_m_s", &Conditions::wind_speed_m_s, missing, true},
    {"zenith_deg", &Conditions::zenith_deg, 90.0, false},
};
static_assert(array_count(column_table) == sizeof(Conditions) / sizeof(f64), "a column for each member of Conditions");

// whether the name is one of the columns of the table
static bool known_column(const char *name)
{
    for (u64 c = 0; c < array_count(column_table); ++c)
        if (same_text(column_table[c].name, name))
            return true;
    return false;
}

inline EnvironmentTable read_environment_table(const char *csv_path, bool needs_time, bool needs_weather, Arena *arena)
{
    TimeBlock("read environment");
    const char *text = 0;
    u64 size = 0;
    if (!read_entire_file(csv_path, arena, &text, &size))
    {
        fail("cannot open environment file: %s", csv_path);
        return {};
    }
    if (size == 0)
    {
        fail("environment file is empty");
        return {};
    }
    const char *at = text, *const text_end = text + size;
    const char *header_end = end_of_line(at, text_end, &at);
    const TextList header = split(copy_part(arena, text, (u64)(header_end - text)), arena);
    // the known columns of the header; the fields of the others are not read
    NamedColumns data = {};
    F64List **column_of_field = push_array(arena, F64List *, header.count); // the column of each field, or 0
    for (u64 name_index = 0; name_index < header.count; ++name_index)
    {
        const char *name = header.texts[name_index];
        column_of_field[name_index] = 0;
        if (!known_column(name))
            continue;
        if (given_column(&data, name))
        {
            fail("environment column given twice: %s", name);
            return {};
        }
        NamedColumn *column = named_column(&data, name);
        if (!column)
            return {};
        column_of_field[name_index] = &column->values;
    }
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
        // fields separated by commas, read in place; missing trailing fields are NA, more fields
        // than the header an error (a decimal comma would shift every column after it)
        const char *line_end = end;
        for (u64 i = 0; i < header.count; ++i)
        {
            f64 value = missing;
            if (field <= line_end)
            {
                const char *comma = field;
                while (comma < line_end && *comma != ',')
                    ++comma;
                if (column_of_field[i])
                    value = parse_field(field, comma);
                field = comma + 1;
            }
            if (column_of_field[i])
                append(arena, column_of_field[i], value);
        }
        if (field <= line_end)
            fail("environment: a line with more fields than the header: %.*s", (s32)(end - visible), visible);
        if (failed())
            return {};
    }
    return environment_table(&data, needs_time, needs_weather, arena);
}

static EnvironmentTable environment_table(const NamedColumns *data, bool needs_time, bool needs_weather, Arena *arena)
{
    EnvironmentTable table = {};
    // the number of rows is that of the known columns given; unknown columns are ignored
    u64 n = 0;
    bool first = true;
    for (u64 c = 0; c < array_count(column_table); ++c)
    {
        const Column *column = &column_table[c];
        const NamedColumn *found = given_column(data, column->name);
        if (!found)
        {
            if ((column->required && needs_weather) || (needs_time && same_text(column->name, "time_s")))
            {
                fail("environment is missing column: %s", column->name);
                return {};
            }
            continue;
        }
        if (first)
        {
            n = found->values.count;
            first = false;
        }
        else if (found->values.count != n)
        {
            fail("environment columns differ in length: %s", column->name);
            return {};
        }
    }
    if (n == 0)
    {
        fail("environment has no rows");
        return {};
    }
    Conditions *rows = push_array(arena, Conditions, n);
    for (u64 i = 0; i < n; ++i)
        rows[i] = {};
    table.rows = rows;
    table.row_count = n;
    for (u64 c = 0; c < array_count(column_table); ++c)
    {
        const Column *column = &column_table[c];
        const NamedColumn *found = given_column(data, column->name);
        for (u64 i = 0; i < n; ++i)
        {
            f64 value = column->default_value;
            if (found)
            {
                value = found->values.values[i];
                if (isnan(value) && column->required && needs_weather)
                {
                    fail("missing value in required column %s", column->name);
                    return {};
                }
                if (!isfinite(value) && needs_time && same_text(column->name, "time_s"))
                {
                    fail("time_s must be a finite number in every row");
                    return {};
                }
                if (isnan(value))
                    value = column->default_value;
            }
            rows[i].*(column->member) = value;
        }
    }
    for (u64 conditions_index = 0; conditions_index < n; ++conditions_index)
    {
        Conditions *conditions = &rows[conditions_index];
        if (conditions->humidity_air_percent < 0.0 || conditions->humidity_air_percent > 100.0)
        {
            fail("humidity_air_percent must be between 0 and 100: %g in row %llu", conditions->humidity_air_percent,
                 (unsigned long long)conditions_index + 1);
            return {};
        }
        if (!(conditions->pressure_Pa > 0.0))
        {
            fail("pressure_Pa must be positive: %g in row %llu", conditions->pressure_Pa,
                 (unsigned long long)conditions_index + 1);
            return {};
        }
        if (isnan(conditions->temperature_substrate_C))
        {
            conditions->temperature_substrate_C = conditions->temperature_air_C;
        }
    }
    f64 *times = push_array(arena, f64, n);
    for (u64 i = 0; i < n; ++i)
        times[i] = rows[i].time_s;
    table.times.values = times;
    table.times.count = n;
    if (needs_time)
    {
        for (u64 i = 1; i < n; ++i)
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

static TimeInterval find_time_interval(const Numbers *times, f64 time_s)
{
    assert(times->count > 0);
    const u64 n = times->count;
    if (n == 1 || time_s <= times->values[0])
        return {0, TimePosition_first_row};
    if (time_s >= times->values[n - 1])
        return {n - 1, TimePosition_last_row};
    // first row with time_s >= the requested time
    const u64 upper = 1 + first_not_below(times->values + 1, n - 2, time_s);
    return {upper, TimePosition_between};
}

static Conditions interpolate_conditions(const Conditions *a, const Conditions *b, f64 time_s)
{
    // x(t) = x_a + w (x_b - x_a), w = (t - t_a) / (t_b - t_a)
    assert(b->time_s > a->time_s);
    const f64 weight = (time_s - a->time_s) / (b->time_s - a->time_s);
    assert(weight >= 0.0 && weight <= 1.0);
    Conditions result = {};
    for (u64 member_index = 0; member_index < array_count(column_table); ++member_index)
    {
        f64 Conditions::*member = column_table[member_index].member;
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
    for (u64 c = 0; c < array_count(column_table); ++c)
        conditions.*(column_table[c].member) = column_table[c].default_value;
    return conditions;
}
const Conditions default_conditions = default_conditions_of_columns();

static Conditions conditions_from_row(const EnvironmentRow *row)
{
    Conditions conditions = default_conditions;
    for (u64 value_index = 0; value_index < row->count; ++value_index)
    {
        const RowValue *value = &row->values[value_index];
        if (!isnan(value->value))
            conditions.*(value->member) = value->value;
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

static Numbers table_column(const EnvironmentTable *table, f64 Conditions::*member, bool every_row, Arena *arena)
{
    f64 *values = push_array(arena, f64, table->row_count);
    bool any = false;
    for (u64 i = 0; i < table->row_count; ++i)
    {
        const f64 value = table->rows[i].*member;
        if (isnan(value) && every_row)
            return {};
        any = any || !isnan(value);
        values[i] = value;
    }
    if (!any)
        return {};
    Numbers column = {values, table->row_count};
    return column;
}
