#include "conditions.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <charconv>
#include <string.h>
#include <system_error>

#include "../base/files.h"
#include "../base/numbers.h"
#include "../base/profiler.h"

// text without its quotes and its leading and trailing spaces, tabs and line ends, in place
static void clean_csv_field(char *text)
{
    u64 kept = 0;
    for (const char *c = text; *c; ++c)
    {
        if (*c != '"')
        {
            text[kept++] = *c;
        }
    }
    text[kept] = 0;
    u64 first = 0;
    while (text[first] == ' ' || text[first] == '\t' || text[first] == '\r' || text[first] == '\n')
    {
        ++first;
    }
    u64 end = kept;
    while (end > first &&
           (text[end - 1] == ' ' || text[end - 1] == '\t' || text[end - 1] == '\r' || text[end - 1] == '\n'))
    {
        --end;
    }
    memmove(text, text + first, end - first);
    text[end - first] = 0;
}

// the fields of a line, cleaned, in the arena (a line that ends with a comma ends with an empty
// field)
static TextList split_csv_line(const char *line, Arena *arena)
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
    {
        clean_csv_field((char *)items.texts[i]);
    }
    return items;
}

static f64 csv_value(const char *text)
{
    if (!text[0] || same_text(text, "NA") || same_text(text, "NaN") || same_text(text, "nan"))
    {
        return NAN;
    }
    if (same_text(text, "Inf") || same_text(text, "inf"))
    {
        return INFINITY;
    }
    if (same_text(text, "-Inf") || same_text(text, "-inf"))
    {
        return -INFINITY;
    }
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
static f64 read_csv_field(const char *begin, const char *end)
{
    f64 value;
    const std::from_chars_result read = std::from_chars(begin, end, value);
    if (read.ec == std::errc() && read.ptr == end)
    {
        return value;
    }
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
    {
        quotes += text[i] == '"';
    }
    if (quotes % 2)
    {
        fail("environment: a field with an unmatched quote (a quoted field may not hold a comma): %s", text);
        return {};
    }
    clean_csv_field(text);
    return csv_value(text);
}

// The definition of a column ectophys knows (no data): its name, the member of Conditions it
// fills, its default when the column is absent, and whether a run with the weather needs it;
// made from CONDITIONS_COLUMNS (conditions.h), in the order of the members (the order of the
// checks, so the first missing column is named)
struct ColumnDefinition
{
    const char *name;
    f64 Conditions::*conditions_member;
    f64 default_value;
    bool required;
};
#define COLUMN_OF_MEMBER(member, default_value, required) {#member, &Conditions::member, default_value, required},
const ColumnDefinition column_definitions[] = {CONDITIONS_COLUMNS(COLUMN_OF_MEMBER)};
#undef COLUMN_OF_MEMBER

static EnvironmentColumns read_csv_columns(const char *csv_path, bool (*keep)(const char *name), const char *what,
                                           Arena *arena)
{
    const char *text = 0;
    u64 size = 0;
    if (!read_entire_file(csv_path, arena, &text, &size))
    {
        fail("cannot open %s file: %s", what, csv_path);
        return {};
    }
    if (size == 0)
    {
        fail("%s file is empty: %s", what, csv_path);
        return {};
    }
    const char *at = text, *const text_end = text + size;
    const char *header_end = end_of_line(at, text_end, &at);
    const TextList header = split_csv_line(copy_part(arena, text, (u64)(header_end - text)), arena);
    // the columns of the header that are kept; the fields of the others are not read
    EnvironmentColumns data = {};
    F64List **column_of_field = push_array(arena, F64List *, header.count); // the column of each field, or 0
    for (u64 name_index = 0; name_index < header.count; ++name_index)
    {
        const char *name = header.texts[name_index];
        column_of_field[name_index] = 0;
        if (keep && !keep(name))
        {
            continue;
        }
        if (given_column(&data, name))
        {
            fail("%s column given twice: %s", what, name);
            return {};
        }
        EnvironmentColumn *column = named_column(&data, name);
        if (!column)
        {
            return {};
        }
        column_of_field[name_index] = &column->list;
    }
    // every kept column sized once, for a row per line left
    u64 line_count = 1;
    for (const char *line_end = at; (line_end = (const char *)memchr(line_end, '\n', (u64)(text_end - line_end)));
         ++line_end)
    {
        ++line_count;
    }
    for (u64 name_index = 0; name_index < header.count; ++name_index)
    {
        F64List *list = column_of_field[name_index];
        if (list)
        {
            list->values = push_array(arena, f64, line_count);
            list->capacity = line_count;
        }
    }
    while (at < text_end)
    {
        const char *field = at;
        const char *end = end_of_line(at, text_end, &at);
        if (end > field && end[-1] == '\r')
        {
            --end;
        }
        const char *visible = field; // the first character that is not a space or a tab
        while (visible < end && (*visible == ' ' || *visible == '\t'))
        {
            ++visible;
        }
        if (visible == end)
        {
            continue;
        }
        // fields separated by commas, read in place; missing trailing fields are NA, more fields
        // than the header an error (a decimal comma would shift every column after it)
        for (u64 i = 0; i < header.count; ++i)
        {
            f64 value = NAN;
            if (field <= end)
            {
                const char *comma = field;
                while (comma < end && *comma != ',')
                {
                    ++comma;
                }
                if (column_of_field[i])
                {
                    value = read_csv_field(field, comma);
                }
                field = comma + 1;
            }
            if (column_of_field[i])
            {
                append(arena, column_of_field[i], value);
            }
        }
        if (field <= end)
        {
            fail("%s: a line with more fields than the header: %.*s", what, (s32)(end - visible), visible);
        }
        if (failed())
        {
            return {};
        }
    }
    return data;
}

static EnvironmentTable environment_table(const EnvironmentColumns *data, bool needs_time, bool needs_weather,
                                          Arena *arena)
{
    EnvironmentTable table = {};
    // the number of rows is that of the known columns given; unknown columns are ignored
    u64 row_count = 0;
    bool first = true;
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        const ColumnDefinition *definition = &column_definitions[c];
        const EnvironmentColumn *found = given_column(data, definition->name);
        if (!found)
        {
            if ((definition->required && needs_weather) || (needs_time && same_text(definition->name, "time_s")))
            {
                fail("environment is missing column: %s", definition->name);
                return {};
            }
            continue;
        }
        if (first)
        {
            row_count = found->list.count;
            first = false;
        }
        else if (found->list.count != row_count)
        {
            fail("environment columns differ in length: %s", definition->name);
            return {};
        }
    }
    if (row_count == 0)
    {
        fail("environment has no rows");
        return {};
    }
    Conditions *rows = push_array(arena, Conditions, row_count);
    for (u64 i = 0; i < row_count; ++i)
    {
        rows[i] = {};
    }
    table.rows = rows;
    table.row_count = row_count;
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        const ColumnDefinition *definition = &column_definitions[c];
        const EnvironmentColumn *found = given_column(data, definition->name);
        for (u64 i = 0; i < row_count; ++i)
        {
            f64 value = definition->default_value;
            if (found)
            {
                value = found->list.values[i];
                if (isnan(value) && definition->required && needs_weather)
                {
                    fail("missing value in required column %s", definition->name);
                    return {};
                }
                // the weather and the time are finite (Inf has a meaning elsewhere: unlimited food, ...)
                const bool is_time = needs_time && same_text(definition->name, "time_s");
                if ((isinf(value) && (definition->required || is_time)) || (isnan(value) && is_time))
                {
                    fail("environment: %s must be a finite number: %g in row %s", definition->name, value,
                         count_text(i + 1).chars);
                    return {};
                }
                if (isnan(value))
                {
                    value = definition->default_value;
                }
            }
            rows[i].*(definition->conditions_member) = value;
        }
    }
    for (u64 conditions_index = 0; conditions_index < row_count; ++conditions_index)
    {
        Conditions *conditions = &rows[conditions_index];
        // NaN passes: mode given needs no weather
        if (conditions->humidity_air_percent < 0.0 || conditions->humidity_air_percent > 100.0)
        {
            fail("humidity_air_percent must be between 0 and 100: %g in row %s", conditions->humidity_air_percent,
                 count_text(conditions_index + 1).chars);
            return {};
        }
        if (!(conditions->pressure_Pa > 0.0))
        {
            fail("pressure_Pa must be positive: %g in row %s", conditions->pressure_Pa,
                 count_text(conditions_index + 1).chars);
            return {};
        }
        if (isnan(conditions->temperature_substrate_C))
        {
            conditions->temperature_substrate_C = conditions->temperature_air_C;
        }
    }
    f64 *times = push_array(arena, f64, row_count);
    for (u64 i = 0; i < row_count; ++i)
    {
        times[i] = rows[i].time_s;
    }
    table.times.values = times;
    table.times.count = row_count;
    if (needs_time)
    {
        for (u64 i = 1; i < row_count; ++i)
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

static TimeInterval find_time_interval(const Numbers *times, f64 time_s, u64 *hint)
{
    assert(times->count > 0);
    const u64 time_count = times->count;
    const f64 *values = times->values;
    if (time_count == 1 || time_s <= values[0])
    {
        return {0, false};
    }
    if (time_s >= values[time_count - 1])
    {
        return {time_count - 1, false};
    }
    // first row with time_s >= the requested time: that of the last search, the one after it, or
    // searched
    u64 upper = *hint;
    if (!(upper >= 1 && upper < time_count && values[upper - 1] < time_s && time_s <= values[upper]))
    {
        ++upper;
        if (!(upper >= 1 && upper < time_count && values[upper - 1] < time_s && time_s <= values[upper]))
        {
            upper = 1 + first_not_below(values + 1, time_count - 2, time_s);
        }
    }
    *hint = upper;
    return {upper, true};
}

static Conditions interpolate_conditions(const Conditions *a, const Conditions *b, f64 time_s)
{
    // x(t) = x_a + w (x_b - x_a), w = (t - t_a) / (t_b - t_a)
    assert(b->time_s > a->time_s);
    const f64 weight = (time_s - a->time_s) / (b->time_s - a->time_s);
    assert(weight >= 0.0 && weight <= 1.0);
    Conditions result = {};
    for (u64 column_index = 0; column_index < array_count(column_definitions); ++column_index)
    {
        f64 Conditions::*conditions_member = column_definitions[column_index].conditions_member;
        const f64 va = a->*conditions_member;
        const f64 vb = b->*conditions_member;
        f64 value;
        if (!isfinite(va) || !isfinite(vb))
        {
            value = weight < 0.5 ? va : vb; // missing and infinite values are not interpolated (the nearer row)
        }
        else
        {
            value = va + weight * (vb - va);
        }
        result.*conditions_member = value;
    }
    result.time_s = time_s;
    // the water to drink holds over the hour that starts at the row (not interpolated), and so
    // does the hour of the day (23 h is followed by 0 h)
    result.drinking_water_available = weight < 1.0 ? a->drinking_water_available : b->drinking_water_available;
    result.hour = weight < 1.0 ? a->hour : b->hour;
    // and so does the start of the contact with the soil (a new contact starts at its row)
    result.soil_contact_start_s = weight < 1.0 ? a->soil_contact_start_s : b->soil_contact_start_s;
    result.day_of_year = weight < 1.0 ? a->day_of_year : b->day_of_year; // and so does the day
    return result;
}

// the conditions of a row with every column at its default (default_conditions, below: the start
// of the conditions of a place, microhabitats.cpp)
static Conditions default_conditions_of_columns()
{
    Conditions conditions = {};
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        conditions.*(column_definitions[c].conditions_member) = column_definitions[c].default_value;
    }
    return conditions;
}
const Conditions default_conditions = default_conditions_of_columns();

static Conditions missing_conditions()
{
    Conditions conditions = {};
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        conditions.*(column_definitions[c].conditions_member) = NAN;
    }
    return conditions;
}

static EnvironmentColumns columns_with_values(const Conditions *rows, u64 row_count, Arena *arena)
{
    EnvironmentColumns columns = {};
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        const ColumnDefinition *definition = &column_definitions[c];
        bool has_value = false;
        for (u64 i = 0; i < row_count && !has_value; ++i)
        {
            has_value = !isnan(rows[i].*(definition->conditions_member));
        }
        if (!has_value)
        {
            continue;
        }
        EnvironmentColumn *column = named_column(&columns, definition->name);
        if (!column)
        {
            return {};
        }
        f64 *values = push_array(arena, f64, row_count);
        for (u64 i = 0; i < row_count; ++i)
        {
            values[i] = rows[i].*(definition->conditions_member);
        }
        column->list = {values, row_count, row_count};
    }
    return columns;
}

static Conditions conditions_at(const EnvironmentTable *table, f64 time_s, u64 *time_hint)
{
    const TimeInterval interval = find_time_interval(&table->times, time_s, time_hint);
    if (!interval.between)
    {
        return table->rows[interval.upper];
    }
    return interpolate_conditions(&table->rows[interval.upper - 1], &table->rows[interval.upper], time_s);
}

static Numbers table_column(const EnvironmentTable *table, f64 Conditions::*conditions_member, bool every_row,
                            Arena *arena)
{
    f64 *values = push_array(arena, f64, table->row_count);
    bool any = false;
    for (u64 i = 0; i < table->row_count; ++i)
    {
        const f64 value = table->rows[i].*conditions_member;
        if (isnan(value) && every_row)
        {
            return {};
        }
        any = any || !isnan(value);
        values[i] = value;
    }
    if (!any)
    {
        return {};
    }
    Numbers column = {values, table->row_count};
    return column;
}
