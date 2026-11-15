// Reading a CSV file: a header of names, then rows of numbers, into columns by name.

#ifndef ECTOPHYS_BASE_CSV_H
#define ECTOPHYS_BASE_CSV_H

#include "types.h"
#include "errors.h"

#include <charconv>
#include <math.h>
#include <string.h>
#include <system_error>

#include "arena.h"
#include "files.h"
#include "numbers.h"
#include "text.h"

// A column of numbers by name (of a CSV file, an environment table, the values given to the
// library); names and values in the arena of the call.
struct NamedColumn
{
    const char *name;
    F64List list; // its values, one per row
};
struct NamedColumns
{
    NamedColumn columns[256];
    u64 count;
};
// the column of the name among those given (0: none)
static const NamedColumn *given_column(const NamedColumns *given, const char *name)
{
    for (u64 i = 0; i < given->count; ++i)
    {
        if (same_text(given->columns[i].name, name))
        {
            return &given->columns[i];
        }
    }
    return 0;
}
// the column of the name, added (empty) if it is not there yet (0 when there is no room; the
// name must outlive the columns)
static NamedColumn *named_column(NamedColumns *given, const char *name)
{
    for (u64 i = 0; i < given->count; ++i)
    {
        if (same_text(given->columns[i].name, name))
        {
            return &given->columns[i];
        }
    }
    if (given->count == array_count(given->columns))
    {
        fail("at most %d columns", (s32)array_count(given->columns));
        return 0;
    }
    NamedColumn *column = &given->columns[given->count++];
    *column = {};
    column->name = name;
    return column;
}

// The numeric columns of a CSV file (a header of names, then rows of numbers; NA, NaN and Inf
// allowed, a missing trailing field NA) whose names keep() accepts (0: every column), in the
// arena; `what` names the file in the errors.
static NamedColumns read_csv_columns(const char *csv_path, bool (*keep)(const char *name), const char *what,
                                     Arena *arena);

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
// quotes, spaces) cleaned in a copy and read by csv_value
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

static NamedColumns read_csv_columns(const char *csv_path, bool (*keep)(const char *name), const char *what,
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
    NamedColumns data = {};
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
        NamedColumn *column = named_column(&data, name);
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

#endif
