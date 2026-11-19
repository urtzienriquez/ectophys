// CSV files: reading one (a header of names, then rows of numbers) into named columns, and
// writing numbers.

#ifndef ECTOPHYS_BASE_CSV_H
#define ECTOPHYS_BASE_CSV_H

// Names and values live in the arena of the call.
struct NamedColumn
{
    const char *name;
    F64List list;     // one value per row
    const char *text; // CSV only: first non-numeric field (its value NaN), or 0
};
struct NamedColumns
{
    NamedColumn columns[256];
    u64 count;
};
// 0: none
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
// adds an empty column if the name is not there yet (0 when full); the name must outlive the columns
static NamedColumn *named_column(NamedColumns *given, const char *name)
{
    NamedColumn *found = (NamedColumn *)given_column(given, name);
    if (found)
    {
        return found;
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

// NA, NaN and Inf allowed; a missing trailing field is NA. The columns lie contiguously in one block,
// so they also form the file's table. `what` names the file in errors.
static NamedColumns read_csv_columns(const char *csv_path, const char *what, Arena *arena);

// removes quotes and surrounding whitespace, in place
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
    while (is_space(text[first]))
    {
        ++first;
    }
    u64 end = kept;
    while (end > first && is_space(text[end - 1]))
    {
        --end;
    }
    memmove(text, text + first, end - first);
    text[end - first] = 0;
}

// a line that ends with a comma ends with an empty field
static TextArray split_csv_line(const char *line, Arena *arena)
{
    TextArray items = split_text(arena, line, ',');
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

// Anything but a plain number is cleaned in a copy; a non-numeric field is NaN and marks the column
// as text, so only a reader that uses that column fails.
static f64 read_csv_field(const char *begin, const char *end, const char *what, NamedColumn *column, Arena *arena)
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
        fail("%s: a field of more than %d characters", what, (s32)sizeof(text) - 1);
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
        fail("%s: a field with an unmatched quote (a quoted field may not hold a comma): %s", what, text);
        return {};
    }
    clean_csv_field(text);
    if (is_missing_text(text))
    {
        return NAN;
    }
    if (same_text(text, "TRUE") || same_text(text, "FALSE"))
    {
        return same_text(text, "TRUE") ? 1.0 : 0.0;
    }
    if (parse_decimal(text, true, &value))
    {
        return value;
    }
    column->text = column->text ? column->text : copy_text(arena, text);
    return NAN;
}

static NamedColumns read_csv_columns_in(const char *csv_path, const char *what, Arena *arena, Arena *text_arena)
{
    const char *text = 0;
    u64 size = 0;
    if (!read_entire_file(csv_path, text_arena, &text, &size))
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
    const TextArray header = split_csv_line(copy_part(text_arena, text, (u64)(header_end - text)), text_arena);
    NamedColumns data = {};
    for (u64 name_index = 0; name_index < header.count; ++name_index)
    {
        const char *name = header.texts[name_index];
        if (given_column(&data, name))
        {
            fail("%s column given twice: %s", what, name);
            return {};
        }
        if (!named_column(&data, copy_text(arena, name)))
        {
            return {};
        }
    }
    // one block, each column with room for a row per remaining line
    u64 line_count = 1;
    for (const char *line_end = at; (line_end = (const char *)memchr(line_end, '\n', (u64)(text_end - line_end)));
         ++line_end)
    {
        ++line_count;
    }
    f64 *block = push_array(arena, f64, data.count * line_count);
    for (u64 j = 0; j < data.count; ++j)
    {
        data.columns[j].list = {block + j * line_count, 0, line_count};
    }
    while (at < text_end)
    {
        const char *field = at;
        const char *end = end_of_line(at, text_end, &at);
        if (end > field && end[-1] == '\r')
        {
            --end;
        }
        const char *visible = field;
        while (visible < end && is_space(*visible))
        {
            ++visible;
        }
        if (visible == end)
        {
            continue;
        }
        // missing trailing fields are NA; more fields than the header is an error (a decimal comma
        // would shift every later column)
        for (u64 j = 0; j < data.count; ++j)
        {
            f64 value = NAN;
            if (field <= end)
            {
                const char *comma = field;
                while (comma < end && *comma != ',')
                {
                    ++comma;
                }
                value = read_csv_field(field, comma, what, &data.columns[j], arena);
                field = comma + 1;
            }
            append(arena, &data.columns[j].list, value);
        }
        // one empty field after a trailing comma is ignored: spreadsheets write it
        if (field < end)
        {
            fail("%s: a line with more fields than the header: %.*s", what, (s32)(end - visible), visible);
        }
        if (failed())
        {
            return {};
        }
    }
    // shrink each column to the row count (blank lines left room), moving each down in order
    const u64 row_count = data.count > 0 ? data.columns[0].list.count : 0;
    for (u64 j = 0; j < data.count; ++j)
    {
        F64List *list = &data.columns[j].list;
        memmove(block + j * row_count, list->numbers, row_count * sizeof(f64));
        *list = {block + j * row_count, row_count, row_count};
    }
    return data;
}

static NamedColumns read_csv_columns(const char *csv_path, const char *what, Arena *arena)
{
    Arena text_arena = {}; // the file's text, freed once its numbers are read
    const NamedColumns data = read_csv_columns_in(csv_path, what, arena, &text_arena);
    free_arena(&text_arena);
    return data;
}

// fails on any text column
static NamedColumns read_csv_numbers(const char *csv_path, const char *what, Arena *arena)
{
    const NamedColumns columns = read_csv_columns(csv_path, what, arena);
    for (u64 j = 0; j < columns.count && !failed(); ++j)
    {
        const NamedColumn *column = &columns.columns[j];
        if (column->text)
        {
            fail("bad number in %s: %s (column %s of %s)", what, column->text, column->name, csv_path);
        }
    }
    return failed() ? NamedColumns{} : columns;
}

// ---- writing ----

// as %.*g, NA for NaN
static void write_csv_number(FileWriter *out, f64 value, s32 significant_digits)
{
    if (isnan(value))
    {
        write_part(out, "NA", 2);
        return;
    }
    char number[32];
    char *const end =
        std::to_chars(number, number + sizeof number, value, std::chars_format::general, significant_digits).ptr;
    write_part(out, number, (u64)(end - number));
}

#endif
