// Text in arenas and by value: copies, comparison, splitting, building (TextBuilder in an arena,
// LongText by value) and lists of names for messages.

#ifndef ECTOPHYS_BASE_TEXT_H
#define ECTOPHYS_BASE_TEXT_H

static const char *copy_text(Arena *arena, const char *text)
{
    const u64 length = strlen(text);
    char *copy = push_array(arena, char, length + 1);
    memcpy(copy, text, length + 1);
    return copy;
}

static bool same_text(const char *a, const char *b)
{
    return strcmp(a, b) == 0;
}

// count: not found
static u64 index_of_name(const char *name, const char *const *names, u64 count)
{
    u64 i = 0;
    while (i < count && !same_text(names[i], name))
    {
        ++i;
    }
    return i;
}
static bool name_in_list(const char *name, const char *const *names, u64 count)
{
    return index_of_name(name, names, count) < count;
}

// spellings of a missing value (NaN) in a CSV field or a parameter value
static bool is_missing_text(const char *text)
{
    return !text[0] || same_text(text, "NA") || same_text(text, "NaN") || same_text(text, "nan");
}

const u64 max_name_size = 64; // names of body states and periods, terminator included
// false if text does not fit in size bytes with its terminator
static bool copy_name(char *name, u64 size, const char *text)
{
    const u64 length = strlen(text);
    if (length >= size)
    {
        return false;
    }
    memcpy(name, text, length + 1);
    return true;
}

static const char *copy_part(Arena *arena, const char *text, u64 count)
{
    char *copy = push_array(arena, char, count + 1);
    memcpy(copy, text, count);
    copy[count] = 0;
    return copy;
}

// whitespace for every text read
static bool is_space(char character)
{
    return character == ' ' || character == '\t' || character == '\n' || character == '\r' || character == '\v' ||
           character == '\f';
}

// an empty last item is dropped: "a,b," gives a and b, "" gives none
static TextArray split_text(Arena *arena, const char *text, char separator)
{
    u64 most = 1;
    for (const char *c = text; *c; ++c)
    {
        most += *c == separator;
    }
    TextArray items = {push_array(arena, const char *, most), 0};
    const char *start = text;
    for (const char *c = text;; ++c)
    {
        if (*c == separator || *c == 0)
        {
            if (*c == separator || c > start)
            {
                items.texts[items.count++] = copy_part(arena, start, (u64)(c - start));
            }
            if (*c == 0)
            {
                break;
            }
            start = c + 1;
        }
    }
    return items;
}

// words of a batch file line or section header; a word in double quotes may hold spaces
static TextArray line_words(const char *line, Arena *arena)
{
    const char **words = push_array(arena, const char *, strlen(line) / 2 + 1);
    u64 count = 0;
    const char *at = line;
    while (*at)
    {
        while (is_space(*at))
        {
            ++at;
        }
        if (!*at)
        {
            break;
        }
        const bool quoted = *at == '"';
        const char *start = quoted ? at + 1 : at;
        const char *end = start;
        while (*end && (quoted ? *end != '"' : !is_space(*end)))
        {
            ++end;
        }
        words[count++] = copy_part(arena, start, (u64)(end - start));
        at = quoted && *end ? end + 1 : end;
    }
    return TextArray{words, count};
}

// Always zero-terminated; grows by doubling, so as with F64List no temporary memory may be taken in
// that arena while it grows.
struct TextBuilder
{
    Arena *arena;
    char *chars;
    u64 length, capacity;
};
// room for count more characters and the terminator
static void reserve_text(TextBuilder *builder, u64 count)
{
    if (builder->length + count + 1 > builder->capacity)
    {
        u64 capacity = maximum(builder->capacity * 2, (u64)256);
        while (capacity < builder->length + count + 1)
        {
            capacity *= 2;
        }
        char *chars = push_array(builder->arena, char, capacity);
        if (builder->length)
        {
            memcpy(chars, builder->chars, builder->length);
        }
        poison_memory(builder->chars, builder->capacity);
        builder->chars = chars;
        builder->capacity = capacity;
    }
}
static void append_part(TextBuilder *builder, const char *text, u64 count)
{
    reserve_text(builder, count);
    memcpy(builder->chars + builder->length, text, count);
    builder->length += count;
    builder->chars[builder->length] = 0;
}
static void append_text(TextBuilder *builder, const char *text)
{
    append_part(builder, text, strlen(text));
}
__attribute__((format(printf, 2, 3))) static void append_format(TextBuilder *builder, const char *format, ...)
{
    va_list values, again;
    va_start(values, format);
    va_copy(again, values);
    const s32 length = vsnprintf(0, 0, format, values);
    va_end(values);
    if (length > 0)
    {
        reserve_text(builder, (u64)length);
        vsnprintf(builder->chars + builder->length, (u64)length + 1, format, again);
        builder->length += (u64)length;
    }
    va_end(again);
}
static TextBuilder make_text_builder(Arena *arena)
{
    TextBuilder builder = {arena, 0, 0, 0};
    append_part(&builder, "", 0);
    return builder;
}

static const char *trimmed(Arena *arena, const char *text)
{
    const char *first = text;
    while (is_space(*first))
    {
        ++first;
    }
    const char *end = first + strlen(first);
    while (end > first && is_space(end[-1]))
    {
        --end;
    }
    return copy_part(arena, first, (u64)(end - first));
}

// Levenshtein distance; only the first 64 characters of each name count
static u64 edit_distance(const char *a, const char *b)
{
    const u64 a_length = minimum((u64)strlen(a), (u64)64), b_length = minimum((u64)strlen(b), (u64)64);
    u64 row[65];
    for (u64 j = 0; j <= b_length; ++j)
    {
        row[j] = j;
    }
    for (u64 i = 1; i <= a_length; ++i)
    {
        u64 diagonal = row[0];
        row[0] = i;
        for (u64 j = 1; j <= b_length; ++j)
        {
            const u64 above = row[j];
            row[j] = minimum(minimum(row[j] + 1, row[j - 1] + 1), diagonal + (a[i - 1] == b[j - 1] ? 0 : 1));
            diagonal = above;
        }
    }
    return row[b_length];
}

struct LongText
{
    char chars[1024];
};

// appends, truncating at the end of the buffer
__attribute__((format(printf, 2, 3))) static void append_long_text(LongText *text, const char *format, ...)
{
    const u64 used = strlen(text->chars);
    va_list values;
    va_start(values, format);
    vsnprintf(text->chars + used, sizeof(text->chars) - used, format, values);
    va_end(values);
}

// "a, b or c" with last = "or", "a, b and/or c" with last = "and/or"
static LongText names_text(const char *const *names, u64 count, const char *last)
{
    LongText text = {};
    for (u64 i = 0; i < count; ++i)
    {
        if (i > 0 && i + 1 == count)
        {
            append_long_text(&text, " %s %s", last, names[i]);
            continue;
        }
        append_long_text(&text, "%s%s", i ? ", " : "", names[i]);
    }
    return text;
}

#endif
