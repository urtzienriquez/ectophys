// Text in arenas and by value: copies, comparison, splitting into items and words, building
// (TextBuilder in an arena, LongText by value) and the lists of names written in messages.

#ifndef ECTOPHYS_BASE_TEXT_H
#define ECTOPHYS_BASE_TEXT_H

#include "types.h"

#include <stdarg.h>
#include <stdio.h>
#include <string.h>

#include "arena.h"

// a copy of text in the arena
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

// the index of name among the count names (count: none)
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

// a value not given (NaN): empty, NA (R), NaN or nan, in a CSV field or a parameter's value
static bool is_missing_text(const char *text)
{
    return !text[0] || same_text(text, "NA") || same_text(text, "NaN") || same_text(text, "nan");
}

const u64 max_name_size = 64; // names of body states and periods: 63 characters
// text copied into a name of size bytes (its 0 included); false if it does not fit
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

// the copy of count characters of text, with its 0, in the arena
static const char *copy_part(Arena *arena, const char *text, u64 count)
{
    char *copy = push_array(arena, char, count + 1);
    memcpy(copy, text, count);
    copy[count] = 0;
    return copy;
}

// the items of text between the separators, in the arena; a last item that is empty is
// dropped, so that "a,b," is a and b, and "" is no item
static TextList split_text(Arena *arena, const char *text, char separator)
{
    u64 most = 1;
    for (const char *c = text; *c; ++c)
    {
        most += *c == separator;
    }
    TextList items = {push_array(arena, const char *, most), 0};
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

// the words of a line (of a batch file, or a section header; a word in double quotes may hold
// spaces), in the arena
static TextList line_words(const char *line, Arena *arena)
{
    const char **words = push_array(arena, const char *, strlen(line) / 2 + 1);
    u64 count = 0;
    const char *at = line;
    while (*at)
    {
        while (*at == ' ' || *at == '\t')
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
        while (*end && (quoted ? *end != '"' : (*end != ' ' && *end != '\t')))
        {
            ++end;
        }
        words[count++] = copy_part(arena, start, (u64)(end - start));
        at = quoted && *end ? end + 1 : end;
    }
    return TextList{words, count};
}

// Text written piece by piece into an arena, always ended by its 0; it grows by doubling (as
// F64List: no temporary memory may be taken in that arena while it grows).
struct TextBuilder
{
    Arena *arena;
    char *chars;
    u64 length, capacity;
};
// room for count more characters and the 0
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
        poison_memory(builder->chars, builder->capacity); // the old text, unused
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
// formatted as printf does, whatever its length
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
// an empty text in the arena
static TextBuilder make_text_builder(Arena *arena)
{
    TextBuilder builder = {arena, 0, 0, 0};
    append_part(&builder, "", 0);
    return builder;
}

// a space, tab or line end (the whitespace of every text read)
static bool is_space(char character)
{
    return character == ' ' || character == '\t' || character == '\n' || character == '\r' || character == '\v' ||
           character == '\f';
}

// text without its leading and trailing whitespace, copied into the arena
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

// Levenshtein's edit distance between two names (insertions, deletions and substitutions), at most
// 64 characters of each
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

// A longer text held by value (a list of names in a message, a place described).
struct LongText
{
    char chars[1024];
};

// formatted as printf does, after what text holds (cut at its end)
__attribute__((format(printf, 2, 3))) static void append_long_text(LongText *text, const char *format, ...)
{
    const u64 used = strlen(text->chars);
    va_list values;
    va_start(values, format);
    vsnprintf(text->chars + used, sizeof(text->chars) - used, format, values);
    va_end(values);
}

// the names of an option family as its error message lists them: "a, b or c" (last: "or"),
// "a, b and/or c" (last: "and/or")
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
