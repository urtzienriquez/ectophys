#include "parameters.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <stdio.h>
#include <string.h>

#include "../base/files.h"
#include "../base/numbers.h"
#include "../base/text.h"

// whether text holds nothing but spaces, tabs and line ends
static bool is_blank(const char *text)
{
    for (; *text; ++text)
        if (!(*text == ' ' || *text == '\t' || *text == '\r' || *text == '\n'))
            return false;
    return true;
}

// a finite decimal number (also inf for the parameters whose default is infinite: none of
// them is a NaN, and hexadecimal is not taken)
static f64 to_number(const char *key, const char *value, bool infinite_allowed)
{
    u64 used = 0;
    f64 number = 0.0;
    if (read_number(value, &number, &used) && is_blank(value + used) && !strpbrk(value, "xX") && !isnan(number) &&
        (isfinite(number) || infinite_allowed))
        return number;
    fail("parameter %s: not a number: %s", key, value);
    return {};
}

static bool to_bool(const char *key, const char *value)
{
    if (same_text(value, "true") || same_text(value, "TRUE") || same_text(value, "1") || same_text(value, "yes"))
        return true;
    if (same_text(value, "false") || same_text(value, "FALSE") || same_text(value, "0") || same_text(value, "no"))
        return false;
    fail("parameter %s: not true/false: %s", key, value);
    return {};
}

// a list of numbers, comma-separated, in the arena
static Numbers to_numbers(const char *key, const char *value, Arena *arena)
{
    const TextList items = split_text(arena, value, ',');
    f64 *values = push_array(arena, f64, items.count);
    for (u64 item_index = 0; item_index < items.count; ++item_index)
        values[item_index] = to_number(key, trimmed(arena, items.texts[item_index]), false);
    Numbers numbers = {values, items.count};
    return numbers;
}

// comma-separated names, each trimmed, in the arena; empty items dropped ("" is no names)
static TextList to_texts(const char *value, Arena *arena)
{
    const TextList items = split_text(arena, value, ',');
    const char **texts = push_array(arena, const char *, items.count);
    u64 count = 0;
    for (u64 item_index = 0; item_index < items.count; ++item_index)
    {
        const char *name = trimmed(arena, items.texts[item_index]);
        if (name[0])
            texts[count++] = name;
    }
    TextList list = {texts, count};
    return list;
}

// a list written as in a parameter file, "a, b"
static void append_texts(TextBuilder *out, const TextList *list)
{
    for (u64 i = 0; i < list->count; ++i)
    {
        if (i)
            append_text(out, ", ");
        append_text(out, list->texts[i]);
    }
}
static void append_numbers(TextBuilder *out, const Numbers *list)
{
    for (u64 i = 0; i < list->count; ++i)
    {
        if (i)
            append_text(out, ", ");
        append_text(out, number_text(list->values[i]).chars);
    }
}

typedef void SetFunction(Parameters *pars, const char *key, const char *value, Arena *arena);
typedef void GetFunction(const Parameters *pars, TextBuilder *out);  // writes the value at the end of out
typedef bool SameFunction(const Parameters *a, const Parameters *b); // the values are equal

// equal lists of numbers (exactly, not as their text)
static bool same_numbers(const Numbers *a, const Numbers *b)
{
    return a->count == b->count && (a->count == 0 || memcmp(a->values, b->values, a->count * sizeof(f64)) == 0);
}

struct ParameterEntry
{
    const char *name;
    const char *type; // number, numbers, flag, text or texts (a list of names)
    const char *kind; // parameters, settings or environment (parameter_list.h)
    const char *group;
    const char *description;
    SetFunction *set;
    GetFunction *get;
    SameFunction *same; // numbers compared exactly; 0: compared as their text
};

// generated from the list: entry_set_<name> reads the text of a value into the member,
// entry_get_<name> writes the member as text
#define NUMBER(name, kind, group, text, ...)                                                                           \
    static void entry_set_##name(Parameters *pars, const char *k, const char *v, Arena *)                              \
    {                                                                                                                  \
        pars->name = to_number(k, v, isinf((f64)(__VA_ARGS__)));                                                       \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_text(out, number_text(pars->name).chars);                                                               \
    }                                                                                                                  \
    static bool entry_same_##name(const Parameters *a, const Parameters *b)                                            \
    {                                                                                                                  \
        return a->name == b->name;                                                                                     \
    }
#define FLAG(name, kind, group, text, ...)                                                                             \
    static void entry_set_##name(Parameters *pars, const char *k, const char *v, Arena *)                              \
    {                                                                                                                  \
        pars->name = to_bool(k, v);                                                                                    \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_text(out, pars->name ? "true" : "false");                                                               \
    }
#define TEXT(name, kind, group, text, ...)                                                                             \
    static void entry_set_##name(Parameters *pars, const char *, const char *v, Arena *arena)                          \
    {                                                                                                                  \
        pars->name = copy_text(arena, v);                                                                              \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_text(out, pars->name);                                                                                  \
    }
#define NUMBERS(name, kind, group, text, ...)                                                                          \
    static void entry_set_##name(Parameters *pars, const char *k, const char *v, Arena *arena)                         \
    {                                                                                                                  \
        pars->name = to_numbers(k, v, arena);                                                                          \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_numbers(out, &pars->name);                                                                              \
    }                                                                                                                  \
    static bool entry_same_##name(const Parameters *a, const Parameters *b)                                            \
    {                                                                                                                  \
        return same_numbers(&a->name, &b->name);                                                                       \
    }
#define TEXTS(name, kind, group, text, ...)                                                                            \
    static void entry_set_##name(Parameters *pars, const char *, const char *v, Arena *arena)                          \
    {                                                                                                                  \
        pars->name = to_texts(v, arena);                                                                               \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_texts(out, &pars->name);                                                                                \
    }
#define FIELD(type, name, ...)
#define ENTRY(name, kind, type, group, text, set, get)
#include "parameter_list.h"
#undef NUMBER
#undef FLAG
#undef TEXT
#undef NUMBERS
#undef TEXTS
#undef FIELD
#undef ENTRY

// the keys whose value is not one member (ENTRY in parameter_list.h)
static void set_regulation(Parameters *pars, const char *k, const char *v, Arena *arena)
{
    pars->thermoregulation = pars->hydroregulation = false;
    const TextList needs = to_texts(v, arena);
    for (u64 need_index = 0; need_index < needs.count; ++need_index)
    {
        const char *need = needs.texts[need_index];
        if (same_text(need, "temperature"))
        {
            pars->thermoregulation = true;
        }
        else if (same_text(need, "water"))
        {
            pars->hydroregulation = true;
        }
        else
        {
            fail("%s: %s is not one of temperature and/or water", k, need);
            return;
        }
    }
}

static void get_regulation(const Parameters *pars, TextBuilder *out)
{
    append_text(out, pars->thermoregulation && pars->hydroregulation ? "temperature, water"
                     : pars->thermoregulation                        ? "temperature"
                     : pars->hydroregulation                         ? "water"
                                                                     : "");
}

static void set_deb(Parameters *pars, const char *k, const char *v, Arena *)
{
    if (!same_text(v, "none") && !same_text(v, "std") && !same_text(v, "romoli"))
    {
        fail("%s must be none, std or romoli: %s", k, v);
        return;
    }
    pars->deb = !same_text(v, "none");
    pars->deb_model = same_text(v, "romoli") ? "romoli" : "std"; // literals: no copy needed
}

static void get_deb(const Parameters *pars, TextBuilder *out)
{
    append_text(out, pars->deb ? pars->deb_model : "none");
}

static void set_feeding(Parameters *pars, const char *k, const char *v, Arena *)
{
    if (!same_text(v, "direct") && !same_text(v, "stomach"))
    {
        fail("%s must be direct or stomach: %s", k, v);
        return;
    }
    pars->deb_gut = same_text(v, "stomach");
}

static void get_feeding(const Parameters *pars, TextBuilder *out)
{
    append_text(out, pars->deb_gut ? "stomach" : "direct");
}

// every parameter, in the order of parameter_list.h
const ParameterEntry entry_table[] = {
#define NUMBER(name, kind, group, text, ...)                                                                           \
    {#name, "number", kind, group, text, entry_set_##name, entry_get_##name, entry_same_##name},
#define FLAG(name, kind, group, text, ...) {#name, "flag", kind, group, text, entry_set_##name, entry_get_##name, 0},
#define TEXT(name, kind, group, text, ...) {#name, "text", kind, group, text, entry_set_##name, entry_get_##name, 0},
#define NUMBERS(name, kind, group, text, ...)                                                                          \
    {#name, "numbers", kind, group, text, entry_set_##name, entry_get_##name, entry_same_##name},
#define TEXTS(name, kind, group, text, ...) {#name, "texts", kind, group, text, entry_set_##name, entry_get_##name, 0},
#define FIELD(type, name, ...)
#define ENTRY(name, kind, type, group, text, set, get) {#name, type, kind, group, text, set, get, 0},
#include "parameter_list.h"
#undef NUMBER
#undef FLAG
#undef TEXT
#undef NUMBERS
#undef TEXTS
#undef FIELD
#undef ENTRY
};

// never freed: the texts and lists of the defaults
Arena permanent_arena = {};

// NUMBERS and TEXTS read from their text
static Parameters make_default_parameters()
{
    Parameters pars = {};
#define NUMBER(name, kind, group, text, ...) pars.name = __VA_ARGS__;
#define NUMBERS(name, kind, group, text, ...) pars.name = to_numbers(#name, __VA_ARGS__, &permanent_arena);
#define FLAG(name, kind, group, text, ...) pars.name = __VA_ARGS__;
#define TEXT(name, kind, group, text, ...) pars.name = __VA_ARGS__;
#define TEXTS(name, kind, group, text, ...) pars.name = to_texts(__VA_ARGS__, &permanent_arena);
#define FIELD(type, name, ...) pars.name = __VA_ARGS__;
#define ENTRY(name, kind, type, group, text, set, get)
#include "parameter_list.h"
#undef NUMBER
#undef NUMBERS
#undef FLAG
#undef TEXT
#undef TEXTS
#undef FIELD
#undef ENTRY
    return pars;
}
const Parameters parameter_defaults = make_default_parameters();

static Parameters default_parameters()
{
    return parameter_defaults;
}

static const ParameterEntry *find_entry(const char *key)
{
    for (u64 entry_index = 0; entry_index < array_count(entry_table); ++entry_index)
    {
        const ParameterEntry *entry = &entry_table[entry_index];
        if (strcmp(entry->name, key) == 0)
            return entry;
    }
    return 0;
}

static void set_parameter(Parameters *pars, const char *key, const char *value, Arena *arena)
{
    const ParameterEntry *entry = find_entry(key);
    if (entry == 0)
    {
        fail("unknown parameter: %s", key);
        return;
    }
    entry->set(pars, key, value, arena);
}

// what a kind of key (parameter_kind) is, in words
static const char *kind_text(const char *kind)
{
    return strcmp(kind, "parameters") == 0 ? "a parameter of the animal"
           : strcmp(kind, "settings") == 0 ? "a setting of the run"
                                           : "a condition of the environment";
}

inline void read_parameter_file(const char *path, Parameters *pars, const char *kind, Arena *arena)
{
    const char *text = 0;
    u64 size = 0;
    if (!read_entire_file(path, arena, &text, &size))
    {
        fail("cannot open parameter file: %s", path);
        return;
    }
    const char *at = text, *const text_end = text + size;
    s32 line_number = 0;
    while (at < text_end)
    {
        const char *start = at;
        const char *end = end_of_line(start, text_end, &at);
        ++line_number;
        // the line, without its comment ("#" to its end) and its spaces
        char *line = (char *)copy_part(arena, start, (u64)(end - start));
        char *comment = strchr(line, '#');
        if (comment)
            *comment = 0;
        const char *content = trimmed(arena, line);
        if (!content[0])
            continue;
        const char *equals = strchr(content, '=');
        if (!equals)
        {
            fail("%s:%d: expected key = value", path, line_number);
            return;
        }
        const char *key = trimmed(arena, copy_part(arena, content, (u64)(equals - content)));
        if (!find_entry(key))
        {
            fail("%s:%d: unknown parameter: %s", path, line_number, key);
            return;
        }
        if (kind && strcmp(parameter_kind(key), kind) != 0)
        {
            fail("%s:%d: %s is %s, not %s", path, line_number, key, kind_text(parameter_kind(key)), kind_text(kind));
            return;
        }
        set_parameter(pars, key, trimmed(arena, equals + 1), arena);
    }
}

inline const char *describe_parameters(const Parameters *pars, Arena *arena)
{
    TextBuilder out = make_text_builder(arena);
    for (u64 entry_index = 0; entry_index < array_count(entry_table); ++entry_index)
    {
        const ParameterEntry *entry = &entry_table[entry_index];
        append_text(&out, entry->name);
        append_text(&out, " = ");
        entry->get(pars, &out);
        append_text(&out, "\n");
    }
    return out.chars;
}

static const char *parameter_kind(const char *name)
{
    const ParameterEntry *entry = find_entry(name);
    return entry ? entry->kind : 0;
}

static const char *first_difference(const Parameters *a, const Parameters *b, bool (*compared)(const char *name))
{
    Arena arena = {}; // the two values, while they are compared
    const char *different = 0;
    for (u64 entry_index = 0; entry_index < array_count(entry_table) && !different; ++entry_index)
    {
        const ParameterEntry *entry = &entry_table[entry_index];
        if (!compared(entry->name))
            continue;
        if (entry->same)
        {
            if (!entry->same(a, b))
                different = entry->name;
            continue;
        }
        TextBuilder value_a = make_text_builder(&arena), value_b = make_text_builder(&arena);
        entry->get(a, &value_a);
        entry->get(b, &value_b);
        if (!same_text(value_a.chars, value_b.chars))
            different = entry->name;
    }
    free_arena(&arena);
    return different;
}

static const char *parameter_table(const Parameters *pars, Arena *arena)
{
    TextBuilder out = make_text_builder(arena);
    append_text(&out, "name\tkind\ttype\tgroup\tdefault\tdescription\n");
    for (u64 entry_index = 0; entry_index < array_count(entry_table); ++entry_index)
    {
        const ParameterEntry *entry = &entry_table[entry_index];
        append_format(&out, "%s\t%s\t%s\t%s\t", entry->name, entry->kind, entry->type, entry->group);
        entry->get(pars, &out);
        append_format(&out, "\t%s\n", entry->description);
    }
    return out.chars;
}
