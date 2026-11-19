// a food density (deb_X, deb_X_<kind>): it may be unlimited
static bool is_food_density(const char *name)
{
    return strncmp(name, "deb_X", 5) == 0;
}

// The values a number may take: from lowest to highest, each end in them or not; an infinite end
// in them lets the number be infinite (inf). The range of each number is on its line of
// parameter_list.h, by these names.
struct NumberRange
{
    f64 lowest, highest;
    bool lowest_in, highest_in;
};
#define ANY {-INFINITY, INFINITY, false, false}
#define POSITIVE {0.0, INFINITY, false, false}
#define AT_LEAST_ZERO {0.0, INFINITY, true, false}
#define FRACTION {0.0, 1.0, true, true}
#define UNLIMITED {0.0, INFINITY, true, true}
#define RANGE(lowest, highest, lowest_in, highest_in) {lowest, highest, lowest_in, highest_in}

// a range as in mathematics: "(0, inf)", "[0, 1]"
static ShortText range_text(const NumberRange *range)
{
    ShortText text = {};
    snprintf(text.chars, sizeof(text.chars), "%c%g, %g%c", range->lowest_in ? '[' : '(', range->lowest, range->highest,
             range->highest_in ? ']' : ')');
    return text;
}

// a decimal number in its range (NaN, not given, for those whose default is NaN: is_missing_text)
static f64 to_number(const char *key, const char *value, const NumberRange *range, bool missing_allowed)
{
    if (missing_allowed && is_missing_text(value))
    {
        return NAN;
    }
    const bool infinite_allowed =
        (range->lowest_in && isinf(range->lowest)) || (range->highest_in && isinf(range->highest));
    f64 number = 0.0;
    if (!parse_decimal(value, infinite_allowed, &number))
    {
        fail("parameter %s: not a number: %s", key, value);
        return {};
    }
    const bool above = range->lowest_in ? number >= range->lowest : number > range->lowest;
    const bool below = range->highest_in ? number <= range->highest : number < range->highest;
    if (!(above && below))
    {
        fail("%s must be in %s, not %g", key, range_text(range).chars, number);
        return {};
    }
    return number;
}

// a flag written as text: 1 (true, TRUE, 1, yes), 0 (false, FALSE, 0, no), or -1 (neither)
static s32 flag_of_text(const char *value)
{
    if (same_text(value, "true") || same_text(value, "TRUE") || same_text(value, "1") || same_text(value, "yes"))
    {
        return 1;
    }
    if (same_text(value, "false") || same_text(value, "FALSE") || same_text(value, "0") || same_text(value, "no"))
    {
        return 0;
    }
    return -1;
}

static bool to_bool(const char *key, const char *value)
{
    const s32 flag = flag_of_text(value);
    if (flag < 0)
    {
        fail("parameter %s: not true/false: %s", key, value);
    }
    return flag == 1;
}

// a list of numbers, comma-separated, in the arena
static F64Array to_numbers(const char *key, const char *value, Arena *arena)
{
    const TextArray items = split_text(arena, value, ',');
    f64 *values = push_array(arena, f64, items.count);
    for (u64 item_index = 0; item_index < items.count; ++item_index)
    {
        const NumberRange any = ANY;
        values[item_index] = to_number(key, trimmed(arena, items.texts[item_index]), &any, false);
    }
    F64Array numbers = {values, items.count};
    return numbers;
}

// comma-separated names, each trimmed, in the arena; empty items dropped ("" is no names)
static TextArray to_texts(const char *value, Arena *arena)
{
    const TextArray items = split_text(arena, value, ',');
    const char **texts = push_array(arena, const char *, items.count);
    u64 count = 0;
    for (u64 item_index = 0; item_index < items.count; ++item_index)
    {
        const char *name = trimmed(arena, items.texts[item_index]);
        if (name[0])
        {
            texts[count++] = name;
        }
    }
    TextArray list = {texts, count};
    return list;
}

// the keyword of the text among names (its index, the value of its enum), or fails listing them
// ("shape must be allometric, cylinder or ellipsoid")
static u32 to_keyword(const char *key, const char *text, const char *const *names, u64 count)
{
    const u64 keyword = index_of_name(text, names, count);
    if (keyword == count)
    {
        fail("%s must be %s", key, names_text(names, count, "or").chars);
        return {};
    }
    return (u32)keyword;
}

// comma-separated keywords of a family (names, count of them), each once, in the order given
static KeywordArray to_keywords(const char *key, const char *value, const char *const *names, u64 count, Arena *arena)
{
    const TextArray texts = to_texts(value, arena);
    u32 *keywords = push_array(arena, u32, texts.count);
    KeywordArray list = {keywords, 0};
    for (u64 i = 0; i < texts.count; ++i)
    {
        const u32 keyword = (u32)index_of_name(texts.texts[i], names, count);
        if (keyword == count)
        {
            fail("%s: %s is not one of %s", key, texts.texts[i], names_text(names, count, "and/or").chars);
            return {};
        }
        if (has_keyword(&list, keyword))
        {
            fail("%s: %s given more than once", key, texts.texts[i]);
            return {};
        }
        keywords[list.count++] = keyword;
    }
    return list;
}

// a list written as in a parameter file, "a, b"
static void append_texts(TextBuilder *out, const TextArray *list)
{
    for (u64 i = 0; i < list->count; ++i)
    {
        if (i)
        {
            append_text(out, ", ");
        }
        append_text(out, list->texts[i]);
    }
}
static void append_keywords(TextBuilder *out, const KeywordArray *list, const char *const *names)
{
    for (u64 i = 0; i < list->count; ++i)
    {
        if (i)
        {
            append_text(out, ", ");
        }
        append_text(out, names[list->keywords[i]]);
    }
}
static void append_numbers(TextBuilder *out, const F64Array *list)
{
    for (u64 i = 0; i < list->count; ++i)
    {
        if (i)
        {
            append_text(out, ", ");
        }
        append_text(out, exact_number_text(list->numbers[i]).chars);
    }
}

typedef void SetFunction(Parameters *pars, const char *key, const char *value, Arena *arena);
typedef void GetFunction(const Parameters *pars, TextBuilder *out);  // writes the value at the end of out
typedef bool SameFunction(const Parameters *a, const Parameters *b); // the values are equal

// equal lists of numbers (exactly, not as their text)
static bool same_numbers(const F64Array *a, const F64Array *b)
{
    return a->count == b->count && (a->count == 0 || memcmp(a->numbers, b->numbers, a->count * sizeof(f64)) == 0);
}

struct ParameterEntry
{
    const char *name;
    const char *type;  // number, numbers, flag, text, texts, keyword or keywords
    const char *group; // animal_parameters, run_settings or environment_conditions (parameter_list.h)
    const char *topic;
    const char *description;
    SetFunction *set;
    GetFunction *get;
    SameFunction *same;       // numbers compared exactly; 0: compared as their text
    NumberRange range;        // of a number
    const char *const *names; // of a keyword or keywords: the words of its family, name_count of them
    u64 name_count;
};

// generated from the list: entry_set_<name> reads the text of a value into the member,
// entry_get_<name> writes the member as text
#define NUMBER(name, group, topic, description, default_value, range)                                                  \
    static void entry_set_##name(Parameters *pars, const char *key, const char *value, Arena *)                        \
    {                                                                                                                  \
        const NumberRange allowed = range;                                                                             \
        pars->name = to_number(key, value, &allowed, isnan((f64)(default_value)));                                     \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_text(out, exact_number_text(pars->name).chars);                                                         \
    }                                                                                                                  \
    static bool entry_same_##name(const Parameters *a, const Parameters *b)                                            \
    {                                                                                                                  \
        return a->name == b->name || (isnan(a->name) && isnan(b->name));                                               \
    }
#define FLAG(name, group, topic, description, ...)                                                                     \
    static void entry_set_##name(Parameters *pars, const char *key, const char *value, Arena *)                        \
    {                                                                                                                  \
        pars->name = to_bool(key, value);                                                                              \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_text(out, pars->name ? "true" : "false");                                                               \
    }
#define TEXT(name, group, topic, description, ...)                                                                     \
    static void entry_set_##name(Parameters *pars, const char *, const char *value, Arena *arena)                      \
    {                                                                                                                  \
        pars->name = copy_text(arena, value);                                                                          \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_text(out, pars->name);                                                                                  \
    }
#define NUMBERS(name, group, topic, description, ...)                                                                  \
    static void entry_set_##name(Parameters *pars, const char *key, const char *value, Arena *arena)                   \
    {                                                                                                                  \
        pars->name = to_numbers(key, value, arena);                                                                    \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_numbers(out, &pars->name);                                                                              \
    }                                                                                                                  \
    static bool entry_same_##name(const Parameters *a, const Parameters *b)                                            \
    {                                                                                                                  \
        return same_numbers(&a->name, &b->name);                                                                       \
    }
#define TEXTS(name, group, topic, description, ...)                                                                    \
    static void entry_set_##name(Parameters *pars, const char *, const char *value, Arena *arena)                      \
    {                                                                                                                  \
        pars->name = to_texts(value, arena);                                                                           \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_texts(out, &pars->name);                                                                                \
    }
#define KEYWORD(name, Type, ...)                                                                                       \
    static void entry_set_##name(Parameters *pars, const char *key, const char *value, Arena *)                        \
    {                                                                                                                  \
        pars->name = (Type)to_keyword(key, value, Type##_names, Type##_count);                                         \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_text(out, Type##_names[pars->name]);                                                                    \
    }
#define KEYWORDS(name, Type, ...)                                                                                      \
    static void entry_set_##name(Parameters *pars, const char *key, const char *value, Arena *arena)                   \
    {                                                                                                                  \
        pars->name = to_keywords(key, value, Type##_names, Type##_count, arena);                                       \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_keywords(out, &pars->name, Type##_names);                                                               \
    }
#include "parameter_list.h"
#undef NUMBER
#undef FLAG
#undef TEXT
#undef NUMBERS
#undef TEXTS
#undef KEYWORD
#undef KEYWORDS

// every parameter, in the order of parameter_list.h
const ParameterEntry entry_table[] = {
#define NUMBER(name, group, topic, description, default_value, range)                                                  \
    {#name, "number", group, topic, description, entry_set_##name, entry_get_##name, entry_same_##name, range, 0, 0},
#define FLAG(name, group, topic, description, ...)                                                                     \
    {#name, "flag", group, topic, description, entry_set_##name, entry_get_##name, 0, {}, 0, 0},
#define TEXT(name, group, topic, description, ...)                                                                     \
    {#name, "text", group, topic, description, entry_set_##name, entry_get_##name, 0, {}, 0, 0},
#define NUMBERS(name, group, topic, description, ...)                                                                  \
    {#name, "numbers", group, topic, description, entry_set_##name, entry_get_##name, entry_same_##name, {}, 0, 0},
#define TEXTS(name, group, topic, description, ...)                                                                    \
    {#name, "texts", group, topic, description, entry_set_##name, entry_get_##name, 0, {}, 0, 0},
// (clang-format would align the fields of these two as a table)
// clang-format off
#define KEYWORD(name, Type, group, topic, description, ...)                                                            \
    {#name, "keyword", group, topic, description, entry_set_##name, entry_get_##name, 0, {},                           \
     Type##_names, Type##_count},
#define KEYWORDS(name, Type, group, topic, description, ...)                                                           \
    {#name, "keywords", group, topic, description, entry_set_##name, entry_get_##name, 0, {},                          \
     Type##_names, Type##_count},
// clang-format on
#include "parameter_list.h"
#undef NUMBER
#undef FLAG
#undef TEXT
#undef NUMBERS
#undef TEXTS
#undef KEYWORD
#undef KEYWORDS
};

// never freed: the texts and lists of the defaults
Arena permanent_arena = {};

// NUMBERS, TEXTS and KEYWORDS read from their text
static Parameters make_default_parameters()
{
    Parameters pars = {};
#define NUMBER(name, group, topic, description, default_value, range) pars.name = default_value;
#define NUMBERS(name, group, topic, description, ...) pars.name = to_numbers(#name, __VA_ARGS__, &permanent_arena);
#define FLAG(name, group, topic, description, ...) pars.name = __VA_ARGS__;
#define TEXT(name, group, topic, description, ...) pars.name = __VA_ARGS__;
#define TEXTS(name, group, topic, description, ...) pars.name = to_texts(__VA_ARGS__, &permanent_arena);
#define KEYWORD(name, Type, group, topic, description, keyword) pars.name = Type##_##keyword;
#define KEYWORDS(name, Type, group, topic, description, ...)                                                           \
    pars.name = to_keywords(#name, __VA_ARGS__, Type##_names, Type##_count, &permanent_arena);
#include "parameter_list.h"
#undef NUMBER
#undef NUMBERS
#undef FLAG
#undef TEXT
#undef TEXTS
#undef KEYWORD
#undef KEYWORDS
    return pars;
}
const Parameters parameter_defaults = make_default_parameters();
#undef ANY
#undef POSITIVE
#undef AT_LEAST_ZERO
#undef FRACTION
#undef UNLIMITED
#undef RANGE

static Parameters default_parameters()
{
    return parameter_defaults;
}

static const ParameterEntry *find_entry(const char *key)
{
    for (u64 entry_index = 0; entry_index < array_count(entry_table); ++entry_index)
    {
        const ParameterEntry *entry = &entry_table[entry_index];
        if (same_text(entry->name, key))
        {
            return entry;
        }
    }
    return 0;
}

static void set_parameter(Parameters *pars, const char *key, const char *value, Arena *arena)
{
    if (check_value_name(key, 0, ""))
    {
        find_entry(key)->set(pars, key, value, arena);
    }
}

// what a parameter of a group (parameter_group) is, in words
static const char *group_text(const char *group)
{
    return same_text(group, "animal_parameters") ? "an animal parameter"
           : same_text(group, "run_settings")    ? "a run setting"
                                                 : "an environment condition";
}

// what gives the parameters of a group: in R and Julia (a caller named), or on the command line
static const char *given_in(const char *group, bool command_line)
{
    if (command_line)
    {
        return same_text(group, "animal_parameters") ? "the parameter file"
               : same_text(group, "run_settings")    ? "the settings file"
                                                     : "the environment (a column of its table, or environment.txt)";
    }
    return same_text(group, "animal_parameters") ? "model_parameters()"
           : same_text(group, "run_settings")    ? "model_settings()"
                                                 : "model_environment()";
}

static bool check_value_name(const char *name, const char *group, const char *caller)
{
    const ParameterEntry *entry = find_entry(name);
    if (!entry)
    {
        // the closest names, up to a quarter of the name's letters away, the closest first
        LongText close = {};
        const u64 most = maximum((u64)1, (u64)strlen(name) / 4);
        u64 shown = 0;
        for (u64 distance = 1; distance <= most && shown < 5; ++distance)
        {
            for (u64 i = 0; i < array_count(entry_table) && shown < 5; ++i)
            {
                if (edit_distance(name, entry_table[i].name) == distance)
                {
                    append_long_text(&close, "%s%s", shown++ ? ", " : " (did you mean ", entry_table[i].name);
                }
            }
        }
        append_long_text(&close, "%s", shown ? "?)" : "");
        fail("%s%sunknown name %s%s; see model_values() (or ectophys --defaults)", caller, caller[0] ? ": " : "", name,
             close.chars);
        return false;
    }
    if (group && !same_text(entry->group, group))
    {
        fail("%s%s%s is %s, not %s: give it in %s", caller, caller[0] ? ": " : "", name, group_text(entry->group),
             group_text(group), given_in(entry->group, !caller[0]));
        return false;
    }
    return true;
}

static ValueLines read_value_lines(const char *path, Arena *arena)
{
    ContentLines content_lines = {};
    if (!read_content_lines(path, arena, &content_lines))
    {
        fail("cannot open parameter file: %s", path);
        return {};
    }
    ValueLines lines = {push_array(arena, ValueLine, content_lines.count), 0};
    for (u64 line_index = 0; line_index < content_lines.count; ++line_index)
    {
        const char *content = content_lines.lines[line_index].text;
        const s32 line_number = content_lines.lines[line_index].number;
        ValueLine *value_line = &lines.lines[lines.count++];
        value_line->number = line_number;
        const u64 length = strlen(content);
        if (content[0] == '[' && content[length - 1] == ']')
        {
            value_line->key = 0;
            value_line->value = trimmed(arena, copy_part(arena, content + 1, length - 2));
            continue;
        }
        const char *equals = strchr(content, '=');
        if (!equals)
        {
            fail("%s:%d: expected key = value", path, line_number);
            return {};
        }
        value_line->key = trimmed(arena, copy_part(arena, content, (u64)(equals - content)));
        value_line->value = trimmed(arena, equals + 1);
        // a key once per section (a second would silently replace the first)
        for (u64 i = lines.count - 1; i-- > 0 && lines.lines[i].key;)
        {
            if (same_text(lines.lines[i].key, value_line->key))
            {
                fail("%s:%d: %s given twice (also line %d)", path, line_number, value_line->key, lines.lines[i].number);
                return {};
            }
        }
    }
    return lines;
}

static ValueLines read_plain_value_lines(const char *path, Arena *arena)
{
    const ValueLines lines = read_value_lines(path, arena);
    for (u64 i = 0; i < lines.count; ++i)
    {
        if (!lines.lines[i].key)
        {
            fail("%s:%d: a section ([%s]) belongs in a life cycle file", path, lines.lines[i].number,
                 lines.lines[i].value);
            return {};
        }
    }
    return lines;
}

static void set_parameter_line(Parameters *pars, const char *path, const ValueLine *line, const char *group,
                               Arena *arena)
{
    if (check_value_name(line->key, group, ""))
    {
        find_entry(line->key)->set(pars, line->key, line->value, arena);
    }
    if (failed())
    {
        add_to_error(" (%s:%d)", path, line->number);
    }
}

// whether a value differs between a and b: numbers exactly (entry->same), other values as text
static bool values_differ(const ParameterEntry *entry, const Parameters *a, const Parameters *b, Arena *arena)
{
    if (entry->same)
    {
        return !entry->same(a, b);
    }
    TextBuilder value_a = make_text_builder(arena), value_b = make_text_builder(arena);
    entry->get(a, &value_a);
    entry->get(b, &value_b);
    return !same_text(value_a.chars, value_b.chars);
}

static const char *describe_parameters(const Parameters *pars, const char *group, bool changed_only, Arena *arena)
{
    const Parameters defaults = default_parameters();
    TextBuilder out = make_text_builder(arena);
    for (u64 entry_index = 0; entry_index < array_count(entry_table); ++entry_index)
    {
        const ParameterEntry *entry = &entry_table[entry_index];
        if (group && !same_text(entry->group, group))
        {
            continue;
        }
        if (changed_only && !values_differ(entry, pars, &defaults, arena))
        {
            continue;
        }
        TextBuilder value = make_text_builder(arena);
        entry->get(pars, &value);
        append_format(&out, "%s = %s\n", entry->name, value.chars);
    }
    return out.chars;
}

static const char *parameter_group(const char *name)
{
    const ParameterEntry *entry = find_entry(name);
    return entry ? entry->group : 0;
}

static const char *first_difference(const Parameters *a, const Parameters *b, bool (*compared)(const char *name))
{
    Arena arena = {}; // the two values, while they are compared
    const char *different = 0;
    for (u64 entry_index = 0; entry_index < array_count(entry_table) && !different; ++entry_index)
    {
        const ParameterEntry *entry = &entry_table[entry_index];
        if (compared(entry->name) && values_differ(entry, a, b, &arena))
        {
            different = entry->name;
        }
    }
    free_arena(&arena);
    return different;
}

static bool is_hourly_condition(const char *name)
{
    return is_food_density(name) || same_text(name, "drinking_water_available");
}

static const char *parameter_table(const Parameters *pars, Arena *arena)
{
    TextBuilder out = make_text_builder(arena);
    append_text(&out, "name\tgroup\ttype\ttopic\thourly\tdefault\tallowed\tdescription\n");
    for (u64 entry_index = 0; entry_index < array_count(entry_table); ++entry_index)
    {
        const ParameterEntry *entry = &entry_table[entry_index];
        append_format(&out, "%s\t%s\t%s\t%s\t%s\t", entry->name, entry->group, entry->type, entry->topic,
                      is_hourly_condition(entry->name) ? "true" : "false");
        entry->get(pars, &out);
        // the values it may take: a number's range, a keyword's words, a flag's two
        append_text(&out, "\t");
        if (same_text(entry->type, "number"))
        {
            append_text(&out, range_text(&entry->range).chars);
        }
        else if (entry->names)
        {
            append_text(
                &out, names_text(entry->names, entry->name_count, same_text(entry->type, "keywords") ? "and/or" : "or")
                          .chars);
        }
        else if (same_text(entry->type, "flag"))
        {
            append_text(&out, "true, false");
        }
        append_format(&out, "\t%s\n", entry->description);
    }
    return out.chars;
}

inline const char *exact_value_text(const char *key, const char *value, Arena *arena)
{
    const ParameterEntry *entry = find_entry(key);
    if (entry && same_text(entry->type, "flag") && flag_of_text(value) >= 0)
    {
        return flag_of_text(value) ? "true" : "false";
    }
    if (!entry || !(same_text(entry->type, "number") || same_text(entry->type, "numbers")))
    {
        return value;
    }
    const TextArray parts = split_text(arena, value, ',');
    TextBuilder text = make_text_builder(arena);
    for (u64 i = 0; i < parts.count; ++i)
    {
        f64 number = 0.0;
        if (!parse_decimal(parts.texts[i], false, &number))
        {
            return value; // not numbers: as written (refused where it is read)
        }
        append_format(&text, "%s%s", i ? ", " : "", exact_number_text(number).chars);
    }
    return text.chars;
}
