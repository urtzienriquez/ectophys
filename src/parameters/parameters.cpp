#include "parameters.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <string.h>

#include "../base/files.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "../environment/microhabitats.h"
#include "options.h"

// whether text holds nothing but whitespace
static bool is_blank(const char *text)
{
    for (; *text; ++text)
    {
        if (!is_space(*text))
        {
            return false;
        }
    }
    return true;
}

static bool read_decimal(const char *text, bool infinite_allowed, f64 *number)
{
    u64 used = 0;
    return read_number(text, number, &used) && is_blank(text + used) && !strpbrk(text, "xX") && !isnan(*number) &&
           (isfinite(*number) || infinite_allowed);
}

// a food density (deb_X, deb_X_<kind>): it may be unlimited
static bool is_food_density(const char *name)
{
    return strncmp(name, "deb_X", 5) == 0;
}

// a finite decimal number (also inf for the parameters whose default is infinite, and food)
static f64 to_number(const char *key, const char *value, bool infinite_allowed)
{
    f64 number = 0.0;
    if (read_decimal(value, infinite_allowed, &number))
    {
        return number;
    }
    fail("parameter %s: not a number: %s", key, value);
    return {};
}

static bool to_bool(const char *key, const char *value)
{
    if (same_text(value, "true") || same_text(value, "TRUE") || same_text(value, "1") || same_text(value, "yes"))
    {
        return true;
    }
    if (same_text(value, "false") || same_text(value, "FALSE") || same_text(value, "0") || same_text(value, "no"))
    {
        return false;
    }
    fail("parameter %s: not true/false: %s", key, value);
    return {};
}

// a list of numbers, comma-separated, in the arena
static Numbers to_numbers(const char *key, const char *value, Arena *arena)
{
    const TextList items = split_text(arena, value, ',');
    f64 *values = push_array(arena, f64, items.count);
    for (u64 item_index = 0; item_index < items.count; ++item_index)
    {
        values[item_index] = to_number(key, trimmed(arena, items.texts[item_index]), false);
    }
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
        {
            texts[count++] = name;
        }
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
        {
            append_text(out, ", ");
        }
        append_text(out, list->texts[i]);
    }
}
static void append_numbers(TextBuilder *out, const Numbers *list)
{
    for (u64 i = 0; i < list->count; ++i)
    {
        if (i)
        {
            append_text(out, ", ");
        }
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
    static void entry_set_##name(Parameters *pars, const char *key, const char *value, Arena *)                        \
    {                                                                                                                  \
        pars->name = to_number(key, value, isinf((f64)(__VA_ARGS__)) || is_food_density(#name));                       \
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
    static void entry_set_##name(Parameters *pars, const char *key, const char *value, Arena *)                        \
    {                                                                                                                  \
        pars->name = to_bool(key, value);                                                                              \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_text(out, pars->name ? "true" : "false");                                                               \
    }
#define TEXT(name, kind, group, text, ...)                                                                             \
    static void entry_set_##name(Parameters *pars, const char *, const char *value, Arena *arena)                      \
    {                                                                                                                  \
        pars->name = copy_text(arena, value);                                                                          \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_text(out, pars->name);                                                                                  \
    }
#define NUMBERS(name, kind, group, text, ...)                                                                          \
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
#define TEXTS(name, kind, group, text, ...)                                                                            \
    static void entry_set_##name(Parameters *pars, const char *, const char *value, Arena *arena)                      \
    {                                                                                                                  \
        pars->name = to_texts(value, arena);                                                                           \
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
static void set_regulation(Parameters *pars, const char *key, const char *value, Arena *arena)
{
    pars->thermoregulation = pars->hydroregulation = false;
    const TextList needs = to_texts(value, arena);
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
            fail("%s: %s is not one of temperature and/or water", key, need);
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

// none, or a DEB model (checked with the energy budget's names, deb_model_names)
static void set_deb(Parameters *pars, const char *, const char *value, Arena *arena)
{
    pars->deb = !same_text(value, "none");
    if (pars->deb)
    {
        pars->deb_model = copy_text(arena, value);
    }
}

static void get_deb(const Parameters *pars, TextBuilder *out)
{
    append_text(out, pars->deb ? pars->deb_model : "none");
}

static void set_feeding(Parameters *pars, const char *key, const char *value, Arena *)
{
    if (!same_text(value, "direct") && !same_text(value, "stomach"))
    {
        fail("%s must be direct or stomach: %s", key, value);
        return;
    }
    pars->deb_gut = same_text(value, "stomach");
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
        if (same_text(entry->name, key))
        {
            return entry;
        }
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
    return same_text(kind, "parameters") ? "a parameter of the animal"
           : same_text(kind, "settings") ? "a setting of the run"
                                         : "a condition of the environment";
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

static void set_parameter_line(Parameters *pars, const char *path, const ValueLine *line, const char *kind,
                               Arena *arena)
{
    const ParameterEntry *entry = find_entry(line->key);
    if (!entry)
    {
        fail("%s:%d: unknown parameter: %s", path, line->number, line->key);
        return;
    }
    if (kind && !same_text(entry->kind, kind))
    {
        fail("%s:%d: %s is %s, not %s", path, line->number, line->key, kind_text(entry->kind), kind_text(kind));
        return;
    }
    entry->set(pars, line->key, line->value, arena);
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
        {
            continue;
        }
        if (entry->same)
        {
            if (!entry->same(a, b))
            {
                different = entry->name;
            }
            continue;
        }
        TextBuilder value_a = make_text_builder(&arena), value_b = make_text_builder(&arena);
        entry->get(a, &value_a);
        entry->get(b, &value_b);
        if (!same_text(value_a.chars, value_b.chars))
        {
            different = entry->name;
        }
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

static void check_parameter_values(const Parameters *pars)
{
    if (pars->blood_flow_heating_g_kg_s < 0.0 || pars->blood_flow_cooling_g_kg_s < 0.0 ||
        pars->blood_flow_appendage_heating_g_kg_s < 0.0 || pars->blood_flow_appendage_cooling_g_kg_s < 0.0 ||
        pars->appendage_tissue_conductance_W_K < 0.0)
    {
        fail("blood flows and appendage_tissue_conductance_W_K must not be negative");
        return;
    }
    if (!(pars->exhaled_temperature_fraction >= 0.0 && pars->exhaled_temperature_fraction <= 1.0))
    {
        fail("exhaled_temperature_fraction must be between 0 and 1");
        return;
    }
    // the parameters that must be positive, each written once: its value and its name come from
    // the one list, so they cannot get out of step
#define POSITIVE_PARAMETERS(X)                                                                                         \
    X(standard_mass_g)                                                                                                 \
    X(specific_heat_J_kg_K)                                                                                            \
    X(substrate_depth_m) X(oxygen_extraction_percent) X(tissue_conductivity_W_m_K) X(body_density_kg_m3)
#define POSITIVE_VALUE(name) pars->name,
#define POSITIVE_NAME(name) #name,
    const f64 positive_values[] = {POSITIVE_PARAMETERS(POSITIVE_VALUE)};
    const char *const positive_names[] = {POSITIVE_PARAMETERS(POSITIVE_NAME)};
#undef POSITIVE_PARAMETERS
#undef POSITIVE_VALUE
#undef POSITIVE_NAME
    for (u64 i = 0; i < array_count(positive_values); ++i)
    {
        if (!(positive_values[i] > 0.0))
        {
            fail("%s must be positive: %g", positive_names[i], positive_values[i]);
            return;
        }
    }
    // and those that are fractions, 0 to 1
    // clang-format would wrap the list
    // clang-format off
#define FRACTION_PARAMETERS(X)                                                                                         \
    X(solar_absorptivity) X(longwave_absorptivity) X(longwave_emissivity) X(ground_emissivity) X(view_factor)          \
    X(skin_wet_fraction) X(eyes_area_fraction) X(submerged_fraction) X(water_depth_fraction)
    // clang-format on
#define FRACTION_VALUE(name) pars->name,
#define FRACTION_NAME(name) #name,
    const f64 fraction_values[] = {FRACTION_PARAMETERS(FRACTION_VALUE)};
    const char *const fraction_names[] = {FRACTION_PARAMETERS(FRACTION_NAME)};
#undef FRACTION_PARAMETERS
#undef FRACTION_VALUE
#undef FRACTION_NAME
    for (u64 i = 0; i < array_count(fraction_values); ++i)
    {
        if (!(fraction_values[i] >= 0.0 && fraction_values[i] <= 1.0))
        {
            fail("%s must be between 0 and 1: %g", fraction_names[i], fraction_values[i]);
            return;
        }
    }
    if (!(pars->hydration_initial > 0.0 && pars->hydration_initial <= 1.0))
    {
        fail("hydration_initial must be above 0 and at most 1: %g", pars->hydration_initial);
        return;
    }
    if (!(pars->shade_percent >= 0.0 && pars->shade_percent <= 100.0))
    {
        fail("shade_percent must be between 0 and 100: %g", pars->shade_percent);
        return;
    }
    // the values of a microclimate (R moves them there from a micro output): given elsewhere,
    // they would be ignored
    static const Parameters defaults = default_parameters();
    const char *microclimate_value = pars->solar_diffuse_fraction != defaults.solar_diffuse_fraction
                                         ? "solar_diffuse_fraction"
                                     : pars->temperature_water_profile_C.count > 0 ? "temperature_water_profile_C"
                                     : pars->water_depth_cm.count > 0              ? "water_depth_cm"
                                     : pars->water_ice_m.count > 0                 ? "water_ice_m"
                                                                                   : 0;
    if (microclimate_value)
    {
        fail("%s is a value of the microclimate: give it with the microclimate (R: a micro output and its pond; "
             "Julia: the microclimate's Dict; the command line: the folder's files)",
             microclimate_value);
        return;
    }
    // the food density of each kind of place: -1 (that of deb_X) or a density
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        const f64 food = pars->*deb_X_of_kind[kind];
        if (!(food == -1.0 || food >= 0.0))
        {
            fail("%s must be at least 0 (inf = unlimited), or -1 for deb_X: %g", deb_X_names[kind], food);
            return;
        }
    }
    if (!(pars->hydration_lethal >= 0.0 && pars->hydration_lethal < 1.0))
    {
        fail("hydration_lethal must be at least 0 and below 1");
        return;
    }
}
