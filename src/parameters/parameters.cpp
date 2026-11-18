#include "parameters.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <string.h>

#include "../animal/body_states.h"
#include "../base/files.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "../environment/microhabitats.h"
#include "../physics/constants.h"
#include "options.h"

// a food density (deb_X, deb_X_<kind>): it may be unlimited
static bool is_food_density(const char *name)
{
    return strncmp(name, "deb_X", 5) == 0;
}

// a finite decimal number (also inf for the parameters whose default is infinite, and food; NaN, not
// given, for those whose default is NaN: is_missing_text)
static f64 to_number(const char *key, const char *value, bool infinite_allowed, bool missing_allowed)
{
    if (missing_allowed && is_missing_text(value))
    {
        return NAN;
    }
    f64 number = 0.0;
    if (parse_decimal(value, infinite_allowed, &number))
    {
        return number;
    }
    fail("parameter %s: not a number: %s", key, value);
    return {};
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
        values[item_index] = to_number(key, trimmed(arena, items.texts[item_index]), false, false);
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
static void append_numbers(TextBuilder *out, const F64Array *list)
{
    for (u64 i = 0; i < list->count; ++i)
    {
        if (i)
        {
            append_text(out, ", ");
        }
        append_text(out, exact_number_text(list->values[i]).chars);
    }
}

typedef void SetFunction(Parameters *pars, const char *key, const char *value, Arena *arena);
typedef void GetFunction(const Parameters *pars, TextBuilder *out);  // writes the value at the end of out
typedef bool SameFunction(const Parameters *a, const Parameters *b); // the values are equal

// equal lists of numbers (exactly, not as their text)
static bool same_numbers(const F64Array *a, const F64Array *b)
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
        pars->name =                                                                                                   \
            to_number(key, value, isinf((f64)(__VA_ARGS__)) || is_food_density(#name), isnan((f64)(__VA_ARGS__)));     \
    }                                                                                                                  \
    static void entry_get_##name(const Parameters *pars, TextBuilder *out)                                             \
    {                                                                                                                  \
        append_text(out, exact_number_text(pars->name).chars);                                                         \
    }                                                                                                                  \
    static bool entry_same_##name(const Parameters *a, const Parameters *b)                                            \
    {                                                                                                                  \
        return a->name == b->name || (isnan(a->name) && isnan(b->name));                                               \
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
    const TextArray needs = to_texts(value, arena);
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
    if (check_value_name(key, 0, ""))
    {
        find_entry(key)->set(pars, key, value, arena);
    }
}

// what a kind of key (parameter_kind) is, in words
static const char *kind_text(const char *kind)
{
    return same_text(kind, "parameters") ? "a parameter of the animal"
           : same_text(kind, "settings") ? "a setting of the run"
                                         : "a condition of the environment";
}

// what gives a kind of value: in R and Julia (a caller named), or on the command line
static const char *given_in(const char *kind, bool command_line)
{
    if (command_line)
    {
        return same_text(kind, "parameters") ? "the parameter file"
               : same_text(kind, "settings") ? "the settings file"
                                             : "the environment (a column of its table, or environment.txt)";
    }
    return same_text(kind, "parameters") ? "model_parameters()"
           : same_text(kind, "settings") ? "model_settings()"
                                         : "model_environment()";
}

static bool check_value_name(const char *name, const char *kind, const char *caller)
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
    if (kind && !same_text(entry->kind, kind))
    {
        fail("%s%s%s is %s, not %s: give it in %s", caller, caller[0] ? ": " : "", name, kind_text(entry->kind),
             kind_text(kind), given_in(entry->kind, !caller[0]));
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

static void set_parameter_line(Parameters *pars, const char *path, const ValueLine *line, const char *kind,
                               Arena *arena)
{
    if (!check_value_name(line->key, kind, ""))
    {
        add_to_error(" (%s:%d)", path, line->number);
        return;
    }
    find_entry(line->key)->set(pars, line->key, line->value, arena);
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

static const char *describe_parameters(const Parameters *pars, const char *kind, bool changed_only, Arena *arena)
{
    const Parameters defaults = default_parameters();
    TextBuilder out = make_text_builder(arena);
    for (u64 entry_index = 0; entry_index < array_count(entry_table); ++entry_index)
    {
        const ParameterEntry *entry = &entry_table[entry_index];
        if (kind && !same_text(entry->kind, kind))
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
    append_text(&out, "name\tkind\ttype\tgroup\thourly\tdefault\tdescription\n");
    for (u64 entry_index = 0; entry_index < array_count(entry_table); ++entry_index)
    {
        const ParameterEntry *entry = &entry_table[entry_index];
        append_format(&out, "%s\t%s\t%s\t%s\t%s\t", entry->name, entry->kind, entry->type, entry->group,
                      is_hourly_condition(entry->name) ? "true" : "false");
        entry->get(pars, &out);
        append_format(&out, "\t%s\n", entry->description);
    }
    return out.chars;
}

// The range of a numeric parameter: from lowest to highest, each end in the range or not.
struct ParameterRange
{
    f64 Parameters::*parameters_member;
    const char *name;
    f64 lowest, highest;
    bool lowest_in, highest_in;
};
#define POSITIVE(name) {&Parameters::name, #name, 0.0, INFINITY, false, true},
#define AT_LEAST_ZERO(name) {&Parameters::name, #name, 0.0, INFINITY, true, true},
#define FRACTION(name) {&Parameters::name, #name, 0.0, 1.0, true, true},
const ParameterRange parameter_ranges[] = {
    // clang-format off
    POSITIVE(standard_mass_g) POSITIVE(specific_heat_J_kg_K) POSITIVE(substrate_depth_m)
    POSITIVE(tissue_conductivity_W_m_K) POSITIVE(body_density_kg_m3)
    FRACTION(solar_absorptivity) FRACTION(longwave_absorptivity) FRACTION(longwave_emissivity)
    FRACTION(drinking_water_available) FRACTION(ground_emissivity) FRACTION(view_factor) FRACTION(skin_wet_fraction) FRACTION(eyes_area_fraction)
    FRACTION(submerged_fraction) FRACTION(water_depth_fraction) FRACTION(exhaled_temperature_fraction)
    AT_LEAST_ZERO(water_speed_m_s) AT_LEAST_ZERO(blood_flow_heating_g_kg_s) AT_LEAST_ZERO(blood_flow_cooling_g_kg_s)
    AT_LEAST_ZERO(blood_flow_appendage_heating_g_kg_s) AT_LEAST_ZERO(blood_flow_appendage_cooling_g_kg_s)
    AT_LEAST_ZERO(appendage_tissue_conductance_W_K) AT_LEAST_ZERO(skin_resistance_s_m)
    AT_LEAST_ZERO(drinking_rate_per_h) AT_LEAST_ZERO(drinking_rain_mm) AT_LEAST_ZERO(drinking_rain_h)
    AT_LEAST_ZERO(drinking_dew_h)
    FRACTION(temperature_precision) AT_LEAST_ZERO(output_interval_s)
    POSITIVE(solver_step_max_s) POSITIVE(solver_tolerance) POSITIVE(solver_tolerance_C) POSITIVE(solver_tolerance_water)
    POSITIVE(deb_p_Am) POSITIVE(deb_v) POSITIVE(deb_p_M) POSITIVE(deb_E_G) POSITIVE(deb_E_Hb) POSITIVE(deb_del_M)
    POSITIVE(deb_K) POSITIVE(deb_zoom) AT_LEAST_ZERO(deb_f) AT_LEAST_ZERO(deb_X)
    AT_LEAST_ZERO(deb_young_birth_maturity_J) POSITIVE(deb_breeding_temperature_d) FRACTION(deb_lambda)
    POSITIVE(deb_E_sm) AT_LEAST_ZERO(deb_p_Xm) AT_LEAST_ZERO(deb_stomach_initial_J)
    POSITIVE(deb_structure_initial_cm3) AT_LEAST_ZERO(deb_reserve_scaled_initial) AT_LEAST_ZERO(deb_maturity_initial_J)
    AT_LEAST_ZERO(deb_reproduction_initial_J) AT_LEAST_ZERO(deb_k_J) AT_LEAST_ZERO(deb_p_T)
    // clang-format on
    {&Parameters::deb_kap, "deb_kap", 0.0, 1.0, false, false},
    {&Parameters::deb_kap_X, "deb_kap_X", 0.0, 1.0, false, false},
    {&Parameters::deb_kap_R, "deb_kap_R", 0.0, 1.0, false, true},
    {&Parameters::deb_kap_V, "deb_kap_V", 0.0, 1.0, false, true},
    // satiation: at 0 a satiated animal would never be hungry again, or be satiated empty
    {&Parameters::deb_del_s0, "deb_del_s0", 0.0, 1.0, false, true},
    {&Parameters::deb_del_s1, "deb_del_s1", 0.0, 1.0, false, true},
    {&Parameters::deb_clutch_size, "deb_clutch_size", 1.0, INFINITY, true, true},
    {&Parameters::oxygen_extraction_percent, "oxygen_extraction_percent", 0.0, 100.0, false, true},
    {&Parameters::shade_percent, "shade_percent", 0.0, 100.0, true, true},
    {&Parameters::hydration_initial, "hydration_initial", 0.0, 1.0, false, true},
    {&Parameters::hydration_lethal, "hydration_lethal", 0.0, 1.0, true, false},
    // fractions of water, and the dry mass of a cm3 of food whose rest is water (1 / d_X - 1 its water)
    {&Parameters::deb_faeces_water, "deb_faeces_water", 0.0, 1.0, true, false},
    {&Parameters::deb_urine_water, "deb_urine_water", 0.0, 1.0, true, false},
    {&Parameters::deb_d_X, "deb_d_X", 0.0, 1.0, false, true},
    // given or not (NaN): a value of an old file's -999 is no longer "not given"
    {&Parameters::latitude_deg, "latitude_deg", -90.0, 90.0, true, true},
    {&Parameters::temperature_initial_C, "temperature_initial_C", -kelvin_offset, INFINITY, false, false},
};
#undef POSITIVE
#undef AT_LEAST_ZERO
#undef FRACTION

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

static void check_parameter_values(const Parameters *pars)
{
    for (u64 i = 0; i < array_count(parameter_ranges); ++i)
    {
        const ParameterRange *range = &parameter_ranges[i];
        const f64 value = pars->*(range->parameters_member);
        if (isnan(value))
        {
            continue; // not given (a NaN is read only where the default is NaN)
        }
        const bool above = range->lowest_in ? value >= range->lowest : value > range->lowest;
        const bool below = range->highest_in ? value <= range->highest : value < range->highest;
        if (!(above && below))
        {
            fail("%s must be in %c%g, %g%c, not %g", range->name, range->lowest_in ? '[' : '(', range->lowest,
                 range->highest, range->highest_in ? ']' : ')', value);
            return;
        }
    }
    // the values of a microclimate (R moves them there from a micro output): given elsewhere,
    // they would be ignored
    const char *microclimate_value = pars->solar_diffuse_fraction != parameter_defaults.solar_diffuse_fraction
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
    // the food density of each kind of place: not given (that of deb_X) or a density
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        const f64 food = pars->*deb_X_of_kind[kind];
        if (!(isnan(food) || food >= 0.0))
        {
            fail("%s must be at least 0 (inf = unlimited), or NA for deb_X: %g", deb_X_names[kind], food);
            return;
        }
    }
    // the compositions: the indices of C, H, O and N
    const F64Array *const compositions[] = {&pars->deb_n_X, &pars->deb_n_V, &pars->deb_n_E, &pars->deb_n_P,
                                            &pars->deb_n_N};
    const char *const composition_names[] = {"deb_n_X", "deb_n_V", "deb_n_E", "deb_n_P", "deb_n_N"};
    for (u64 i = 0; i < array_count(compositions); ++i)
    {
        if (compositions[i]->count != 4)
        {
            fail("%s needs 4 values: the indices of C, H, O and N", composition_names[i]);
            return;
        }
    }
    // whole numbers, and lists of their own shape
    if (!(pars->substrate_soil_node >= 1.0 && pars->substrate_soil_node == floor(pars->substrate_soil_node)))
    {
        fail("substrate_soil_node must be a whole number from 1 (the soil surface)");
        return;
    }
    for (u64 i = 0; i < pars->drinking_hours.count; ++i)
    {
        const f64 drinking_hour = pars->drinking_hours.values[i];
        if (!(drinking_hour >= 0.0 && drinking_hour <= 23.0 && drinking_hour == floor(drinking_hour)))
        {
            fail("drinking_hours must be whole hours of the day, 0-23: %g", drinking_hour);
            return;
        }
    }
    const F64Array *range = &pars->water_depth_range;
    if (range->count != 2 ||
        !(0.0 <= range->values[0] && range->values[0] <= range->values[1] && range->values[1] <= 1.0))
    {
        fail("water_depth_range must be two depth fractions, 0 <= shallowest <= deepest <= 1");
        return;
    }
    if (pars->retreat_depths_cm.count > max_retreat_depths)
    {
        fail("retreat_depths_cm: at most %d depths", (s32)max_retreat_depths);
        return;
    }
    for (u64 i = 0; i < pars->retreat_depths_cm.count; ++i)
    {
        if (!(pars->retreat_depths_cm.values[i] > 0.0))
        {
            fail("retreat_depths_cm: retreats must be below the surface");
            return;
        }
    }
}
