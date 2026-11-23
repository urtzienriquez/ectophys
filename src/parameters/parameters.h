// Every parameter of a run (animal parameters, run settings, environment conditions), built from
// parameter_list.h; read, set and printed in parameters.cpp.

#ifndef ECTOPHYS_PARAMETERS_PARAMETERS_H
#define ECTOPHYS_PARAMETERS_PARAMETERS_H

#define NUMBER(name, ...) f64 name;
#define NUMBERS(name, ...) F64Array name;
#define FLAG(name, ...) bool name;
#define TEXT(name, ...) const char *name;
#define TEXTS(name, ...) TextArray name;
#define KEYWORD(name, Type, ...) Type name;
#define KEYWORDS(name, Type, ...) KeywordArray name;

struct Parameters
{
#include "parameter_list.h"
};

#undef NUMBER
#undef NUMBERS
#undef FLAG
#undef TEXT
#undef TEXTS
#undef KEYWORD
#undef KEYWORDS

const u64 max_retreat_depths = 64; // of retreat_depths_cm, and of retreats (depths times grounds)

// deb_X, deb_X_<kind>: may be unlimited (inf)
static bool is_food_density(const char *name);

// A line of "key = value" or a "[section]" header; a header has no key, its value is its name.
struct ValueLine
{
    const char *key, *value;
    s32 number; // line number in the file
};
struct ValueLines
{
    ValueLine *lines;
    u64 count;
};
// texts and lists in static memory
static Parameters default_parameters();
// Fails on unknown keys, keys of another group (group not 0) or bad values; texts and lists go into
// the arena.
static void set_parameter(Parameters *pars, const char *key, const char *value, const char *group, Arena *arena);
// Returns the enum value, or fails listing the names; key names the value in the message.
static u32 to_keyword(const char *key, const char *text, const char *const *names, u64 count);
// Whether the name is known and, if group is not 0, in that group; the message starts with caller
// and suggests the closest names.
static bool check_value_name(const char *name, const char *group, const char *caller);
static ValueLines read_value_lines(const char *path, Arena *arena);
// For parameter, settings and conditions files: a section fails ("belongs in a life cycle file").
static ValueLines read_plain_value_lines(const char *path, Arena *arena);
// With a group, the key must belong to it; errors name the file and line.
static void set_parameter_line(Parameters *pars, const char *path, const ValueLine *line, const char *group,
                               Arena *arena);
// "key = value" lines, of every group (group 0) or one; changed_only: only those off their defaults.
static const char *describe_parameters(const Parameters *pars, const char *group, bool changed_only, Arena *arena);
// 0 for an unknown name
static const char *parameter_group(const char *name);
// name of the first value, among those where compared(name) is true, that differs; 0 if none
static const char *first_difference(const Parameters *a, const Parameters *b, bool (*compared)(const char *name));
// Whether an environment condition may be given hourly: food (deb_X, deb_X_<kind>) and drinking water.
static bool is_hourly_condition(const char *name);
// Tab-separated table: name, group, type, topic, hourly, value, allowed, description (--defaults).
static const char *parameter_table(const Parameters *pars, Arena *arena);
// A file value for a front end: numbers rewritten to read back exactly (R's decimal reading can be
// a digit off), flags as true or false. Inline: only the library uses it.
inline const char *exact_value_text(const char *key, const char *value, Arena *arena);

#endif
