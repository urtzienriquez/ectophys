// The parameters: the struct and defaults from parameter_list.h; read, set and printed in parameters.cpp.

#ifndef ECTOPHYS_PARAMETERS_PARAMETERS_H
#define ECTOPHYS_PARAMETERS_PARAMETERS_H

#include "../base/types.h"

#include <math.h>

#include "../base/arena.h"

struct Parameters
{
#define NUMBER(name, kind, group, text, ...) f64 name;
#define NUMBERS(name, kind, group, text, ...) F64Array name;
#define FLAG(name, kind, group, text, ...) bool name;
#define TEXT(name, kind, group, text, ...) const char *name;
#define TEXTS(name, kind, group, text, ...) TextArray name;
#define FIELD(type, name, ...) type name;
#define ENTRY(name, kind, type, group, text, set, get)
#include "parameter_list.h"
#undef NUMBER
#undef NUMBERS
#undef FLAG
#undef TEXT
#undef TEXTS
#undef FIELD
#undef ENTRY
};

const u64 max_retreat_depths = 64; // of retreat_depths_cm, and retreats (depths times grounds)

// Whether a value is a food density (deb_X, deb_X_<kind>): it may be unlimited (inf).
static bool is_food_density(const char *name);

// The lines of a file of "key = value" lines and "[section]" headers ("#" starts a comment;
// blank lines left out), in the arena. A header has no key: its value is its name.
struct ValueLine
{
    const char *key, *value;
    s32 number; // of the line in the file
};
struct ValueLines
{
    ValueLine *lines;
    u64 count;
};
// every parameter at its default; texts and lists in the program's permanent memory
static Parameters default_parameters();
// fails (base/errors.h) on unknown keys or bad values; texts and lists go into the arena
static void set_parameter(Parameters *pars, const char *key, const char *value, Arena *arena);
// A name known and, kind given (or 0), of that kind, with the messages of every entry point: caller
// (e.g. "model_parameters()", or "") before them, and the closest names to an unknown one.
static bool check_value_name(const char *name, const char *kind, const char *caller);
static ValueLines read_value_lines(const char *path, Arena *arena);
// The lines of a file of "key = value" lines only (a parameter, settings or conditions file): a
// section fails ("belongs in a life cycle file").
static ValueLines read_plain_value_lines(const char *path, Arena *arena);
// The parameter of a line; with a kind ("parameters", "settings" or "environment") its key must
// be of it (the errors name the file and the line).
static void set_parameter_line(Parameters *pars, const char *path, const ValueLine *line, const char *kind,
                               Arena *arena);
// The parameters as "key = value" lines, in the arena: every one (kind 0), or those of a kind;
// with changed_only, those that differ from their defaults (the .info of a run, the environment.txt
// of a microclimate folder).
static const char *describe_parameters(const Parameters *pars, const char *kind, bool changed_only, Arena *arena);
// The kind of a parameter, from its line in parameter_list.h: "parameters" (the modelled
// animal), "settings" (the modeller's choices: mode, processes, formulations, starting state,
// solver) or "environment" (conditions that a microclimate does not give: soil, substrate,
// water speed, food); 0 for an unknown name.
static const char *parameter_kind(const char *name);
// The first value (by name) that differs between a and b among those for which
// `compared(name)` is true; 0 if none does.
static const char *first_difference(const Parameters *a, const Parameters *b, bool (*compared)(const char *name));
// Whether a condition of the environment may be given hourly (one value per hour or row): the food
// (deb_X, deb_X_<kind>) and the water to drink. Its column hourly in the parameter table, for every
// entry point.
static bool is_hourly_condition(const char *name);
// Tab-separated table: name, kind, type, group, hourly, value, description (printed by --defaults).
static const char *parameter_table(const Parameters *pars, Arena *arena); // in the arena
// A value of a file as text for a front end to read without interpreting it: its numbers (of a
// number or numbers entry) written to be read back exactly (exact_number_text: R's own reading of
// decimal text can be a digit off), a flag as true or false; other values, and text that is
// neither, as they are; in the arena. Inline: only the library uses it.
inline const char *exact_value_text(const char *key, const char *value, Arena *arena);

// Fails (base/errors.h) on a value out of its range, each value alone, whatever the options: those
// that must be positive or fractions, the initial and lethal hydration, the shade, the food
// density of each kind of place, the values that belong to a microclimate, whole numbers
// (substrate_soil_node, drinking_hours) and lists of their own shape (water_depth_range,
// retreat_depths_cm). The values that must go together are checked by prepare_parameters.
static void check_parameter_values(const Parameters *pars);

#endif
