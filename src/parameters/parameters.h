// The parameters: the struct and defaults from parameter_list.h; read, set and printed in parameters.cpp.

#ifndef ECTOPHYS_PARAMETERS_PARAMETERS_H
#define ECTOPHYS_PARAMETERS_PARAMETERS_H

#include "../base/types.h"

#include <math.h>

#include "../base/arena.h"

struct Parameters
{
#define NUMBER(name, kind, group, text, ...) f64 name;
#define NUMBERS(name, kind, group, text, ...) Numbers name;
#define FLAG(name, kind, group, text, ...) bool name;
#define TEXT(name, kind, group, text, ...) const char *name;
#define TEXTS(name, kind, group, text, ...) TextList name;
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

// every parameter at its default; texts and lists in the program's permanent memory
static Parameters default_parameters();

// Reads "key = value" lines ("#" starts a comment); with a kind ("parameters", "settings" or
// "environment"), every key must be of it. Texts and lists of the values go into the arena.
inline void read_parameter_file(const char *path_text, Parameters *parameters, const char *kind, Arena *arena);
// fails (base/errors.h) on unknown keys or bad values; texts and lists go into the arena
static void set_parameter(Parameters *parameters, const char *key_text, const char *value_text, Arena *arena);
// Writes every parameter as "key = value" (used to document a run).
inline const char *describe_parameters(const Parameters *parameters, Arena *arena); // in the arena
// The kind of a parameter, from its line in parameter_list.h: "parameters" (the modelled
// animal), "settings" (the modeller's choices: mode, processes, formulations, starting state,
// solver) or "environment" (conditions that a microclimate does not give: soil, substrate,
// water speed, food); 0 for an unknown name.
static const char *parameter_kind(const char *name);
// Tab-separated table: name, kind, type, group, value, description (printed by --defaults).
static const char *parameter_table(const Parameters *parameters, Arena *arena); // in the arena

// The first value (by name) that differs between a and b among those for which
// `compared(name)` is true; 0 if none does.
static const char *first_difference(const Parameters *a, const Parameters *b, bool (*compared)(const char *name));

#endif
