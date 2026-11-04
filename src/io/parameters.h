// The parameters of the model: the struct and its defaults, from the one list in
// parameter_list.h, and the functions that read, set and print them (parameters.cpp).

#ifndef ECTOPHYS_IO_PARAMETERS_H
#define ECTOPHYS_IO_PARAMETERS_H

#include "../core/types.h"

#include <math.h>
#include <string>
#include <vector>

struct Parameters
{
#define NUMBER(name, group, text, ...) f64 name;
#define NUMBERS(name, group, text, ...) std::vector<f64> name;
#define FLAG(name, group, text, ...) bool name;
#define TEXT(name, group, text, ...) std::string name;
#define TEXTS(name, group, text, ...) std::vector<std::string> name;
#define FIELD(type, name, ...) type name;
#define ENTRY(name, kind, group, text, set, get)
#include "parameter_list.h"
#undef NUMBER
#undef NUMBERS
#undef FLAG
#undef TEXT
#undef TEXTS
#undef FIELD
#undef ENTRY
};

// every parameter at its default (parameter_list.h)
static Parameters default_parameters()
{
    Parameters p = {};
#define NUMBER(name, group, text, ...) p.name = __VA_ARGS__;
#define NUMBERS(name, group, text, ...) p.name = __VA_ARGS__;
#define FLAG(name, group, text, ...) p.name = __VA_ARGS__;
#define TEXT(name, group, text, ...) p.name = __VA_ARGS__;
#define TEXTS(name, group, text, ...) p.name = __VA_ARGS__;
#define FIELD(type, name, ...) p.name = __VA_ARGS__;
#define ENTRY(name, kind, group, text, set, get)
#include "parameter_list.h"
#undef NUMBER
#undef NUMBERS
#undef FLAG
#undef TEXT
#undef TEXTS
#undef FIELD
#undef ENTRY
    return p;
}

// Reads "key = value" lines ("#" starts a comment) into the parameters; with a kind
// ("parameters", "settings" or "environment"), every key must be of that kind.
inline void read_parameter_file(const char *path_text, Parameters *parameters, const char *kind);
// Sets one parameter from text; fails (core/errors.h) on unknown keys or bad values.
static void set_parameter(Parameters *parameters, const char *key_text, const char *value_text);
// Writes every parameter as "key = value" (used to document a run).
inline std::string describe_parameters(const Parameters *parameters);
// The kind of a parameter: "parameters" (the modelled animal), "settings" (the modeller's
// choices: mode, processes, formulations, starting state, solver) or "environment"
// (conditions that a microclimate does not give: soil, substrate, water speed, food).
static const char *parameter_kind(const char *name);
// Tab-separated table: name, kind, type, group, value, description (printed by --defaults).
static std::string parameter_table(const Parameters *parameters);

// The first value (by name) that differs between a and b among those for which
// `compared(name)` is true; "" if none does.
static std::string first_difference(const Parameters *a, const Parameters *b, bool (*compared)(const char *name));

#endif
