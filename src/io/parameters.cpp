#include "parameters.h"
#include "../core/types.h"
#include "../core/errors.h"

#include <stdio.h>
#include <string>
#include <string.h>
#include <vector>

#include "../core/files.h"
#include "../core/numbers.h"
#include "../core/text.h"

static std::string trim(const char *text_text)
{
    const std::string text = text_text;
    const u64 first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return "";
    const u64 last = text.find_last_not_of(" \t\r\n");
    return text.substr(first, last - first + 1);
}

static f64 to_number(const char *key_text, const char *value_text)
{
    const std::string key = key_text;
    const std::string value = value_text;
    u64 used = 0;
    f64 number = 0.0;
    if (read_number(value.c_str(), &number, &used) && trim(value.substr(used).c_str()).empty())
        return number;
    fail("parameter %s: not a number: %s", key.c_str(), value.c_str());
    return {};
}

static bool to_bool(const char *key_text, const char *value_text)
{
    const std::string key = key_text;
    const std::string value = value_text;
    if (value == "true" || value == "TRUE" || value == "1" || value == "yes")
        return true;
    if (value == "false" || value == "FALSE" || value == "0" || value == "no")
        return false;
    fail("parameter %s: not true/false: %s", key.c_str(), value.c_str());
    return {};
}

static std::vector<f64> to_numbers(const char *key_text, const char *value_text)
{
    const std::string key = key_text;
    const std::string value = value_text;
    std::vector<f64> numbers;
    for (const std::string &item : split_text(value.c_str(), ','))
        numbers.push_back(to_number(key.c_str(), trim(item.c_str()).c_str()));
    return numbers;
}

// a list of names: comma-separated, each trimmed; empty items dropped (so "" is no names)
static std::vector<std::string> to_texts(const char *value_text)
{
    const std::string value = value_text;
    std::vector<std::string> texts;
    for (const std::string &item : split_text(value.c_str(), ','))
    {
        const std::string name = trim(item.c_str());
        if (!name.empty())
            texts.push_back(name);
    }
    return texts;
}

static std::string join_texts(const std::vector<std::string> *texts)
{
    std::string out;
    for (u64 i = 0; i < texts->size(); ++i)
        out += (i ? ", " : "") + (*texts)[i];
    return out;
}

static std::string join(const std::vector<f64> *values)
{
    std::string out;
    for (u64 i = 0; i < values->size(); ++i)
        out += (i ? ", " : "") + number_text((*values)[i]);
    return out;
}

typedef void SetFunction(Parameters *p, const char *key, const char *value);
typedef std::string GetFunction(const Parameters *p);

struct Entry
{
    const char *name;
    const char *type; // number, numbers, flag, text or texts (a list of names)
    const char *group;
    const char *description;
    SetFunction *set;
    GetFunction *get;
};

// the setter and the getter of each member, generated from the list: entry_set_<name> reads
// the text of a value into the member, entry_get_<name> writes the member as text
#define NUMBER(name, group, text, ...)                                                                                 \
    static void entry_set_##name(Parameters *p, const char *k, const char *v)                                          \
    {                                                                                                                  \
        p->name = to_number(k, v);                                                                                     \
    }                                                                                                                  \
    static std::string entry_get_##name(const Parameters *p)                                                           \
    {                                                                                                                  \
        return number_text(p->name);                                                                                   \
    }
#define FLAG(name, group, text, ...)                                                                                   \
    static void entry_set_##name(Parameters *p, const char *k, const char *v)                                          \
    {                                                                                                                  \
        p->name = to_bool(k, v);                                                                                       \
    }                                                                                                                  \
    static std::string entry_get_##name(const Parameters *p)                                                           \
    {                                                                                                                  \
        return p->name ? "true" : "false";                                                                             \
    }
#define TEXT(name, group, text, ...)                                                                                   \
    static void entry_set_##name(Parameters *p, const char *, const char *v)                                           \
    {                                                                                                                  \
        p->name = v;                                                                                                   \
    }                                                                                                                  \
    static std::string entry_get_##name(const Parameters *p)                                                           \
    {                                                                                                                  \
        return p->name;                                                                                                \
    }
#define NUMBERS(name, group, text, ...)                                                                                \
    static void entry_set_##name(Parameters *p, const char *k, const char *v)                                          \
    {                                                                                                                  \
        p->name = to_numbers(k, v);                                                                                    \
    }                                                                                                                  \
    static std::string entry_get_##name(const Parameters *p)                                                           \
    {                                                                                                                  \
        return join(&p->name);                                                                                         \
    }
#define TEXTS(name, group, text, ...)                                                                                  \
    static void entry_set_##name(Parameters *p, const char *, const char *v)                                           \
    {                                                                                                                  \
        p->name = to_texts(v);                                                                                         \
    }                                                                                                                  \
    static std::string entry_get_##name(const Parameters *p)                                                           \
    {                                                                                                                  \
        return join_texts(&p->name);                                                                                   \
    }
#define FIELD(type, name, ...)
#define ENTRY(name, kind, group, text, set, get)
#include "parameter_list.h"
#undef NUMBER
#undef FLAG
#undef TEXT
#undef NUMBERS
#undef TEXTS
#undef FIELD
#undef ENTRY

// the keys whose value is not one member (ENTRY in parameter_list.h)
static void set_regulation(Parameters *p, const char *k_text, const char *v_text)
{
    const std::string k = k_text;
    const std::string v = v_text;
    p->thermoregulation = p->hydroregulation = false;
    for (const std::string &need : to_texts(v.c_str()))
    {
        if (need == "temperature")
        {
            p->thermoregulation = true;
        }
        else if (need == "water")
        {
            p->hydroregulation = true;
        }
        else
        {
            fail("%s: %s is not one of temperature and/or water", k.c_str(), need.c_str());
            return;
        }
    }
}

static std::string get_regulation(const Parameters *p)
{
    std::vector<std::string> needs;
    if (p->thermoregulation)
        needs.push_back("temperature");
    if (p->hydroregulation)
        needs.push_back("water");
    return join_texts(&needs);
}

static void set_deb(Parameters *p, const char *k_text, const char *v_text)
{
    const std::string k = k_text;
    const std::string v = v_text;
    if (v != "none" && v != "std" && v != "romoli")
    {
        fail("%s must be none, std or romoli: %s", k.c_str(), v.c_str());
        return;
    }
    p->deb = v != "none";
    p->deb_model = v == "none" ? "std" : v;
}

static std::string get_deb(const Parameters *p)
{
    return p->deb ? p->deb_model : std::string("none");
}

static void set_feeding(Parameters *p, const char *k_text, const char *v_text)
{
    const std::string k = k_text;
    const std::string v = v_text;
    if (v != "direct" && v != "stomach")
    {
        fail("%s must be direct or stomach: %s", k.c_str(), v.c_str());
        return;
    }
    p->deb_gut = v == "stomach";
}

static std::string get_feeding(const Parameters *p)
{
    return std::string(p->deb_gut ? "stomach" : "direct");
}

// Every parameter, in the order of parameter_list.h. The defaults are Tracy's (1976) leopard frog.
const Entry entry_table[] = {
#define NUMBER(name, group, text, ...) {#name, "number", group, text, entry_set_##name, entry_get_##name},
#define FLAG(name, group, text, ...) {#name, "flag", group, text, entry_set_##name, entry_get_##name},
#define TEXT(name, group, text, ...) {#name, "text", group, text, entry_set_##name, entry_get_##name},
#define NUMBERS(name, group, text, ...) {#name, "numbers", group, text, entry_set_##name, entry_get_##name},
#define TEXTS(name, group, text, ...) {#name, "texts", group, text, entry_set_##name, entry_get_##name},
#define FIELD(type, name, ...)
#define ENTRY(name, kind, group, text, set, get) {#name, kind, group, text, set, get},
#include "parameter_list.h"
#undef NUMBER
#undef FLAG
#undef TEXT
#undef NUMBERS
#undef TEXTS
#undef FIELD
#undef ENTRY
};

static const Entry *find_entry(const char *key)
{
    for (const Entry &entry : entry_table)
    {
        if (strcmp(entry.name, key) == 0)
            return &entry;
    }
    return nullptr;
}

static void set_parameter(Parameters *parameters, const char *key_text, const char *value_text)
{
    const std::string key = key_text;
    const std::string value = value_text;
    const Entry *entry = find_entry(key.c_str());
    if (entry == nullptr)
    {
        fail("unknown parameter: %s", key.c_str());
        return;
    }
    entry->set(parameters, key.c_str(), value.c_str());
}

// what a kind of key (parameter_kind) is, in words
static const char *kind_text(const char *kind)
{
    return strcmp(kind, "parameters") == 0 ? "a parameter of the animal"
           : strcmp(kind, "settings") == 0 ? "a setting of the run"
                                           : "a condition of the environment";
}

inline void read_parameter_file(const char *path_text, Parameters *parameters, const char *kind)
{
    const std::string path = path_text;
    std::string text;
    if (!read_entire_file(path.c_str(), &text))
    {
        fail("cannot open parameter file: %s", path.c_str());
        return;
    }
    const char *at = text.data(), *const text_end = at + text.size();
    s32 line_number = 0;
    while (at < text_end)
    {
        const char *start = at;
        std::string line(start, end_of_line(start, text_end, &at));
        ++line_number;
        const u64 comment = line.find('#');
        if (comment != std::string::npos)
            line = line.substr(0, comment);
        line = trim(line.c_str());
        if (line.empty())
            continue;
        const u64 equals = line.find('=');
        if (equals == std::string::npos)
        {
            fail("%s:%d: expected key = value", path.c_str(), line_number);
            return;
        }
        const std::string key = trim(line.substr(0, equals).c_str());
        if (kind && strcmp(parameter_kind(key.c_str()), kind) != 0)
        {
            fail("%s:%d: %s is %s, not %s", path.c_str(), line_number, key.c_str(),
                 kind_text(parameter_kind(key.c_str())), kind_text(kind));
            return;
        }
        set_parameter(parameters, key.c_str(), trim(line.substr(equals + 1).c_str()).c_str());
    }
}

inline std::string describe_parameters(const Parameters *parameters)
{
    std::string out;
    for (const Entry &entry : entry_table)
    {
        out += std::string(entry.name) + " = " + entry.get(parameters) + "\n";
    }
    return out;
}

// the modeller's choices: how the run is solved, which processes are simulated, the physics
// formulations not fitted to an animal, the starting state, and what to do at lethal
// dehydration or when the pond dries (the usual place is a trait of the animal)
const char *const setting_names[] = {
    "mode",
    "output_interval_s",
    "solver",
    "solver_tolerance",
    "solver_tolerance_C",
    "solver_tolerance_water",
    "solver_step_max_s",
    "temperature_initial_C",
    "hydration_initial",
    "on_lethal_dehydration",
    "on_dry_pond",
    "regulation",
    "shade_step_percent",
    "metabolism",
    "respiration",
    "skin_humidity",
    "skin_below_zero",
    "uptake_radius",
    "soil_hydraulics",
    "convection_floor",
    "drinking",
    "water_light",
    "water_properties",
    "wet_ground",
    "deb",
    "feeding",
    "deb_start",
    "deb_reserve_scaled_initial",
    "deb_structure_initial_cm3",
    "deb_maturity_initial_J",
    "deb_reproduction_initial_J",
    "deb_stomach_initial_J",
    "deb_c_T",
    "deb_ageing_death",
    "deb_hydrogen_from_potential",
    "sky_radiation",
};
// conditions of the environment that a microclimate does not give
const char *const environment_names[] = {
    "soil_air_entry_J_kg",
    "soil_campbell_b",
    "soil_saturated_conductivity_kg_s_m3",
    "soil_bulk_density_Mg_m3",
    "soil_mineral_density_Mg_m3",
    "substrate_conductivity_W_m_K",
    "substrate_depth_m",
    "substrate_soil_node",
    "solar_diffuse_fraction",
    "water_depth_cm",
    "water_ice_m",
    "water_speed_m_s",
    "temperature_water_profile_C",
    "water_light_attenuation_per_m",
    "convection_enhancement",
    "turbulence",
    "ground_emissivity",
    "deb_f",
    "deb_X",
    "deb_X_surface",
    "deb_X_retreat",
    "deb_X_water",
    "drinking_water",
    "drinking_rain_mm",
    "drinking_rain_hours",
    "drinking_dew_hours",
    "drinking_hours",
    "drinking_water_available",
    "latitude_deg",
};

// whether a name is one of a table of names
static bool in_names(const char *name, const char *const *names, u64 count)
{
    for (u64 i = 0; i < count; ++i)
    {
        if (strcmp(name, names[i]) == 0)
            return true;
    }
    return false;
}

static const char *parameter_kind(const char *name)
{
    if (in_names(name, setting_names, sizeof setting_names / sizeof setting_names[0]))
        return "settings";
    if (in_names(name, environment_names, sizeof environment_names / sizeof environment_names[0]))
        return "environment";
    return "parameters"; // the modelled animal
}

static std::string first_difference(const Parameters *a, const Parameters *b, bool (*compared)(const char *name))
{
    for (const Entry &entry : entry_table)
    {
        if (compared(entry.name) && entry.get(a) != entry.get(b))
            return entry.name;
    }
    return "";
}

static std::string parameter_table(const Parameters *parameters)
{
    std::string out = "name\tkind\ttype\tgroup\tdefault\tdescription\n";
    for (const Entry &entry : entry_table)
    {
        out += std::string(entry.name) + "\t" + parameter_kind(entry.name) + "\t" + entry.type + "\t" + entry.group +
               "\t" + entry.get(parameters) + "\t" + entry.description + "\n";
    }
    return out;
}
