// The microclimate as named values, from the library or from a folder written by
// write_model_input() in R or Julia, made into a checked Microclimate (microhabitats.h).
// The values and folder layout: docs/reference.md.

#ifndef ECTOPHYS_ENVIRONMENT_MICROCLIMATE_INPUT_H
#define ECTOPHYS_ENVIRONMENT_MICROCLIMATE_INPUT_H

// A number, a list, one value per hour, or a table of hours x nodes (column-major, as an R or
// Julia matrix).
struct ClimateValue
{
    const char *name;
    const f64 *values;
    u64 rows, columns;
};
struct ClimateValues
{
    ClimateValue values[64];
    u64 count;
};

// The numbers must already be in the arena (not copied; the name is). Fails on an unknown name
// or one given twice.
static void add_climate_value(ClimateValues *given, const char *name, const f64 *numbers, u64 rows, u64 columns,
                              Arena *arena);
// Checks that every hourly value and table has the hours of solar_global_W_m2, and every soil table
// the depths of depths_cm. The result points into the values.
static Microclimate microclimate_from_values(const ClimateValues *given);

// a folder holding climate.csv
inline bool is_microclimate_folder(const char *path, Arena *arena);
static ClimateValues read_microclimate_folder(const char *folder, Arena *arena);
// optional "key = value" environment conditions
const char *const folder_conditions_file = "environment.txt";
// Also writes non-default conditions to environment.txt, and removes a stale file of a table not
// given. Writes nothing a run would refuse.
inline void write_microclimate_folder(const ClimateValues *given, const Parameters *conditions, const char *folder,
                                      Arena *arena);

#endif
