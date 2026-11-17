// The microclimate as named values, made into a Microclimate (microhabitats.h) by one function
// that checks it, whoever gives them: R and Julia through the library (ectophys_microclimate),
// the command line and the library (ectophys_microclimate_folder) from a folder written by
// write_model_input() in R or Julia.
//   a number            elevation_m, ground_reflectivity, diffuse_fraction
//   a list              depths_cm: the soil depths (cm), the columns of the soil tables
//   one value per depth the soil's hydraulics: soil_air_entry_J_kg, soil_campbell_b,
//                       soil_saturated_conductivity_kg_s_per_m3, soil_bulk_density_Mg_m3,
//                       soil_mineral_density_Mg_m3 (in the folder, columns of depths_cm.csv)
//   one value per hour  solar_global_W_m2, zenith_deg, shade_min_percent, shade_max_percent, the
//                       weather of each side (open_temperature_air_C, ..., shaded_...),
//                       rainfall_mm, dew_mm_h, drinking_water_available, day_of_year, hour, date_s,
//                       deb_X, deb_X_<kind>, water_depth_cm, water_ice_m
//   hours x nodes       the soil of each side (open_soil_temperature_C, ...) and the pond,
//                       temperature_water_profile_C (columns: evenly spaced depth fractions)
// The folder: climate.csv (a column per hourly value), site.csv (one row: the numbers),
// depths_cm.csv (one column), and a CSV per table, named after it (a row per hour, a column
// per node); beside them environment.txt, the conditions of the environment ("key = value").

#ifndef ECTOPHYS_ENVIRONMENT_MICROCLIMATE_INPUT_H
#define ECTOPHYS_ENVIRONMENT_MICROCLIMATE_INPUT_H

#include "../base/types.h"

#include "../base/arena.h"
#include "microhabitats.h"

// A value as given: a number, a list, one value per hour, or a table of hours x nodes (column
// after column, as an R or Julia matrix).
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

// Adds a value whose numbers are in the arena already (not copied; its name is); a name the
// microclimate does not have, or one given twice, fails.
static void add_climate_value(ClimateValues *given, const char *name, const f64 *numbers, u64 rows, u64 columns,
                              Arena *arena);
// The microclimate of the values, checked: every hourly value and table has the hours of
// solar_global_W_m2, every soil table the depths of depths_cm. It points into the values.
static Microclimate microclimate_from_values(const ClimateValues *given);

// Whether a path is a microclimate folder: it holds climate.csv.
inline bool is_microclimate_folder(const char *path, Arena *arena);
// The values of a microclimate folder, in the arena.
static ClimateValues read_microclimate_folder(const char *folder, Arena *arena);
// The conditions of the environment beside the values, "key = value" lines (optional).
const char *const folder_conditions_file = "environment.txt";
// The values written into a folder (that exists), as read_microclimate_folder reads them, and the
// conditions that differ from their defaults in environment.txt; the file of a table not given is
// removed (left from an earlier write, it would be read back). Nothing is written that a run would
// refuse. Inline: only the library writes one.
inline void write_microclimate_folder(const ClimateValues *given, const Parameters *conditions, const char *folder,
                                      Arena *arena);

#endif
