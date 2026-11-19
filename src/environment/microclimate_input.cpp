#include "microclimate_input.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "../base/csv.h"
#include "../base/numbers.h"
#include "../base/text.h"
#include "../parameters/keywords.h"
#include "../parameters/checks.h"
#include "../physics/air_properties.h"

// The names of the values (struct Microclimate): the food density of each kind of place
// (deb_X_names, microhabitats.h), the others, and the sides' after their side.
// clang-format off
const char *const climate_names[] = {
    "shade_min_percent", "shade_max_percent", "solar_global_W_m2", "zenith_deg", "elevation_m",
    "ground_reflectivity", "diffuse_fraction", "depths_cm", "temperature_water_profile_C", "water_depth_cm",
    "water_ice_m", "rainfall_mm", "dew_mm_h", "drinking_water_available", "day_of_year", "hour", "date_s", "deb_X",
};
// clang-format on
// the soil's Campbell hydraulics, one value per depth (the order of the fields of CampbellSoil)
const char *const campbell_soil_names[] = {"soil_air_entry_J_kg", "soil_campbell_b",
                                           "soil_saturated_conductivity_kg_s_per_m3", "soil_bulk_density_Mg_m3",
                                           "soil_mineral_density_Mg_m3"};
const char *const climate_sides[] = {"open", "shaded"};
const char *const side_weather_names[] = {"temperature_air_C", "humidity_air_percent", "wind_speed_m_s",
                                          "temperature_sky_C"};
const char *const side_soil_names[] = {"soil_temperature_C", "soil_air_humidity_percent", "soil_water_potential_J_kg",
                                       "soil_thermal_conductivity_W_m_K"};

// The tables (a row per hour, a column per node), each in a file of the folder named after it: the
// soil of each side, and the pond. Every other value is one column.
struct ClimateTableNames
{
    char names[array_count(climate_sides) * array_count(side_soil_names) + 1][64];
    u64 count;
};
static ClimateTableNames climate_table_names()
{
    ClimateTableNames tables = {};
    for (u64 s = 0; s < array_count(climate_sides); ++s)
    {
        for (u64 i = 0; i < array_count(side_soil_names); ++i)
        {
            snprintf(tables.names[tables.count++], sizeof(tables.names[0]), "%s_%s", climate_sides[s],
                     side_soil_names[i]);
        }
    }
    snprintf(tables.names[tables.count++], sizeof(tables.names[0]), "temperature_water_profile_C");
    return tables;
}
static bool is_climate_table(const char *name)
{
    const ClimateTableNames tables = climate_table_names();
    for (u64 i = 0; i < tables.count; ++i)
    {
        if (same_text(tables.names[i], name))
        {
            return true;
        }
    }
    return false;
}

static bool is_climate_value(const char *name)
{
    if (name_in_list(name, deb_X_names, array_count(deb_X_names)) ||
        name_in_list(name, climate_names, array_count(climate_names)) ||
        name_in_list(name, campbell_soil_names, array_count(campbell_soil_names)))
    {
        return true;
    }
    for (u64 s = 0; s < array_count(climate_sides); ++s)
    {
        const u64 length = strlen(climate_sides[s]);
        if (strncmp(name, climate_sides[s], length) != 0 || name[length] != '_')
        {
            continue;
        }
        const char *element = name + length + 1;
        if (name_in_list(element, side_weather_names, array_count(side_weather_names)) ||
            name_in_list(element, side_soil_names, array_count(side_soil_names)))
        {
            return true;
        }
    }
    return false;
}

static const ClimateValue *climate_value(const ClimateValues *given, const char *name)
{
    for (u64 i = 0; i < given->count; ++i)
    {
        if (same_text(given->values[i].name, name))
        {
            return &given->values[i];
        }
    }
    return 0;
}

static void add_climate_value(ClimateValues *given, const char *name, const f64 *numbers, u64 rows, u64 columns,
                              Arena *arena)
{
    if (!is_climate_value(name))
    {
        fail("microclimate: unknown value %s (the names of src/environment/microclimate_input.h, as "
             "write_model_input writes them)",
             name);
        return;
    }
    if (columns != 1 && !is_climate_table(name))
    {
        fail("microclimate: %s is one column (a number, or one per hour or per depth), not %s", name,
             count_text(columns).chars);
        return;
    }
    // every value is a finite number, but the food and the water to drink may be missing in an
    // hour (NaN: as when not given), and the food unlimited (Inf)
    const bool is_food = is_food_density(name);
    const bool may_be_missing = is_hourly_condition(name);
    for (u64 i = 0; i < rows * columns; ++i)
    {
        const f64 number = numbers[i];
        if (!(isfinite(number) || (may_be_missing && isnan(number)) || (is_food && number == INFINITY)))
        {
            fail("microclimate: %s must be a finite number: %g in value %s", name, number, count_text(i + 1).chars);
            return;
        }
    }
    if (climate_value(given, name))
    {
        fail("microclimate: %s given twice", name);
        return;
    }
    if (given->count == array_count(given->values))
    {
        fail("microclimate: at most %d values", (s32)array_count(given->values));
        return;
    }
    ClimateValue *value = &given->values[given->count++];
    value->name = copy_text(arena, name);
    value->values = numbers; // already in the arena (the library copies what R or Julia gives)
    value->rows = rows;
    value->columns = columns;
}

// ---- the microclimate, from its values ----

// the values of a name, every one (none when it was not given)
static F64Array climate_numbers(const ClimateValues *given, const char *name)
{
    const ClimateValue *value = climate_value(given, name);
    if (!value)
    {
        return {};
    }
    F64Array numbers = {value->values, value->rows * value->columns};
    return numbers;
}

// a table with one row per hour and one column per node (none when it was not given)
static DepthTable climate_depth_table(const ClimateValues *given, const char *name)
{
    const ClimateValue *value = climate_value(given, name);
    if (!value)
    {
        return {};
    }
    DepthTable table = {};
    table.values = value->values;
    table.depth_count = value->columns;
    table.hour_count = value->rows;
    return table;
}

static f64 climate_number(const ClimateValues *given, const char *name)
{
    const ClimateValue *value = climate_value(given, name);
    if (!value || value->rows * value->columns != 1)
    {
        fail("microclimate: %s needs one number", name);
        return NAN;
    }
    return value->values[0];
}

// the name of an element of one side of the microclimate (open or shaded), in text
static const char *microclimate_element_name(char *text, u64 size, const char *side, const char *element)
{
    snprintf(text, size, "%s_%s", side, element);
    return text;
}

// a vector of the microclimate with one value per hour (or none, when it may be absent)
static bool check_hourly(const F64Array *values, const char *name, u64 hours, bool needed)
{
    if (values->count == hours || (!needed && values->count == 0))
    {
        return true;
    }
    fail("microclimate: %s needs one value per hour (%s), not %s", name, count_text(hours).chars,
         count_text(values->count).chars);
    return false;
}

// a soil table of the microclimate with one row per hour and one column per depth (or none)
static bool check_soil_table(const DepthTable *table, const char *name, u64 hours, u64 depths, bool needed)
{
    if ((table->hour_count == hours && table->depth_count == depths) || (!needed && table->depth_count == 0))
    {
        return true;
    }
    fail("microclimate: %s needs one row per hour (%s) and one column per depth of depths_cm (%s), not %s x %s", name,
         count_text(hours).chars, count_text(depths).chars, count_text(table->hour_count).chars,
         count_text(table->depth_count).chars);
    return false;
}

static Microclimate microclimate_from_values(const ClimateValues *given)
{
    Microclimate climate = {};
    climate.shade_min_percent = climate_numbers(given, "shade_min_percent");
    climate.shade_max_percent = climate_numbers(given, "shade_max_percent");
    climate.solar_global_W_m2 = climate_numbers(given, "solar_global_W_m2");
    climate.zenith_deg = climate_numbers(given, "zenith_deg");
    climate.pressure_Pa = pressure_at_elevation(climate_number(given, "elevation_m"));
    climate.ground_reflectivity = climate_number(given, "ground_reflectivity");
    climate.diffuse_fraction = climate_number(given, "diffuse_fraction");
    if (failed())
    {
        return {};
    }
    climate.depths_cm = climate_numbers(given, "depths_cm");
    const u64 hours = climate.solar_global_W_m2.count, depths = climate.depths_cm.count;
    if (hours == 0 || depths == 0)
    {
        fail("microclimate: solar_global_W_m2 and depths_cm need at least one value");
        return {};
    }
    // the pond (optional): water temperature at evenly spaced depth fractions (hour x point) and depth
    climate.temperature_water_profile_C = climate_depth_table(given, "temperature_water_profile_C");
    climate.water_depth_cm = climate_numbers(given, "water_depth_cm");
    climate.water_ice_m = climate_numbers(given, "water_ice_m");
    const DepthTable *pond = &climate.temperature_water_profile_C;
    if (pond->depth_count > 0 && pond->hour_count != hours)
    {
        fail("microclimate: temperature_water_profile_C needs one row per hour (%s), not %s", count_text(hours).chars,
             count_text(pond->hour_count).chars);
        return {};
    }
    if ((climate.water_depth_cm.count > 0 || climate.water_ice_m.count > 0) && pond->depth_count == 0)
    {
        fail("microclimate: water_depth_cm and water_ice_m need the water temperatures of the pond "
             "(temperature_water_profile_C)");
        return {};
    }
    // the food density per hour, everywhere and of each kind of place (optional)
    climate.deb_X = climate_numbers(given, "deb_X");
    for (u64 kind = 0; kind < MicrohabitatKind_count; ++kind)
    {
        climate.deb_X_by_kind[kind] = climate_numbers(given, deb_X_names[kind]);
        if (!check_hourly(&climate.deb_X_by_kind[kind], deb_X_names[kind], hours, false))
        {
            return {};
        }
    }
    // drinking (optional): the rain of the hour, the dew fall and the water to drink given; and
    // the calendar (optional)
    climate.rainfall_mm = climate_numbers(given, "rainfall_mm");
    climate.dew_mm_h = climate_numbers(given, "dew_mm_h");
    climate.drinking_water_available = climate_numbers(given, "drinking_water_available");
    climate.day_of_year = climate_numbers(given, "day_of_year");
    climate.hour = climate_numbers(given, "hour");
    climate.date_s = climate_numbers(given, "date_s");
    if (!check_hourly(&climate.water_depth_cm, "water_depth_cm", hours, false) ||
        !check_hourly(&climate.water_ice_m, "water_ice_m", hours, false) ||
        !check_hourly(&climate.deb_X, "deb_X", hours, false) ||
        !check_hourly(&climate.rainfall_mm, "rainfall_mm", hours, false) ||
        !check_hourly(&climate.dew_mm_h, "dew_mm_h", hours, false) ||
        !check_hourly(&climate.drinking_water_available, "drinking_water_available", hours, false) ||
        !check_hourly(&climate.day_of_year, "day_of_year", hours, false) ||
        !check_hourly(&climate.hour, "hour", hours, false) || !check_hourly(&climate.date_s, "date_s", hours, false))
    {
        return {};
    }
    // the soil's hydraulics (optional): one value per depth
    F64Array *const hydraulics[] = {&climate.campbell_soil.air_entry_J_kg, &climate.campbell_soil.campbell_b,
                                    &climate.campbell_soil.saturated_conductivity_kg_s_per_m3,
                                    &climate.campbell_soil.bulk_density_Mg_m3,
                                    &climate.campbell_soil.mineral_density_Mg_m3};
    for (u64 i = 0; i < array_count(hydraulics); ++i)
    {
        *hydraulics[i] = climate_numbers(given, campbell_soil_names[i]);
        if (hydraulics[i]->count != 0 && hydraulics[i]->count != depths)
        {
            fail("microclimate: %s needs one value per depth of depths_cm (%s), not %s", campbell_soil_names[i],
                 count_text(depths).chars, count_text(hydraulics[i]->count).chars);
            return {};
        }
    }
    if (!check_hourly(&climate.zenith_deg, "zenith_deg", hours, true) ||
        !check_hourly(&climate.shade_min_percent, "shade_min_percent", hours, true) ||
        !check_hourly(&climate.shade_max_percent, "shade_max_percent", hours, true))
    {
        return {};
    }
    // the shade of every hour: 0 <= minimum <= maximum <= 100
    for (u64 hour = 0; hour < hours; ++hour)
    {
        const f64 lowest = climate.shade_min_percent.numbers[hour], highest = climate.shade_max_percent.numbers[hour];
        if (!(lowest >= 0.0 && lowest <= highest && highest <= 100.0))
        {
            fail("microclimate: the shade of hour %s must be 0 <= shade_min_percent <= shade_max_percent <= 100, "
                 "not %g and %g",
                 count_text(hour + 1).chars, lowest, highest);
            return {};
        }
    }
    for (u64 side_index = 0; side_index < array_count(climate_sides); ++side_index)
    {
        const char *side = climate_sides[side_index];
        SurfaceWeather *weather = &(side_index == 0 ? climate.open : climate.shaded);
        SoilProfile *soil = &(side_index == 0 ? climate.open_soil : climate.shaded_soil);
        char name[64]; // the element of the side, as open_temperature_air_C
        F64Array *const weather_columns[] = {&weather->temperature_air_C, &weather->humidity_air_percent,
                                             &weather->wind_speed_m_s, &weather->temperature_sky_C};
        DepthTable *const soil_tables[] = {&soil->temperature_C, &soil->humidity_air_percent,
                                           &soil->water_potential_J_kg, &soil->thermal_conductivity_W_m_K};
        // the open side is needed, the shaded one optional; of the soil, only the temperature
        const bool needed = side_index == 0;
        for (u64 i = 0; i < array_count(weather_columns); ++i)
        {
            microclimate_element_name(name, sizeof(name), side, side_weather_names[i]);
            *weather_columns[i] = climate_numbers(given, name);
            if (!check_hourly(weather_columns[i], name, hours, needed))
            {
                return {};
            }
        }
        for (u64 i = 0; i < array_count(soil_tables); ++i)
        {
            microclimate_element_name(name, sizeof(name), side, side_soil_names[i]);
            *soil_tables[i] = climate_depth_table(given, name);
            if (!check_soil_table(soil_tables[i], name, hours, depths, needed && i == 0))
            {
                return {};
            }
        }
    }
    return climate;
}

// ---- a microclimate folder (the command line) ----

// the file of a table: its name.csv
static const char *table_file(const char *name, Arena *arena)
{
    TextBuilder file = make_text_builder(arena);
    append_format(&file, "%s.csv", name);
    return file.chars;
}

inline bool is_microclimate_folder(const char *path, Arena *arena)
{
    return can_open_file(path_in_folder(path, "climate.csv", arena));
}

static ClimateValues read_microclimate_folder(const char *folder, Arena *arena)
{
    ClimateValues given = {};
    // the hourly values, the numbers of the site and the soil depths: each column a value of its own
    const char *const column_files[] = {"climate.csv", "site.csv", "depths_cm.csv"};
    for (u64 f = 0; f < array_count(column_files) && !failed(); ++f)
    {
        const NamedColumns columns =
            read_csv_numbers(path_in_folder(folder, column_files[f], arena), "microclimate", arena);
        for (u64 j = 0; j < columns.count && !failed(); ++j)
        {
            const NamedColumn *column = &columns.columns[j];
            add_climate_value(&given, column->name, column->list.numbers, column->list.count, 1, arena);
        }
    }
    // the tables, each in its file when given: a row per hour, a column per node; the columns lie
    // column after column in one block (read_csv_columns), already the table
    const ClimateTableNames tables = climate_table_names();
    for (u64 i = 0; i < tables.count && !failed(); ++i)
    {
        const char *path = path_in_folder(folder, table_file(tables.names[i], arena), arena);
        const NamedColumns columns =
            can_open_file(path) ? read_csv_numbers(path, "microclimate", arena) : NamedColumns{};
        if (columns.count > 0)
        {
            const NamedColumn *first = &columns.columns[0];
            assert(columns.columns[columns.count - 1].list.numbers ==
                   first->list.numbers + (columns.count - 1) * first->list.count);
            add_climate_value(&given, tables.names[i], first->list.numbers, first->list.count, columns.count, arena);
        }
    }
    if (failed())
    {
        return {};
    }
    return given;
}

// ---- writing a folder (the library: write_model_input in R and Julia) ----

// A CSV file of columns (header: names): value j's column column_of[j] (0 for a value of one column), its
// numbers as read back exactly (17 significant digits)
static void write_columns(const char *path, const char *const *names, const ClimateValue *const *values,
                          const u64 *column_of, u64 count, u64 rows, Arena *arena)
{
    FileWriter out = {};
    if (!begin_file_writer(&out, path, arena))
    {
        fail("cannot write %s", path);
        return;
    }
    for (u64 j = 0; j < count; ++j)
    {
        write_text(&out, j ? "," : "");
        write_text(&out, names[j]);
    }
    write_text(&out, "\n");
    for (u64 i = 0; i < rows; ++i)
    {
        for (u64 j = 0; j < count; ++j)
        {
            write_text(&out, j ? "," : "");
            // a table is stored column after column
            write_csv_number(&out, values[j]->values[column_of[j] * values[j]->rows + i], 17);
        }
        write_text(&out, "\n");
    }
    if (!end_file_writer(&out))
    {
        fail("cannot write %s", path);
    }
}

inline void write_microclimate_folder(const ClimateValues *given, const Parameters *conditions, const char *folder,
                                      Arena *arena)
{
    microclimate_from_values(given); // checked as a run reads them: nothing written that it refuses
    check_each_value(conditions);
    if (failed())
    {
        return;
    }
    // as read_microclimate_folder reads it: the numbers of the site, the depths (and the soil's
    // hydraulics at each), a file for each table, and the hourly values in climate.csv
    const char *const site_names[] = {"elevation_m", "ground_reflectivity", "diffuse_fraction"};
    const char *names[3][64];
    const ClimateValue *columns[3][64];
    u64 counts[3] = {}, rows[3] = {1, 0, 0};
    const u64 column_of[64] = {};
    const char *const files[] = {"site.csv", "depths_cm.csv", "climate.csv"};
    const ClimateValue *depths = climate_value(given, "depths_cm");
    for (u64 v = 0; v < given->count && !failed(); ++v)
    {
        const ClimateValue *value = &given->values[v];
        if (value->rows * value->columns == 0) // given empty: not given
        {
            continue;
        }
        if (is_climate_table(value->name)) // a column per node: its depth (cm), or in the pond its depth fraction
        {
            const char **node_names = push_array(arena, const char *, value->columns);
            const ClimateValue **node_values = push_array(arena, const ClimateValue *, value->columns);
            u64 *nodes = push_array(arena, u64, value->columns);
            for (u64 j = 0; j < value->columns; ++j)
            {
                TextBuilder text = make_text_builder(arena);
                if (same_text(value->name, "temperature_water_profile_C"))
                {
                    append_format(&text, "fraction_%s",
                                  exact_number_text(value->columns > 1 ? j / (f64)(value->columns - 1) : 0.0).chars);
                }
                else
                {
                    append_format(&text, "%scm",
                                  exact_number_text(depths && j < depths->rows ? depths->values[j] : (f64)j).chars);
                }
                node_names[j] = text.chars;
                node_values[j] = value;
                nodes[j] = j;
            }
            write_columns(path_in_folder(folder, table_file(value->name, arena), arena), node_names, node_values, nodes,
                          value->columns, value->rows, arena);
            continue;
        }
        const u64 f = name_in_list(value->name, site_names, array_count(site_names)) ? 0
                      : same_text(value->name, "depths_cm") ||
                              name_in_list(value->name, campbell_soil_names, array_count(campbell_soil_names))
                          ? 1
                          : 2;
        names[f][counts[f]] = value->name;
        columns[f][counts[f]++] = value;
        rows[f] = value->rows;
    }
    for (u64 f = 0; f < array_count(files) && !failed(); ++f)
    {
        write_columns(path_in_folder(folder, files[f], arena), names[f], columns[f], column_of, counts[f], rows[f],
                      arena);
    }
    const ClimateTableNames tables = climate_table_names();
    for (u64 i = 0; i < tables.count && !failed(); ++i)
    {
        const ClimateValue *table = climate_value(given, tables.names[i]);
        if (!table || table->rows * table->columns == 0)
        {
            remove(path_in_folder(folder, table_file(tables.names[i], arena), arena)); // none there: nothing to do
        }
    } // the conditions that differ from their defaults (the latitude, ...)
    const char *path = path_in_folder(folder, folder_conditions_file, arena);
    if (!failed() && !write_entire_file(path, describe_parameters(conditions, "environment_conditions", true, arena)))
    {
        fail("cannot write %s", path);
    }
}
