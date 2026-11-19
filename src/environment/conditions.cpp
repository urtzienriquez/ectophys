#include "conditions.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <stdio.h>

#include "../base/numbers.h"
#include "../base/text.h"

// The definition of a column ectophys knows (no data): its name, the member of Conditions it
// fills, its default when the column is absent, and whether a run with the weather needs it;
// made from CONDITIONS_COLUMNS (conditions.h), in the order of the members (the order of the
// checks, so the first missing column is named)
struct ColumnDefinition
{
    const char *name;
    f64 Conditions::*conditions_member;
    f64 default_value;
    bool required;
};
#define COLUMN_OF_MEMBER(member, default_value, required) {#member, &Conditions::member, default_value, required},
const ColumnDefinition column_definitions[] = {CONDITIONS_COLUMNS(COLUMN_OF_MEMBER)};
#undef COLUMN_OF_MEMBER

// the range of a value of the conditions
struct ConditionsRange
{
    f64 Conditions::*conditions_member;
    const char *name;
    f64 lowest, highest;
};
const ConditionsRange conditions_ranges[] = {
    {&Conditions::humidity_air_percent, "humidity_air_percent", 0.0, 100.0},
    {&Conditions::cover_fraction, "cover_fraction", 0.0, 1.0},
    {&Conditions::cover_transmissivity, "cover_transmissivity", 0.0, 1.0},
    {&Conditions::ground_reflectivity, "ground_reflectivity", 0.0, 1.0},
    {&Conditions::drinking_water_available, "drinking_water_available", 0.0, 1.0},
    {&Conditions::water_depth_fraction, "water_depth_fraction", 0.0, 1.0},
    {&Conditions::zenith_deg, "zenith_deg", 0.0, 180.0},
    {&Conditions::day_of_year, "day_of_year", 1.0, 366.0},
    {&Conditions::wind_speed_m_s, "wind_speed_m_s", 0.0, INFINITY},
    {&Conditions::solar_direct_W_m2, "solar_direct_W_m2", 0.0, INFINITY},
    {&Conditions::solar_scattered_W_m2, "solar_scattered_W_m2", 0.0, INFINITY},
    {&Conditions::longwave_sky_W_m2, "longwave_sky_W_m2", 0.0, INFINITY},
    {&Conditions::longwave_ground_W_m2, "longwave_ground_W_m2", 0.0, INFINITY},
    {&Conditions::substrate_conductivity_W_m_K, "substrate_conductivity_W_m_K", 0.0, INFINITY},
    {&Conditions::submersion_depth_m, "submersion_depth_m", 0.0, INFINITY},
    {&Conditions::rainfall_mm, "rainfall_mm", 0.0, INFINITY},
    {&Conditions::dew_mm_h, "dew_mm_h", 0.0, INFINITY},
};

static TimeInterval find_time_interval(const F64Array *times, f64 time_s, u64 *hint)
{
    assert(times->count > 0);
    const u64 time_count = times->count;
    const f64 *values = times->numbers;
    if (time_count == 1 || time_s <= values[0])
    {
        return {0, false};
    }
    if (time_s >= values[time_count - 1])
    {
        return {time_count - 1, false};
    }
    // first row with time_s >= the requested time: that of the last search, the one after it, or
    // searched
    u64 upper = *hint;
    if (!(upper >= 1 && upper < time_count && values[upper - 1] < time_s && time_s <= values[upper]))
    {
        ++upper;
        if (!(upper >= 1 && upper < time_count && values[upper - 1] < time_s && time_s <= values[upper]))
        {
            upper = 1 + first_not_below(values + 1, time_count - 2, time_s);
        }
    }
    *hint = upper;
    return {upper, time_s != values[upper]}; // at a row: its own values, not interpolated to them
}

static bool check_conditions(const Conditions *conditions)
{
    for (u64 i = 0; i < array_count(conditions_ranges); ++i)
    {
        const ConditionsRange *range = &conditions_ranges[i];
        const f64 value = conditions->*(range->conditions_member);
        if (value < range->lowest || value > range->highest) // NaN (not given) passes
        {
            fail("%s must be from %g to %g, not %g", range->name, range->lowest, range->highest, value);
            return false;
        }
    }
    if (conditions->hour < 0.0 || conditions->hour >= 24.0) // half-hour rows: 23.5
    {
        fail("hour must be from 0 to below 24, not %g", conditions->hour);
        return false;
    }
    if (!(conditions->pressure_Pa > 0.0))
    {
        fail("pressure_Pa must be positive, not %g", conditions->pressure_Pa);
        return false;
    }
    // a body's hydration (m / W) as hydration_initial; foraging 0 or 1
    if (conditions->hydration <= 0.0 || conditions->hydration > 1.0)
    {
        fail("hydration must be above 0 and at most 1, not %g", conditions->hydration);
        return false;
    }
    if (!isnan(conditions->foraging) && conditions->foraging != 0.0 && conditions->foraging != 1.0)
    {
        fail("foraging must be 0 or 1, not %g", conditions->foraging);
        return false;
    }
    return true;
}

static Conditions interpolate_conditions(const Conditions *a, const Conditions *b, f64 time_s)
{
    // x(t) = x_a + w (x_b - x_a), w = (t - t_a) / (t_b - t_a)
    assert(b->time_s > a->time_s);
    const f64 weight = (time_s - a->time_s) / (b->time_s - a->time_s);
    assert(weight >= 0.0 && weight <= 1.0);
    Conditions result = {};
    for (u64 column_index = 0; column_index < array_count(column_definitions); ++column_index)
    {
        f64 Conditions::*conditions_member = column_definitions[column_index].conditions_member;
        const f64 va = a->*conditions_member;
        const f64 vb = b->*conditions_member;
        f64 value;
        if (!isfinite(va) || !isfinite(vb))
        {
            value = weight < 0.5 ? va : vb; // missing and infinite values are not interpolated (the nearer row)
        }
        else
        {
            value = va + weight * (vb - va);
        }
        result.*conditions_member = value;
    }
    result.time_s = time_s;
    // the water to drink holds over the hour that starts at the row (not interpolated), and so
    // does the hour of the day (23 h is followed by 0 h)
    result.drinking_water_available = weight < 1.0 ? a->drinking_water_available : b->drinking_water_available;
    result.hour = weight < 1.0 ? a->hour : b->hour;
    // and so does the start of the contact with the soil (a new contact starts at its row)
    result.soil_contact_start_s = weight < 1.0 ? a->soil_contact_start_s : b->soil_contact_start_s;
    result.day_of_year = weight < 1.0 ? a->day_of_year : b->day_of_year; // and so does the day
    return result;
}

static f64 row_or_default(f64 row_value, f64 default_value)
{
    return isnan(row_value) ? default_value : row_value;
}

static bool fully_under_water(const Conditions *conditions)
{
    return !isnan(conditions->temperature_water_C) && conditions->water_depth_fraction > 0.0;
}

static Conditions default_conditions()
{
    Conditions conditions = {};
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        conditions.*(column_definitions[c].conditions_member) = column_definitions[c].default_value;
    }
    return conditions;
}

static Conditions missing_conditions()
{
    Conditions conditions = {};
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        conditions.*(column_definitions[c].conditions_member) = NAN;
    }
    return conditions;
}

static NamedColumns columns_with_values(const Conditions *rows, u64 row_count, Arena *arena)
{
    NamedColumns columns = {};
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        const ColumnDefinition *definition = &column_definitions[c];
        bool has_value = false;
        for (u64 i = 0; i < row_count && !has_value; ++i)
        {
            has_value = !isnan(rows[i].*(definition->conditions_member));
        }
        if (!has_value)
        {
            continue;
        }
        NamedColumn *column = named_column(&columns, definition->name);
        if (!column)
        {
            return {};
        }
        f64 *values = push_array(arena, f64, row_count);
        for (u64 i = 0; i < row_count; ++i)
        {
            values[i] = rows[i].*(definition->conditions_member);
        }
        column->list = {values, row_count, row_count};
    }
    return columns;
}

static EnvironmentTable environment_table(const NamedColumns *data, bool needs_time, bool needs_weather, Arena *arena)
{
    EnvironmentTable table = {};
    // the number of rows is that of the known columns given; unknown columns are ignored
    u64 row_count = 0;
    bool first = true;
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        const ColumnDefinition *definition = &column_definitions[c];
        const NamedColumn *found = given_column(data, definition->name);
        if (found && found->text) // a column the model reads (others are skipped)
        {
            fail("environment column %s is not numbers: %s", definition->name, found->text);
            return {};
        }
        if (!found)
        {
            if ((definition->required && needs_weather) || (needs_time && same_text(definition->name, "time_s")))
            {
                fail("environment is missing column: %s", definition->name);
                return {};
            }
            continue;
        }
        if (first)
        {
            row_count = found->list.count;
            first = false;
        }
        else if (found->list.count != row_count)
        {
            fail("environment columns differ in length: %s", definition->name);
            return {};
        }
    }
    if (row_count == 0)
    {
        fail("environment has no rows");
        return {};
    }
    Conditions *rows = push_array(arena, Conditions, row_count); // every member written below (a column each)
    table.rows = rows;
    table.row_count = row_count;
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        const ColumnDefinition *definition = &column_definitions[c];
        const NamedColumn *found = given_column(data, definition->name);
        for (u64 i = 0; i < row_count; ++i)
        {
            f64 value = definition->default_value;
            if (found)
            {
                value = found->list.numbers[i];
                if (isnan(value) && definition->required && needs_weather)
                {
                    fail("missing value in required column %s in row %s", definition->name, count_text(i + 1).chars);
                    return {};
                }
                // the weather and the time are finite (Inf has a meaning elsewhere: unlimited food, ...)
                const bool is_time = needs_time && same_text(definition->name, "time_s");
                if ((isinf(value) && (definition->required || is_time)) || (isnan(value) && is_time))
                {
                    fail("environment: %s must be a finite number: %g in row %s", definition->name, value,
                         count_text(i + 1).chars);
                    return {};
                }
                if (isnan(value))
                {
                    value = definition->default_value;
                }
            }
            rows[i].*(definition->conditions_member) = value;
        }
    }
    for (u64 conditions_index = 0; conditions_index < row_count; ++conditions_index)
    {
        Conditions *conditions = &rows[conditions_index];
        if (!check_conditions(conditions))
        {
            add_to_error(" (in row %s of the environment)", count_text(conditions_index + 1).chars);
            return {};
        }
        if (isnan(conditions->temperature_substrate_C))
        {
            conditions->temperature_substrate_C = conditions->temperature_air_C;
        }
    }
    f64 *times = push_array(arena, f64, row_count);
    for (u64 i = 0; i < row_count; ++i)
    {
        times[i] = rows[i].time_s;
    }
    table.times_s.numbers = times;
    table.times_s.count = row_count;
    if (needs_time)
    {
        for (u64 i = 1; i < row_count; ++i)
        {
            if (!(rows[i].time_s > rows[i - 1].time_s))
            {
                fail("environment time_s must be strictly increasing");
                return {};
            }
        }
    }
    return table;
}

static Conditions conditions_at(const EnvironmentTable *table, f64 time_s, u64 *time_hint)
{
    const TimeInterval interval = find_time_interval(&table->times_s, time_s, time_hint);
    if (!interval.between)
    {
        return table->rows[interval.upper];
    }
    return interpolate_conditions(&table->rows[interval.upper - 1], &table->rows[interval.upper], time_s);
}

static F64Array table_column(const EnvironmentTable *table, f64 Conditions::*conditions_member, bool every_row,
                             Arena *arena)
{
    f64 *values = push_array(arena, f64, table->row_count);
    bool any = false;
    for (u64 i = 0; i < table->row_count; ++i)
    {
        const f64 value = table->rows[i].*conditions_member;
        if (isnan(value) && every_row)
        {
            return {};
        }
        any = any || !isnan(value);
        values[i] = value;
    }
    if (!any)
    {
        return {};
    }
    F64Array column = {values, table->row_count};
    return column;
}
