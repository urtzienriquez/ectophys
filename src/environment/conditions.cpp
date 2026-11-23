// In the order of the members, which is the order of the checks, so the first missing column is named.
struct ColumnDefinition
{
    const char *name;
    f64 Conditions::*conditions_member;
    f64 default_value;
    bool required;
    NumberRange range;
};
#define COLUMN_OF_MEMBER(member, default_value, required, range)                                                       \
    {#member, &Conditions::member, default_value, required, range},
const ColumnDefinition column_definitions[] = {CONDITIONS_COLUMNS(COLUMN_OF_MEMBER)};
#undef COLUMN_OF_MEMBER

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
    // first row with time_s >= the requested time: the hint, the row after it, or a search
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
    return {upper, time_s != values[upper]}; // exactly at a row: not interpolated
}

static bool check_conditions(const Conditions *conditions)
{
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        const ColumnDefinition *column = &column_definitions[c];
        const f64 value = conditions->*(column->conditions_member);
        if (isnan(value) && isnan(column->default_value))
        {
            continue; // not given
        }
        if (!in_range(value, &column->range))
        {
            fail("%s must be in %s, not %g", column->name, range_text(&column->range).chars, value);
            return false;
        }
    }
    if (conditions->foraging != 0.0 && conditions->foraging != 1.0)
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
            value = weight < 0.5 ? va : vb;
        }
        else
        {
            value = va + weight * (vb - va);
        }
        result.*conditions_member = value;
    }
    result.time_s = time_s;
    // held over the hour that starts at the row, not interpolated: drinking water, the hour of the
    // day (23 h is followed by 0 h), the start of soil contact (a new contact starts at its row), the day
    result.drinking_water_available = weight < 1.0 ? a->drinking_water_available : b->drinking_water_available;
    result.hour = weight < 1.0 ? a->hour : b->hour;
    result.soil_contact_start_s = weight < 1.0 ? a->soil_contact_start_s : b->soil_contact_start_s;
    result.day_of_year = weight < 1.0 ? a->day_of_year : b->day_of_year;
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
    // the columns, each looked up once: its numbers (0 when absent, so the default is used) and
    // whether every row needs a value; unknown columns are ignored
    const f64 *numbers[array_count(column_definitions)] = {};
    bool needed[array_count(column_definitions)] = {};
    u64 row_count = 0;
    bool first = true;
    for (u64 c = 0; c < array_count(column_definitions); ++c)
    {
        const ColumnDefinition *definition = &column_definitions[c];
        const NamedColumn *found = given_column(data, definition->name);
        needed[c] = (definition->required && needs_weather) || (needs_time && same_text(definition->name, "time_s"));
        if (!found)
        {
            if (needed[c])
            {
                fail("environment is missing column: %s", definition->name);
                return {};
            }
            continue;
        }
        if (found->text)
        {
            fail("environment column %s is not numbers: %s", definition->name, found->text);
            return {};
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
        numbers[c] = found->list.numbers;
    }
    if (row_count == 0)
    {
        fail("environment has no rows");
        return {};
    }
    // the rows, each filled, checked and its time kept
    Conditions *rows = push_array(arena, Conditions, row_count);
    f64 *times = push_array(arena, f64, row_count);
    for (u64 i = 0; i < row_count; ++i)
    {
        Conditions *row = &rows[i];
        for (u64 c = 0; c < array_count(column_definitions); ++c)
        {
            const ColumnDefinition *definition = &column_definitions[c];
            const f64 value = numbers[c] ? numbers[c][i] : NAN;
            if (isnan(value) && needed[c])
            {
                fail("missing value in required column %s in row %s", definition->name, count_text(i + 1).chars);
                return {};
            }
            row->*(definition->conditions_member) = row_or_default(value, definition->default_value);
        }
        if (!check_conditions(row))
        {
            add_to_error(" (in row %s of the environment)", count_text(i + 1).chars);
            return {};
        }
        if (needs_time && i > 0 && !(row->time_s > rows[i - 1].time_s))
        {
            fail("environment time_s must be strictly increasing");
            return {};
        }
        if (isnan(row->temperature_substrate_C))
        {
            row->temperature_substrate_C = row->temperature_air_C;
        }
        times[i] = row->time_s;
    }
    return {rows, row_count, {times, row_count}};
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
