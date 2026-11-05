// R interface: the model compiled into R with Rcpp::sourceCpp (R/ectophys.R); results are returned
// in memory, no files written. Not part of the command-line program.

// [[Rcpp::plugins(cpp17)]]
#include "../base/types.h"
#include "../base/errors.h"

#include <Rcpp.h>
#include <assert.h>
#include <exception>

// <...>, not "...": sourceCpp also compiles the .cpp files of "..." includes, which would define
// every function twice
#include <../ectophys.cpp>

// a numeric element of an R list, copied into the arena (none when it is absent or NULL)
static Numbers numbers_or_empty(const Rcpp::List *list, const char *name, Arena *arena)
{
    if (!list->containsElementNamed(name) || Rf_isNull((*list)[name]))
        return {};
    const Rcpp::NumericVector values = (*list)[name];
    return copy_numbers(arena, values.begin(), (u64)values.size());
}

// a matrix with one row per hour and one column per soil node: R stores it column by column,
// the order of a NodeTable, so it is copied as it is
static NodeTable nodes_or_empty(const Rcpp::List *list, const char *name, Arena *arena)
{
    if (!list->containsElementNamed(name) || Rf_isNull((*list)[name]))
        return {};
    const Rcpp::NumericMatrix matrix = (*list)[name];
    NodeTable table = {};
    table.values = copy_numbers(arena, matrix.begin(), (u64)matrix.size()).values;
    table.nodes = (u64)matrix.ncol();
    table.hours = (u64)matrix.nrow();
    return table;
}

// the name of an element of one side of the microclimate (open or shaded), in text
static const char *side_element(char *text, u64 size, const char *side, const char *element)
{
    snprintf(text, size, "%s_%s", side, element);
    return text;
}

// a vector of the microclimate with one value per hour (or none, when it may be absent)
static bool check_hourly(const Numbers *values, const char *name, u64 hours, bool needed)
{
    if (values->count == hours || (!needed && values->count == 0))
        return true;
    fail("microclimate: %s needs one value per hour (%llu), not %llu", name, (unsigned long long)hours,
         (unsigned long long)values->count);
    return false;
}

// a soil table of the microclimate with one row per hour and one column per depth (or none)
static bool check_soil_table(const NodeTable *table, const char *name, u64 hours, u64 depths, bool needed)
{
    if ((table->hours == hours && table->nodes == depths) || (!needed && table->nodes == 0))
        return true;
    fail("microclimate: %s needs one row per hour (%llu) and one column per depth of depths_cm (%llu), not %llu x %llu",
         name, (unsigned long long)hours, (unsigned long long)depths, (unsigned long long)table->hours,
         (unsigned long long)table->nodes);
    return false;
}

static Microclimate microclimate_from_list(const Rcpp::List *list, Arena *arena)
{
    Microclimate m = {};
    m.shade_min_percent = numbers_or_empty(list, "shade_min_percent", arena);
    m.shade_max_percent = numbers_or_empty(list, "shade_max_percent", arena);
    m.solar_global_W_m2 = numbers_or_empty(list, "solar_global_W_m2", arena);
    m.zenith_deg = numbers_or_empty(list, "zenith_deg", arena);
    m.elevation_m = Rcpp::as<f64>((*list)["elevation_m"]);
    m.ground_reflectivity = Rcpp::as<f64>((*list)["ground_reflectivity"]);
    m.diffuse_fraction = Rcpp::as<f64>((*list)["diffuse_fraction"]);
    m.depths_cm = numbers_or_empty(list, "depths_cm", arena);
    // the pond (optional): water temperature at evenly spaced depth fractions (hour x point) and depth
    m.temperature_water_profile_C = nodes_or_empty(list, "temperature_water_profile_C", arena);
    m.water_depth_cm = numbers_or_empty(list, "water_depth_cm", arena);
    m.water_ice_m = numbers_or_empty(list, "water_ice_m", arena);
    if (m.temperature_water_profile_C.nodes > 0 && m.temperature_water_profile_C.hours != m.solar_global_W_m2.count)
    {
        fail("temperature_water_profile_C needs one row per hour of the microclimate");
        return {};
    }
    if ((!(m.water_depth_cm.count == 0) || !(m.water_ice_m.count == 0)) && m.temperature_water_profile_C.nodes == 0)
    {
        fail("water_depth_cm and water_ice_m need the water temperatures of the pond (temperature_water_profile_C)");
        return {};
    }
    const Numbers *const pond_columns[] = {&m.water_depth_cm, &m.water_ice_m};
    for (u64 i = 0; i < array_count(pond_columns); ++i)
    {
        const Numbers *hourly = pond_columns[i];
        if (hourly->count > 0 && hourly->count != m.solar_global_W_m2.count)
        {
            fail("water_depth_cm and water_ice_m need one value per hour of the microclimate");
            return {};
        }
    }
    // the food density per hour of each kind of place (optional)
    m.deb_X_surface = numbers_or_empty(list, "deb_X_surface", arena);
    m.deb_X_retreat = numbers_or_empty(list, "deb_X_retreat", arena);
    m.deb_X_water = numbers_or_empty(list, "deb_X_water", arena);
    const Numbers *const food_columns[] = {&m.deb_X_surface, &m.deb_X_retreat, &m.deb_X_water};
    for (u64 i = 0; i < array_count(food_columns); ++i)
    {
        const Numbers *food = food_columns[i];
        if (food->count > 0 && food->count != m.solar_global_W_m2.count)
        {
            fail("an hourly food density needs one value per hour of the microclimate");
            return {};
        }
    }
    // drinking (optional): the rain of the hour, the dew fall and the water to drink given
    m.rainfall_mm = numbers_or_empty(list, "rainfall_mm", arena);
    m.dew_mm_h = numbers_or_empty(list, "dew_mm_h", arena);
    m.drinking_water_available = numbers_or_empty(list, "drinking_water_available", arena);
    const Numbers *const water_columns[] = {&m.rainfall_mm, &m.dew_mm_h, &m.drinking_water_available};
    for (u64 i = 0; i < array_count(water_columns); ++i)
    {
        const Numbers *hourly = water_columns[i];
        if (hourly->count > 0 && hourly->count != m.solar_global_W_m2.count)
        {
            fail("the rain, the dew and the water to drink need one value per hour of the microclimate");
            return {};
        }
    }
    m.day_of_year = numbers_or_empty(list, "day_of_year", arena);
    if (!(m.day_of_year.count == 0) && m.day_of_year.count != m.solar_global_W_m2.count)
    {
        fail("the day of the year needs one value per hour of the microclimate");
        return {};
    }
    const u64 hours = m.solar_global_W_m2.count, depths = m.depths_cm.count;
    if (hours == 0 || depths == 0)
    {
        fail("microclimate: solar_global_W_m2 and depths_cm need at least one value");
        return {};
    }
    if (!check_hourly(&m.zenith_deg, "zenith_deg", hours, true) ||
        !check_hourly(&m.shade_min_percent, "shade_min_percent", hours, true) ||
        !check_hourly(&m.shade_max_percent, "shade_max_percent", hours, true))
        return {};
    const char *const sides[] = {"open", "shaded"};
    for (u64 side_index = 0; side_index < array_count(sides); ++side_index)
    {
        const char *side = sides[side_index];
        SurfaceWeather *weather = &(side_index == 0 ? m.open : m.shaded);
        SoilProfile *soil = &(side_index == 0 ? m.open_soil : m.shaded_soil);
        char name[64]; // the element of the side, as open_temperature_air_C
        weather->temperature_air_C =
            numbers_or_empty(list, side_element(name, sizeof(name), side, "temperature_air_C"), arena);
        weather->humidity_air_percent =
            numbers_or_empty(list, side_element(name, sizeof(name), side, "humidity_air_percent"), arena);
        weather->wind_speed_m_s =
            numbers_or_empty(list, side_element(name, sizeof(name), side, "wind_speed_m_s"), arena);
        weather->temperature_sky_C =
            numbers_or_empty(list, side_element(name, sizeof(name), side, "temperature_sky_C"), arena);
        soil->temperature_C = nodes_or_empty(list, side_element(name, sizeof(name), side, "soil_temperature_C"), arena);
        soil->air_humidity_percent =
            nodes_or_empty(list, side_element(name, sizeof(name), side, "soil_air_humidity_percent"), arena);
        soil->water_potential_J_kg =
            nodes_or_empty(list, side_element(name, sizeof(name), side, "soil_water_potential_J_kg"), arena);
        soil->thermal_conductivity_W_m_K =
            nodes_or_empty(list, side_element(name, sizeof(name), side, "soil_thermal_conductivity_W_m_K"), arena);
        // the open side is needed, the shaded one optional
        const bool needed = side_index == 0;
        const Numbers *const weather_columns[] = {&weather->temperature_air_C, &weather->humidity_air_percent,
                                                  &weather->wind_speed_m_s, &weather->temperature_sky_C};
        const char *const weather_names[] = {"temperature_air_C", "humidity_air_percent", "wind_speed_m_s",
                                             "temperature_sky_C"};
        for (u64 i = 0; i < array_count(weather_columns); ++i)
        {
            if (!check_hourly(weather_columns[i], side_element(name, sizeof(name), side, weather_names[i]), hours,
                              needed))
                return {};
        }
        const NodeTable *const soil_tables[] = {&soil->temperature_C, &soil->air_humidity_percent,
                                                &soil->water_potential_J_kg, &soil->thermal_conductivity_W_m_K};
        const char *const soil_names[] = {"soil_temperature_C", "soil_air_humidity_percent",
                                          "soil_water_potential_J_kg", "soil_thermal_conductivity_W_m_K"};
        for (u64 i = 0; i < array_count(soil_tables); ++i)
        {
            if (!check_soil_table(soil_tables[i], side_element(name, sizeof(name), side, soil_names[i]), hours, depths,
                                  needed && i == 0))
                return {};
        }
    }
    return m;
}

// The parameters of R (a named character vector, every value as text).
static Parameters parameters_from(const Rcpp::CharacterVector *parameters, Arena *arena)
{
    Parameters p = default_parameters();
    Rcpp::CharacterVector names = parameters->names();
    for (R_xlen_t i = 0; i < parameters->size(); ++i)
    {
        set_parameter(&p, CHAR(STRING_ELT(names, i)), CHAR(STRING_ELT(*parameters, i)), arena);
    }
    return p;
}

// A life cycle of R: list(stages = <the parameters (as text) of embryo, larva, juvenile and
// adult>, periods = <list of list(name, parameters, hours = <0/1 per hour>, stages =
// <names>)>).
static LifeCycle life_cycle_from(const Rcpp::List *list, Arena *arena)
{
    LifeCycle cycle = {};
    const Rcpp::List stages = (*list)["stages"];
    if (stages.size() != (R_xlen_t)Stage_count)
    {
        fail("a life cycle has the parameters of the four stages");
        return {};
    }
    for (u64 i = 0; i < Stage_count; ++i)
    {
        const Rcpp::CharacterVector stage(stages[i]);
        cycle.stages[i] = parameters_from(&stage, arena);
    }
    const Rcpp::List periods = (*list)["periods"];
    for (R_xlen_t i = 0; i < periods.size(); ++i)
    {
        const Rcpp::List item = periods[i];
        if (cycle.period_count == array_count(cycle.periods))
        {
            fail("life cycle: at most %d periods", (s32)array_count(cycle.periods));
            return {};
        }
        Period *period = &cycle.periods[cycle.period_count++];
        if (!copy_name(period->name, name_size, Rcpp::as<const char *>(item["name"])))
        {
            fail("life cycle: the name of a period is longer than %d characters", (s32)name_size - 1);
            return {};
        }
        const Rcpp::CharacterVector parameters(item["parameters"]);
        period->parameters = parameters_from(&parameters, arena);
        const Rcpp::NumericVector hours = item["hours"];
        const u64 hour_count = (u64)hours.size();
        u8 *in_period = push_array(arena, u8, hour_count);
        for (u64 h = 0; h < hour_count; ++h)
            in_period[h] = hours[h] != 0.0;
        period->hours = in_period;
        period->hour_count = hour_count;
        const Rcpp::CharacterVector stages = item["stages"];
        const u64 stage_count = (u64)stages.size();
        if (stage_count > Stage_count)
        {
            fail("period %s: at most %d stages", period->name, (s32)Stage_count);
            return {};
        }
        for (u64 s = 0; s < stage_count; ++s)
            period->stages[period->stage_count++] = parse_stage(CHAR(STRING_ELT(stages, s)));
    }
    return cycle;
}

// The known numeric (and logical) columns of an R list or data frame, copied into the arena;
// dates, text and other columns are ignored.
static NamedColumns columns_from(const Rcpp::List *columns, Arena *arena)
{
    Rcpp::CharacterVector column_names = columns->names();
    NamedColumns data = {};
    for (R_xlen_t i = 0; i < columns->size(); ++i)
    {
        SEXP column = (*columns)[i];
        const char *name = CHAR(STRING_ELT(column_names, i));
        if ((!Rf_isNumeric(column) && !Rf_isLogical(column)) || !known_column(name))
            continue;
        if (given_column(&data, name))
        {
            fail("environment column given twice: %s", name);
            return {};
        }
        NamedColumn *named = named_column(&data, copy_text(arena, name));
        if (!named)
            return {};
        const Rcpp::NumericVector values(column); // (logical values as numbers)
        const Numbers copy = copy_numbers(arena, values.begin(), (u64)values.size());
        named->values.values = (f64 *)copy.values;
        named->values.count = named->values.capacity = copy.count;
    }
    return data;
}

// raises the error of the model in R (Rcpp::stop throws, and the export's catch turns it into
// an R error); the error is cleared first, as R may not come back to this call
[[noreturn]] static void stop_with_error()
{
    char message[sizeof(global_error.message)];
    take_error(message, sizeof(message));
    Rcpp::stop("%s", message);
}

// list(output = <list of columns>, info = <named character vector>)
static Rcpp::List result_to_list(const SimulationResult *result)
{
    const u64 columns = result->column_count, rows = result_rows(result);
    Rcpp::List output(columns);
    Rcpp::CharacterVector names(columns);
    for (u64 j = 0; j < columns; ++j)
    {
        Rcpp::NumericVector values(rows);
        for (u64 i = 0; i < rows; ++i)
            values[i] = result->values.values[i * columns + j];
        output[j] = values;
        names[j] = result->columns[j];
    }
    output.names() = names;
    Rcpp::CharacterVector info(result->info_count);
    Rcpp::CharacterVector info_names(result->info_count);
    for (u64 i = 0; i < result->info_count; ++i)
    {
        info[i] = result->info[i].value;
        info_names[i] = result->info[i].name;
    }
    info.names() = info_names;
    return Rcpp::List::create(Rcpp::Named("output") = output, Rcpp::Named("info") = info);
}

// A run: environment is a list of numeric columns, or microclimate a list prepared by R/ectophys.R
// (with behaviour).
// [[Rcpp::export]]
Rcpp::List model_run_cpp(Rcpp::CharacterVector parameters, Rcpp::Nullable<Rcpp::List> environment,
                         Rcpp::Nullable<Rcpp::List> microclimate, Rcpp::Nullable<Rcpp::List> life_cycle)
{
    Arena call = {}; // of the call: freed before it returns or raises its error
    try
    {
        clear_error(); // an error left by an earlier call that R interrupted is not this call's
        const Parameters p = parameters_from(&parameters, &call);
        LifeCycle cycle = {};
        if (life_cycle.isNull())
        {
            cycle = single_animal(&p);
        }
        else
        {
            const Rcpp::List list(life_cycle.get());
            cycle = life_cycle_from(&list, &call);
        }
        if (!microclimate.isNull())
        {
            const Rcpp::List list(microclimate.get());
            const Microclimate climate = microclimate_from_list(&list, &call);
            if (failed())
                stop_with_error();
            const SimulationResult result = run_simulation(&cycle, &climate, &call);
            if (failed())
                stop_with_error();
            const Rcpp::List returned = result_to_list(&result);
            free_arena(&call);
            return returned;
        }
        if (environment.isNull())
            Rcpp::stop("a run needs an environment or a microclimate"); // the prefix is added below
        // time is needed by a transient run and mode given; the weather is optional in mode given
        const Rcpp::List list(environment.get());
        const NamedColumns columns = columns_from(&list, &call);
        const EnvironmentTable table = environment_table(&columns,
                                                         same_text(p.mode, run_mode_names[RunMode_transient]) ||
                                                             same_text(p.mode, run_mode_names[RunMode_given]),
                                                         !same_text(p.mode, run_mode_names[RunMode_given]), &call);
        if (failed())
            stop_with_error();
        const SimulationResult result = run_simulation(&cycle, &table, &call);
        if (failed())
            stop_with_error();
        const Rcpp::List returned = result_to_list(&result);
        free_arena(&call);
        return returned;
    }
    catch (const std::exception &error)
    {
        free_arena(&call);
        Rcpp::stop("ectophys: %s", error.what());
    }
    catch (...) // an R error on its way through (Rcpp's long jump)
    {
        free_arena(&call);
        throw;
    }
}

// The body geometry for each standard mass (g).
// [[Rcpp::export]]
Rcpp::List body_geometry_cpp(Rcpp::CharacterVector parameters, Rcpp::NumericVector standard_masses_g)
{
    Arena call = {};
    try
    {
        clear_error();
        const Parameters p = parameters_from(&parameters, &call);
        const Numbers masses = copy_numbers(&call, standard_masses_g.begin(), (u64)standard_masses_g.size());
        const SimulationResult result = body_geometry(&p, &masses, &call);
        if (failed())
            stop_with_error();
        const Rcpp::List returned = result_to_list(&result);
        free_arena(&call);
        return returned;
    }
    catch (const std::exception &error)
    {
        free_arena(&call);
        Rcpp::stop("ectophys: %s", error.what());
    }
    catch (...) // an R error on its way through (Rcpp's long jump)
    {
        free_arena(&call);
        throw;
    }
}

// T_c from the measured skin temperature of every row of the environment.
// [[Rcpp::export]]
Rcpp::List core_from_skin_cpp(Rcpp::CharacterVector parameters, Rcpp::List environment)
{
    Arena call = {};
    try
    {
        clear_error();
        const NamedColumns columns = columns_from(&environment, &call);
        const EnvironmentTable table = environment_table(&columns, false, true, &call);
        const Parameters p = parameters_from(&parameters, &call);
        if (failed())
            stop_with_error();
        const SimulationResult result = core_from_skin(&p, &table, &call);
        if (failed())
            stop_with_error();
        const Rcpp::List returned = result_to_list(&result);
        free_arena(&call);
        return returned;
    }
    catch (const std::exception &error)
    {
        free_arena(&call);
        Rcpp::stop("ectophys: %s", error.what());
    }
    catch (...) // an R error on its way through (Rcpp's long jump)
    {
        free_arena(&call);
        throw;
    }
}

// The environment table of a microhabitat (surface, water, retreat_open_<d>cm or
// retreat_shade_<d>cm) from a microclimate list (R/ectophys.R). surface_node: the soil node of the
// substrate at the surface (0 = surface); in water the animal is at water_depth_fraction of the
// pond. Returns list(columns = <named list>, soil_node = <0-based node of the substrate>).
// [[Rcpp::export]]
Rcpp::List microhabitat_environment_cpp(Rcpp::List microclimate, SEXP microhabitat, f64 shade_percent, s32 surface_node,
                                        f64 water_depth_fraction, SEXP water_properties)
{
    Arena call = {};
    try
    {
        clear_error();
        const Microclimate climate = microclimate_from_list(&microclimate, &call);
        const Microhabitat place =
            parse_microhabitat(Rcpp::as<const char *>(microhabitat), &climate, (u64)surface_node);
        Parameters p = default_parameters();
        p.water_properties = copy_text(&call, Rcpp::as<const char *>(water_properties));
        const ModelOptions options = resolve_options(&p);
        if (failed())
            stop_with_error();
        const PondWater water = {options.water_properties};
        const NamedColumns columns =
            microhabitat_environment(&climate, &place, shade_percent, water_depth_fraction, &water, &call);
        if (failed())
            stop_with_error();
        Rcpp::List output(columns.count);
        Rcpp::CharacterVector names(columns.count);
        for (u64 j = 0; j < columns.count; ++j)
        {
            const F64List *values = &columns.columns[j].values;
            output[j] = Rcpp::NumericVector(values->values, values->values + values->count);
            names[j] = columns.columns[j].name;
        }
        output.names() = names;
        const Rcpp::List returned =
            Rcpp::List::create(Rcpp::Named("columns") = output, Rcpp::Named("soil_node") = (s32)place.node);
        free_arena(&call);
        return returned;
    }
    catch (const std::exception &error)
    {
        free_arena(&call);
        Rcpp::stop("ectophys: %s", error.what());
    }
    catch (...) // an R error on its way through (Rcpp's long jump)
    {
        free_arena(&call);
        throw;
    }
}

// One decision of behaviour at one hour of a microclimate, for an animal with a given core
// temperature and body mass in a given place; returns list(steps = <the steps of the rules
// in words>, options = <columns: every option predicted, with its step>, chosen = <row of
// the chosen option, 1-based, or NA when it was not predicted>, place = <the place chosen,
// in words>).
// [[Rcpp::export]]
Rcpp::List explain_behaviour_cpp(Rcpp::CharacterVector parameters, Rcpp::List microclimate, s32 hour,
                                 f64 temperature_core_C, f64 body_mass_kg, SEXP microhabitat, f64 shade_percent,
                                 f64 water_depth_fraction, f64 time_since_contact_s)
{
    Arena call = {};
    Arena decision = {}; // the decision's temporary memory: the steps, in the call's arena, outlive it
    try
    {
        clear_error();
        const Parameters p = parameters_from(&parameters, &call);
        const Microclimate climate = microclimate_from_list(&microclimate, &call);
        if (failed())
            stop_with_error();
        const ModelOptions model_options = resolve_options(&p);
        const PondWater water = {model_options.water_properties};
        const PlaceConditions places = make_place_conditions(&climate, &water, &call);
        PlaceRows rows = {};
        const Animal animal = make_animal(&p, p.standard_mass_g);
        if (failed())
            stop_with_error();
        const BodyInputs inputs = default_body_inputs();
        const BehaviourRules rules = make_behaviour_rules(&p, &animal, &places);
        if (failed())
            stop_with_error();
        Place current = {};
        current.microhabitat = parse_microhabitat(Rcpp::as<const char *>(microhabitat), &climate, 0);
        if (failed())
            stop_with_error();
        current.shade_percent = shade_percent;
        current.water_depth_fraction = water_depth_fraction;
        current.posture = animal.default_posture;
        BehaviourExplanation explanation = {};
        explanation.arena = &call;
        BehaviourMemory memory = {};
        memory.arena = &decision;
        memory.explanation = &explanation;
        const Numbers *times = &places.times;
        if (hour < 0 || hour + 1 >= (s32)times->count)
            Rcpp::stop("hour outside the microclimate");
        const Place chosen =
            choose_place(&rules, &memory, &animal, &inputs, &places, &rows, hour, times->values[hour],
                         times->values[hour + 1], temperature_core_C, body_mass_kg, &current, time_since_contact_s, 0);
        if (failed())
            stop_with_error();
        const u64 n = explanation.option_count;
        Rcpp::CharacterVector place_name(n), step(n);
        Rcpp::CharacterVector state_name(n);
        Rcpp::NumericVector shade(n), depth(n), orientation(n), temperature(n), steady(n), hydration(n), thermal(n),
            hydric(n);
        s32 chosen_row = NA_INTEGER;
        for (u64 i = 0; i < n; ++i)
        {
            const BehaviourOption *o = &explanation.options[i].option;
            step[i] = explanation.options[i].step;
            const bool retreat = o->place.microhabitat.kind == MicrohabitatKind_retreat;
            const bool in_water = o->place.microhabitat.kind == MicrohabitatKind_water;
            char label[64];
            if (retreat)
            {
                snprintf(label, sizeof(label), "retreat_%s%gcm",
                         o->place.microhabitat.shaded_ground ? "shade_" : "open_",
                         climate.depths_cm.values[o->place.microhabitat.node]);
            }
            else
            {
                snprintf(label, sizeof(label), "%s", in_water ? "water" : "surface");
            }
            place_name[i] = label;
            shade[i] = retreat || in_water ? NA_REAL : o->place.shade_percent;
            depth[i] = in_water ? o->place.water_depth_fraction : NA_REAL;
            const Orientation s = o->place.posture.orientation;
            orientation[i] = s == Orientation_normal_to_sun ? 1 : s == Orientation_parallel_to_sun ? 2 : 0;
            assert(o->place.posture.body_state < animal.options.body_state_count);
            state_name[i] = animal.options.body_states[o->place.posture.body_state].name;
            temperature[i] = o->temperature_predicted_C;
            steady[i] = o->temperature_steady_C;
            hydration[i] = o->hydration_predicted;
            thermal[i] = o->temperature_shortfall_C;
            hydric[i] = o->hydration_shortfall;
            // the last prediction of the chosen place (a place can be predicted twice)
            if (same_place(&o->place, &chosen))
                chosen_row = (s32)i + 1;
        }
        Rcpp::List options = Rcpp::List::create(
            Rcpp::Named("step") = step, Rcpp::Named("microhabitat") = place_name, Rcpp::Named("shade_percent") = shade,
            Rcpp::Named("water_depth_fraction") = depth, Rcpp::Named("orientation") = orientation,
            Rcpp::Named("body_state") = state_name, Rcpp::Named("temperature_predicted_C") = temperature,
            Rcpp::Named("temperature_steady_C") = steady, Rcpp::Named("hydration_predicted") = hydration,
            Rcpp::Named("temperature_shortfall_C") = thermal, Rcpp::Named("hydration_shortfall") = hydric);
        Rcpp::CharacterVector steps(explanation.steps, explanation.steps + explanation.step_count);
        const Rcpp::List result = Rcpp::List::create(
            Rcpp::Named("steps") = steps, Rcpp::Named("options") = options, Rcpp::Named("chosen") = chosen_row,
            Rcpp::Named("place") = describe_place(&chosen, &climate, &animal.options).chars);
        free_arena(&decision);
        free_arena(&call);
        return result;
    }
    catch (const std::exception &error)
    {
        free_arena(&decision);
        free_arena(&call);
        Rcpp::stop("ectophys: %s", error.what());
    }
    catch (...) // an R error on its way through (Rcpp's long jump)
    {
        free_arena(&decision);
        free_arena(&call);
        throw;
    }
}

// Every parameter with its kind (parameters, settings or environment), group, default and
// description.
// [[Rcpp::export]]
Rcpp::DataFrame model_parameter_table_cpp()
{
    const Parameters defaults = default_parameters();
    Arena arena = {}; // the lines and fields of the table, while it is read
    const TextList lines = split_text(&arena, parameter_table(&defaults, &arena), '\n');
    const u64 rows = lines.count - 1; // after the header
    Rcpp::CharacterVector name(rows), kind(rows), type(rows), group(rows), value(rows), description(rows);
    for (u64 i = 0; i < rows; ++i)
    {
        // six fields between tabs, the description last (it has no tab)
        const TextList field = split_text(&arena, lines.texts[i + 1], '\t');
        assert(field.count == 6);
        name[i] = field.texts[0];
        kind[i] = field.texts[1];
        type[i] = field.texts[2];
        group[i] = field.texts[3];
        value[i] = field.texts[4];
        description[i] = field.texts[5];
    }
    free_arena(&arena);
    return Rcpp::DataFrame::create(Rcpp::Named("name") = name, Rcpp::Named("kind") = kind, Rcpp::Named("type") = type,
                                   Rcpp::Named("group") = group, Rcpp::Named("default") = value,
                                   Rcpp::Named("description") = description, Rcpp::Named("stringsAsFactors") = false);
}
