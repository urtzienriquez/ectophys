// R interface: the model compiled into R with Rcpp::sourceCpp (see R/ectophys.R).
// Results are returned to R in memory; no files are written. This file is not part of
// the command-line program (build.sh leaves it out).
//

// [[Rcpp::plugins(cpp17)]]
#include "../core/types.h"
#include "../core/errors.h"

#include <Rcpp.h>
#include <assert.h>
#include <exception>
#include <map>
#include <string>
#include <vector>

// the whole model, as one translation unit (src/ectophys.cpp). Included with <...> so
// that sourceCpp, which compiles the .cpp files it finds through "..." includes, does not
// compile every module a second time.
#include <../ectophys.cpp>

static std::vector<f64> numbers_or_empty(const Rcpp::List *list, const char *name)
{
    if (!list->containsElementNamed(name) || Rf_isNull((*list)[name]))
        return {};
    return Rcpp::as<std::vector<f64>>((*list)[name]);
}

// a matrix with one row per hour and one column per soil node: R stores it column by column,
// the order of a NodeTable, so it is copied as it is
static NodeTable nodes_or_empty(const Rcpp::List *list, const char *name)
{
    if (!list->containsElementNamed(name) || Rf_isNull((*list)[name]))
        return {};
    const Rcpp::NumericMatrix matrix = (*list)[name];
    NodeTable table = {};
    table.values.assign(matrix.begin(), matrix.end());
    table.nodes = (u64)matrix.ncol();
    table.hours = (u64)matrix.nrow();
    return table;
}

static Microclimate microclimate_from_list(const Rcpp::List *list)
{
    Microclimate m = {};
    m.shade_min_percent = numbers_or_empty(list, "shade_min_percent");
    m.shade_max_percent = numbers_or_empty(list, "shade_max_percent");
    m.solar_global_W_m2 = numbers_or_empty(list, "solar_global_W_m2");
    m.zenith_deg = numbers_or_empty(list, "zenith_deg");
    m.elevation_m = Rcpp::as<f64>((*list)["elevation_m"]);
    m.ground_reflectivity = Rcpp::as<f64>((*list)["ground_reflectivity"]);
    m.diffuse_fraction = Rcpp::as<f64>((*list)["diffuse_fraction"]);
    m.depths_cm = numbers_or_empty(list, "depths_cm");
    // the pond (optional): the water temperature at evenly spaced depth fractions (an hour x
    // point matrix) and the depth
    m.temperature_water_profile_C = nodes_or_empty(list, "temperature_water_profile_C");
    m.water_depth_cm = numbers_or_empty(list, "water_depth_cm");
    m.water_ice_m = numbers_or_empty(list, "water_ice_m");
    if (m.temperature_water_profile_C.nodes > 0 && m.temperature_water_profile_C.hours != m.solar_global_W_m2.size())
    {
        fail("temperature_water_profile_C needs one row per hour of the microclimate");
        return {};
    }
    if ((!m.water_depth_cm.empty() || !m.water_ice_m.empty()) && m.temperature_water_profile_C.nodes == 0)
    {
        fail("water_depth_cm and water_ice_m need the water temperatures of the pond (temperature_water_profile_C)");
        return {};
    }
    for (const std::vector<f64> *hourly : {&m.water_depth_cm, &m.water_ice_m})
    {
        if (!hourly->empty() && hourly->size() != m.solar_global_W_m2.size())
        {
            fail("water_depth_cm and water_ice_m need one value per hour of the microclimate");
            return {};
        }
    }
    // the food density per hour of each kind of place (optional)
    m.deb_X_surface = numbers_or_empty(list, "deb_X_surface");
    m.deb_X_retreat = numbers_or_empty(list, "deb_X_retreat");
    m.deb_X_water = numbers_or_empty(list, "deb_X_water");
    for (const std::vector<f64> *food : {&m.deb_X_surface, &m.deb_X_retreat, &m.deb_X_water})
    {
        if (!food->empty() && food->size() != m.solar_global_W_m2.size())
        {
            fail("an hourly food density needs one value per hour of the microclimate");
            return {};
        }
    }
    // drinking (optional): the rain of the hour, the dew fall and the water to drink given
    m.rainfall_mm = numbers_or_empty(list, "rainfall_mm");
    m.dew_mm_h = numbers_or_empty(list, "dew_mm_h");
    m.drinking_water_available = numbers_or_empty(list, "drinking_water_available");
    for (const std::vector<f64> *hourly : {&m.rainfall_mm, &m.dew_mm_h, &m.drinking_water_available})
    {
        if (!hourly->empty() && hourly->size() != m.solar_global_W_m2.size())
        {
            fail("the rain, the dew and the water to drink need one value per hour of the microclimate");
            return {};
        }
    }
    m.day_of_year = numbers_or_empty(list, "day_of_year");
    if (!m.day_of_year.empty() && m.day_of_year.size() != m.solar_global_W_m2.size())
    {
        fail("the day of the year needs one value per hour of the microclimate");
        return {};
    }
    for (const char *side : {"open", "shaded"})
    {
        const std::string prefix = std::string(side) + "_";
        SurfaceWeather &weather = prefix == "open_" ? m.open : m.shaded;
        SoilProfile &soil = prefix == "open_" ? m.open_soil : m.shaded_soil;
        weather.temperature_air_C = numbers_or_empty(list, (prefix + "temperature_air_C").c_str());
        weather.humidity_air_percent = numbers_or_empty(list, (prefix + "humidity_air_percent").c_str());
        weather.wind_speed_m_s = numbers_or_empty(list, (prefix + "wind_speed_m_s").c_str());
        weather.temperature_sky_C = numbers_or_empty(list, (prefix + "temperature_sky_C").c_str());
        soil.temperature_C = nodes_or_empty(list, (prefix + "soil_temperature_C").c_str());
        soil.air_humidity_percent = nodes_or_empty(list, (prefix + "soil_air_humidity_percent").c_str());
        soil.water_potential_J_kg = nodes_or_empty(list, (prefix + "soil_water_potential_J_kg").c_str());
        soil.thermal_conductivity_W_m_K = nodes_or_empty(list, (prefix + "soil_thermal_conductivity_W_m_K").c_str());
    }
    return m;
}

// The parameters of R (a named character vector, every value as text).
static Parameters parameters_from(const Rcpp::CharacterVector *parameters)
{
    Parameters p = default_parameters();
    Rcpp::CharacterVector names = parameters->names();
    for (R_xlen_t i = 0; i < parameters->size(); ++i)
    {
        set_parameter(&p, Rcpp::as<std::string>(names[i]).c_str(), Rcpp::as<std::string>((*parameters)[i]).c_str());
    }
    return p;
}

// A life cycle of R: list(stages = <the parameters (as text) of embryo, larva, juvenile and
// adult>, periods = <list of list(name, parameters, hours = <0/1 per hour>, stages =
// <names>)>).
static LifeCycle life_cycle_from(const Rcpp::List *list)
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
        cycle.stages[i] = parameters_from(&stage);
    }
    const Rcpp::List periods = (*list)["periods"];
    for (R_xlen_t i = 0; i < periods.size(); ++i)
    {
        const Rcpp::List item = periods[i];
        Period period = {};
        period.name = Rcpp::as<std::string>(item["name"]);
        const Rcpp::CharacterVector parameters(item["parameters"]);
        period.parameters = parameters_from(&parameters);
        for (f64 hour : Rcpp::as<std::vector<f64>>(item["hours"]))
            period.hours.push_back(hour != 0.0);
        for (const std::string &stage : Rcpp::as<std::vector<std::string>>(item["stages"]))
        {
            period.stages.push_back(parse_stage(stage.c_str()));
        }
        cycle.periods.push_back(period);
    }
    return cycle;
}

// The numeric (and logical) columns of an R list or data frame; dates and text are ignored.
static std::map<std::string, std::vector<f64>> columns_from(const Rcpp::List *columns)
{
    Rcpp::CharacterVector column_names = columns->names();
    std::map<std::string, std::vector<f64>> data;
    for (R_xlen_t i = 0; i < columns->size(); ++i)
    {
        SEXP column = (*columns)[i];
        if (!Rf_isNumeric(column) && !Rf_isLogical(column))
            continue;
        data[Rcpp::as<std::string>(column_names[i])] = Rcpp::as<std::vector<f64>>(column);
    }
    return data;
}

// raises the error of the model in R (Rcpp::stop throws, and the export's catch turns it into
// an R error); the error is cleared first, as R may not come back to this call
[[noreturn]] static void stop_with_error()
{
    char message[sizeof(global_error.message)];
    take_error(message, sizeof(message));
    Rcpp::stop(message);
}

// list(output = <list of columns>, info = <named character vector>)
static Rcpp::List result_to_list(const SimulationResult *result)
{
    const u64 columns = result->columns.size(), rows = result_rows(result);
    Rcpp::List output(columns);
    for (u64 j = 0; j < columns; ++j)
    {
        Rcpp::NumericVector values(rows);
        for (u64 i = 0; i < rows; ++i)
            values[i] = result->values[i * columns + j];
        output[j] = values;
    }
    output.names() = Rcpp::wrap(result->columns);
    Rcpp::CharacterVector info(result->info.size());
    Rcpp::CharacterVector info_names(result->info.size());
    for (u64 i = 0; i < result->info.size(); ++i)
    {
        info[i] = result->info[i].value;
        info_names[i] = result->info[i].name;
    }
    info.names() = info_names;
    return Rcpp::List::create(Rcpp::Named("output") = output, Rcpp::Named("info") = info);
}

// A run: the environment is a list of numeric columns, or `microclimate` is a list
// prepared by R/ectophys.R (runs from a microclimate, with behaviour). Returns
// list(output = <list of columns>, info = <named character vector>).
// [[Rcpp::export]]
Rcpp::List model_run_cpp(Rcpp::CharacterVector parameters, Rcpp::Nullable<Rcpp::List> environment,
                         Rcpp::Nullable<Rcpp::List> microclimate, Rcpp::Nullable<Rcpp::List> life_cycle)
{
    try
    {
        clear_error(); // an error left by an earlier call that R interrupted is not this call's
        const Parameters p = parameters_from(&parameters);
        LifeCycle cycle = {};
        if (life_cycle.isNull())
        {
            cycle = single_animal(&p);
        }
        else
        {
            const Rcpp::List list(life_cycle.get());
            cycle = life_cycle_from(&list);
        }
        if (!microclimate.isNull())
        {
            const Rcpp::List list(microclimate.get());
            const Microclimate climate = microclimate_from_list(&list);
            if (failed())
                stop_with_error(); // caught below, as every error
            const SimulationResult result = run_simulation(&cycle, &climate);
            if (failed())
                stop_with_error(); // caught below, as every error
            return result_to_list(&result);
        }
        if (environment.isNull())
            Rcpp::stop("a run needs an environment or a microclimate"); // the prefix is added below
        // time is needed by a transient run and mode given; the weather is optional in mode given
        const Rcpp::List list(environment.get());
        const std::map<std::string, std::vector<f64>> columns = columns_from(&list);
        const EnvironmentTable table = environment_table(
            &columns, p.mode == run_mode_names[RunMode_transient] || p.mode == run_mode_names[RunMode_given],
            p.mode != run_mode_names[RunMode_given]);
        if (failed())
            stop_with_error(); // caught below, as every error
        const SimulationResult result = run_simulation(&cycle, &table);
        if (failed())
            stop_with_error(); // caught below, as every error
        return result_to_list(&result);
    }
    catch (const std::exception &error)
    {
        Rcpp::stop(std::string("ectophys: ") + error.what());
    }
}

// The body geometry for each standard mass (g).
// [[Rcpp::export]]
Rcpp::List body_geometry_cpp(Rcpp::CharacterVector parameters, Rcpp::NumericVector standard_masses_g)
{
    try
    {
        clear_error(); // an error left by an earlier call that R interrupted is not this call's
        const Parameters p = parameters_from(&parameters);
        const std::vector<f64> masses = Rcpp::as<std::vector<f64>>(standard_masses_g);
        const SimulationResult result = body_geometry(&p, &masses);
        if (failed())
            stop_with_error(); // caught below, as every error
        return result_to_list(&result);
    }
    catch (const std::exception &error)
    {
        Rcpp::stop(std::string("ectophys: ") + error.what());
    }
}

// T_c from the measured skin temperature of every row of the environment.
// [[Rcpp::export]]
Rcpp::List core_from_skin_cpp(Rcpp::CharacterVector parameters, Rcpp::List environment)
{
    try
    {
        clear_error(); // an error left by an earlier call that R interrupted is not this call's
        const std::map<std::string, std::vector<f64>> columns = columns_from(&environment);
        const EnvironmentTable table = environment_table(&columns, false, true);
        const Parameters p = parameters_from(&parameters);
        if (failed())
            stop_with_error(); // caught below, as every error
        const SimulationResult result = core_from_skin(&p, &table);
        if (failed())
            stop_with_error(); // caught below, as every error
        return result_to_list(&result);
    }
    catch (const std::exception &error)
    {
        Rcpp::stop(std::string("ectophys: ") + error.what());
    }
}

// The environment table of a microhabitat ("surface", "water", "retreat_open_<d>cm" or
// "retreat_shade_<d>cm") built from a microclimate (a list prepared by
// R/ectophys.R from a microclimate model output). surface_node is the soil node of the
// substrate at the surface (0 = surface); in water, the animal is at water_depth_fraction
// of the pond, and the water's conductivity is that of water_properties. Returns list(columns = <named list>,
// soil_node = <0-based node of the substrate>).
// [[Rcpp::export]]
Rcpp::List microhabitat_environment_cpp(Rcpp::List microclimate, std::string microhabitat, f64 shade_percent,
                                        s32 surface_node, f64 water_depth_fraction, std::string water_properties)
{
    try
    {
        clear_error(); // an error left by an earlier call that R interrupted is not this call's
        const Microclimate climate = microclimate_from_list(&microclimate);
        const Microhabitat place = parse_microhabitat(microhabitat.c_str(), &climate, (u64)surface_node);
        Parameters p = default_parameters();
        p.water_properties = water_properties;
        const ModelOptions options = resolve_options(&p);
        if (failed())
            stop_with_error(); // caught below, as every error
        const PondWater water = {options.water_properties};
        const std::vector<NamedColumn> columns =
            microhabitat_environment(&climate, &place, shade_percent, water_depth_fraction, &water);
        if (failed())
            stop_with_error(); // caught below, as every error
        Rcpp::List output(columns.size());
        Rcpp::CharacterVector names(columns.size());
        for (u64 j = 0; j < columns.size(); ++j)
        {
            output[j] = Rcpp::wrap(columns[j].values);
            names[j] = columns[j].name;
        }
        output.names() = names;
        return Rcpp::List::create(Rcpp::Named("columns") = output, Rcpp::Named("soil_node") = (s32)place.node);
    }
    catch (const std::exception &error)
    {
        Rcpp::stop(std::string("ectophys: ") + error.what());
    }
}

// One decision of behaviour at one hour of a microclimate, for an animal with a given core
// temperature and body mass in a given place; returns list(steps = <the steps of the rules
// in words>, options = <columns: every option predicted, with its step>, chosen = <row of
// the chosen option, 1-based, or NA when it was not predicted>, place = <the place chosen,
// in words>).
// [[Rcpp::export]]
Rcpp::List explain_behaviour_cpp(Rcpp::CharacterVector parameters, Rcpp::List microclimate, s32 hour,
                                 f64 temperature_core_C, f64 body_mass_kg, std::string microhabitat, f64 shade_percent,
                                 f64 water_depth_fraction, f64 time_since_contact_s)
{
    try
    {
        clear_error(); // an error left by an earlier call that R interrupted is not this call's
        const Parameters p = parameters_from(&parameters);
        const Microclimate climate = microclimate_from_list(&microclimate);
        if (failed())
            stop_with_error(); // caught below, as every error
        const ModelOptions model_options = resolve_options(&p);
        const PondWater water = {model_options.water_properties};
        const PlaceConditions places = make_place_conditions(&climate, &water);
        PlaceRows rows = {};
        const Animal animal = make_animal(&p, p.standard_mass_g);
        if (failed())
            stop_with_error(); // caught below, as every error
        const BodyInputs inputs = default_body_inputs();
        const BehaviourRules rules = make_behaviour_rules(&p, &animal, &places);
        if (failed())
            stop_with_error(); // caught below, as every error
        Place current = {};
        current.microhabitat = parse_microhabitat(microhabitat.c_str(), &climate, 0);
        if (failed())
            stop_with_error(); // caught below, as every error
        current.shade_percent = shade_percent;
        current.water_depth_fraction = water_depth_fraction;
        current.posture = animal.default_posture;
        BehaviourExplanation explanation = {};
        BehaviourMemory memory = {};
        memory.explanation = &explanation;
        const std::vector<f64> &times = places.times;
        if (hour < 0 || hour + 1 >= (s32)times.size())
            Rcpp::stop("hour outside the microclimate");
        const Place chosen =
            choose_place(&rules, &memory, &animal, &inputs, &places, &rows, hour, times[hour], times[hour + 1],
                         temperature_core_C, body_mass_kg, &current, time_since_contact_s, nullptr);
        if (failed())
            stop_with_error(); // caught below, as every error
        const u64 n = explanation.options.size();
        Rcpp::CharacterVector place_name(n), step(n);
        Rcpp::CharacterVector state_name(n);
        Rcpp::NumericVector shade(n), depth(n), orientation(n), temperature(n), steady(n), hydration(n), thermal(n),
            hydric(n);
        s32 chosen_row = NA_INTEGER;
        for (u64 i = 0; i < n; ++i)
        {
            const BehaviourOption &o = explanation.options[i].option;
            step[i] = explanation.options[i].step;
            const bool retreat = o.place.microhabitat.kind == MicrohabitatKind_retreat;
            const bool in_water = o.place.microhabitat.kind == MicrohabitatKind_water;
            char label[64];
            if (retreat)
            {
                snprintf(label, sizeof(label), "retreat_%s%gcm",
                         o.place.microhabitat.shaded_ground ? "shade_" : "open_",
                         climate.depths_cm[o.place.microhabitat.node]);
            }
            else
            {
                snprintf(label, sizeof(label), "%s", in_water ? "water" : "surface");
            }
            place_name[i] = label;
            shade[i] = retreat || in_water ? NA_REAL : o.place.shade_percent;
            depth[i] = in_water ? o.place.water_depth_fraction : NA_REAL;
            const Orientation s = o.place.posture.orientation;
            orientation[i] = s == Orientation_normal_to_sun ? 1 : s == Orientation_parallel_to_sun ? 2 : 0;
            assert(o.place.posture.body_state < animal.options.body_states.size());
            state_name[i] = animal.options.body_states[o.place.posture.body_state].name;
            temperature[i] = o.temperature_predicted_C;
            steady[i] = o.temperature_steady_C;
            hydration[i] = o.hydration_predicted;
            thermal[i] = o.temperature_shortfall_C;
            hydric[i] = o.hydration_shortfall;
            // the last prediction of the chosen place (a place can be predicted twice)
            if (same_place(&o.place, &chosen))
                chosen_row = (s32)i + 1;
        }
        Rcpp::List options = Rcpp::List::create(
            Rcpp::Named("step") = step, Rcpp::Named("microhabitat") = place_name, Rcpp::Named("shade_percent") = shade,
            Rcpp::Named("water_depth_fraction") = depth, Rcpp::Named("orientation") = orientation,
            Rcpp::Named("body_state") = state_name, Rcpp::Named("temperature_predicted_C") = temperature,
            Rcpp::Named("temperature_steady_C") = steady, Rcpp::Named("hydration_predicted") = hydration,
            Rcpp::Named("temperature_shortfall_C") = thermal, Rcpp::Named("hydration_shortfall") = hydric);
        Rcpp::CharacterVector steps(explanation.steps.begin(), explanation.steps.end());
        return Rcpp::List::create(Rcpp::Named("steps") = steps, Rcpp::Named("options") = options,
                                  Rcpp::Named("chosen") = chosen_row,
                                  Rcpp::Named("place") = describe_place(&chosen, &climate, &animal.options));
    }
    catch (const std::exception &error)
    {
        Rcpp::stop(std::string("ectophys: ") + error.what());
    }
}

// Every parameter with its kind (parameters, settings or environment), group, default and
// description.
// [[Rcpp::export]]
Rcpp::DataFrame model_parameter_table_cpp()
{
    const Parameters defaults = default_parameters();
    const std::vector<std::string> lines = split_text(parameter_table(&defaults).c_str(), '\n');
    std::vector<std::string> name, kind, type, group, value, description;
    for (u64 l = 1; l < lines.size(); ++l) // after the header
    {
        // six fields between tabs, the description last (it has no tab)
        const std::vector<std::string> field = split_text(lines[l].c_str(), '\t');
        assert(field.size() == 6);
        name.push_back(field[0]);
        kind.push_back(field[1]);
        type.push_back(field[2]);
        group.push_back(field[3]);
        value.push_back(field[4]);
        description.push_back(field[5]);
    }
    return Rcpp::DataFrame::create(Rcpp::Named("name") = name, Rcpp::Named("kind") = kind, Rcpp::Named("type") = type,
                                   Rcpp::Named("group") = group, Rcpp::Named("default") = value,
                                   Rcpp::Named("description") = description, Rcpp::Named("stringsAsFactors") = false);
}
