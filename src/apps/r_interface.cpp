// R interface: the model compiled into R with Rcpp::sourceCpp (see R/ectophys.R).
// Results are returned to R in memory; no files are written. This file is not part of
// the command-line program (the Makefile leaves it out).
//

// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>

#include <map>
#include <sstream>
#include <string>
#include <vector>

// the whole model, as one translation unit (src/ectophys.cpp). Included with <...> so
// that sourceCpp, which compiles the .cpp files it finds through "..." includes, does not
// compile every module a second time.
#include <../ectophys.cpp>

namespace
{

std::vector<double> numbers_or_empty(const Rcpp::List *list, const char *name)
{
    if (!list->containsElementNamed(name) || Rf_isNull((*list)[name]))
        return {};
    return Rcpp::as<std::vector<double>>((*list)[name]);
}

// a matrix with one row per hour and one column per soil node, as [node][hour]
std::vector<std::vector<double>> nodes_or_empty(const Rcpp::List *list, const char *name)
{
    if (!list->containsElementNamed(name) || Rf_isNull((*list)[name]))
        return {};
    const Rcpp::NumericMatrix matrix = (*list)[name];
    std::vector<std::vector<double>> nodes(matrix.ncol());
    for (int j = 0; j < matrix.ncol(); ++j)
    {
        nodes[j].resize(matrix.nrow());
        for (int i = 0; i < matrix.nrow(); ++i)
            nodes[j][i] = matrix(i, j);
    }
    return nodes;
}

ectophys::Microclimate microclimate_from_list(const Rcpp::List *list)
{
    ectophys::Microclimate m;
    m.shade_min_percent = numbers_or_empty(list, "shade_min_percent");
    m.shade_max_percent = numbers_or_empty(list, "shade_max_percent");
    m.solar_global_W_m2 = numbers_or_empty(list, "solar_global_W_m2");
    m.zenith_deg = numbers_or_empty(list, "zenith_deg");
    m.elevation_m = Rcpp::as<double>((*list)["elevation_m"]);
    m.ground_reflectivity = Rcpp::as<double>((*list)["ground_reflectivity"]);
    m.diffuse_fraction = Rcpp::as<double>((*list)["diffuse_fraction"]);
    m.depths_cm = numbers_or_empty(list, "depths_cm");
    // the pond: the water temperature at the surface and at the bottom, or one temperature
    // for both (temperature_water_C), and the depth (optional)
    m.temperature_water_surface_C = numbers_or_empty(list, "temperature_water_surface_C");
    m.temperature_water_bottom_C = numbers_or_empty(list, "temperature_water_bottom_C");
    const std::vector<double> uniform = numbers_or_empty(list, "temperature_water_C");
    if (!uniform.empty())
    {
        if (!m.temperature_water_surface_C.empty() || !m.temperature_water_bottom_C.empty())
        {
            throw std::invalid_argument("give the water temperature as temperature_water_C or as "
                                        "temperature_water_surface_C and temperature_water_bottom_C, not both");
        }
        m.temperature_water_surface_C = uniform;
        m.temperature_water_bottom_C = uniform;
    }
    if (m.temperature_water_surface_C.empty() != m.temperature_water_bottom_C.empty())
    {
        throw std::invalid_argument("the pond needs both temperature_water_surface_C and temperature_water_bottom_C");
    }
    m.water_depth_cm = numbers_or_empty(list, "water_depth_cm");
    // the water temperature at evenly spaced depth fractions (an hour x point matrix)
    m.temperature_water_profile_C = nodes_or_empty(list, "temperature_water_profile_C");
    for (const std::vector<double> &point : m.temperature_water_profile_C)
    {
        if (point.size() != m.solar_global_W_m2.size())
        {
            throw std::invalid_argument("temperature_water_profile_C needs one row per hour of the microclimate");
        }
    }
    if (!m.temperature_water_profile_C.empty() && m.temperature_water_surface_C.empty())
    {
        throw std::invalid_argument(
            "a water temperature profile needs the pond (temperature_water_surface_C and _bottom_C)");
    }
    // the food density per hour of each kind of place (optional)
    m.deb_X_surface = numbers_or_empty(list, "deb_X_surface");
    m.deb_X_retreat = numbers_or_empty(list, "deb_X_retreat");
    m.deb_X_water = numbers_or_empty(list, "deb_X_water");
    for (const std::vector<double> *food : {&m.deb_X_surface, &m.deb_X_retreat, &m.deb_X_water})
    {
        if (!food->empty() && food->size() != m.solar_global_W_m2.size())
        {
            throw std::invalid_argument("an hourly food density needs one value per hour of the microclimate");
        }
    }
    // drinking (optional): the rain of the hour, the dew fall and the water to drink given
    m.rainfall_mm = numbers_or_empty(list, "rainfall_mm");
    m.dew_mm_h = numbers_or_empty(list, "dew_mm_h");
    m.drinking_water_available = numbers_or_empty(list, "drinking_water_available");
    for (const std::vector<double> *hourly : {&m.rainfall_mm, &m.dew_mm_h, &m.drinking_water_available})
    {
        if (!hourly->empty() && hourly->size() != m.solar_global_W_m2.size())
        {
            throw std::invalid_argument(
                "the rain, the dew and the water to drink need one value per hour of the microclimate");
        }
    }
    m.day_of_year = numbers_or_empty(list, "day_of_year");
    if (!m.day_of_year.empty() && m.day_of_year.size() != m.solar_global_W_m2.size())
    {
        throw std::invalid_argument("the day of the year needs one value per hour of the microclimate");
    }
    for (const char *side : {"open", "shaded"})
    {
        const std::string prefix = std::string(side) + "_";
        ectophys::SurfaceWeather &weather = prefix == "open_" ? m.open : m.shaded;
        ectophys::SoilProfile &soil = prefix == "open_" ? m.open_soil : m.shaded_soil;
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
ectophys::Parameters parameters_from(const Rcpp::CharacterVector *parameters)
{
    ectophys::Parameters p;
    Rcpp::CharacterVector names = parameters->names();
    for (R_xlen_t i = 0; i < parameters->size(); ++i)
    {
        ectophys::set_parameter(&p, Rcpp::as<std::string>(names[i]).c_str(),
                                Rcpp::as<std::string>((*parameters)[i]).c_str());
    }
    return p;
}

// A life cycle of R: list(stages = <the parameters (as text) of embryo, larva, juvenile and
// adult>, periods = <list of list(name, parameters, hours = <0/1 per hour>, stages =
// <names>)>).
ectophys::LifeCycle life_cycle_from(const Rcpp::List *list)
{
    ectophys::LifeCycle cycle;
    const Rcpp::List stages = (*list)["stages"];
    if (stages.size() != static_cast<R_xlen_t>(ectophys::stage_count))
    {
        throw std::invalid_argument("a life cycle has the parameters of the four stages");
    }
    for (size_t i = 0; i < ectophys::stage_count; ++i)
    {
        const Rcpp::CharacterVector stage(stages[i]);
        cycle.stages[i] = parameters_from(&stage);
    }
    const Rcpp::List periods = (*list)["periods"];
    for (R_xlen_t i = 0; i < periods.size(); ++i)
    {
        const Rcpp::List item = periods[i];
        ectophys::Period period;
        period.name = Rcpp::as<std::string>(item["name"]);
        const Rcpp::CharacterVector parameters(item["parameters"]);
        period.parameters = parameters_from(&parameters);
        for (double hour : Rcpp::as<std::vector<double>>(item["hours"]))
            period.hours.push_back(hour != 0.0);
        for (const std::string &stage : Rcpp::as<std::vector<std::string>>(item["stages"]))
        {
            period.stages.push_back(ectophys::parse_stage(stage.c_str()));
        }
        cycle.periods.push_back(period);
    }
    return cycle;
}

// The numeric (and logical) columns of an R list or data frame; dates and text are ignored.
std::map<std::string, std::vector<double>> columns_from(const Rcpp::List *columns)
{
    Rcpp::CharacterVector column_names = columns->names();
    std::map<std::string, std::vector<double>> data;
    for (R_xlen_t i = 0; i < columns->size(); ++i)
    {
        SEXP column = (*columns)[i];
        if (!Rf_isNumeric(column) && !Rf_isLogical(column))
            continue;
        data[Rcpp::as<std::string>(column_names[i])] = Rcpp::as<std::vector<double>>(column);
    }
    return data;
}

// list(output = <list of columns>, info = <named character vector>)
Rcpp::List result_to_list(const ectophys::SimulationResult *result)
{
    Rcpp::List output(result->columns.size());
    for (size_t j = 0; j < result->columns.size(); ++j)
    {
        Rcpp::NumericVector values(result->rows.size());
        for (size_t i = 0; i < result->rows.size(); ++i)
            values[i] = result->rows[i][j];
        output[j] = values;
    }
    output.names() = Rcpp::wrap(result->columns);
    Rcpp::CharacterVector info(result->info.size());
    Rcpp::CharacterVector info_names(result->info.size());
    for (size_t i = 0; i < result->info.size(); ++i)
    {
        info[i] = result->info[i].second;
        info_names[i] = result->info[i].first;
    }
    info.names() = info_names;
    return Rcpp::List::create(Rcpp::Named("output") = output, Rcpp::Named("info") = info);
}

} // namespace

// A run: the environment is a list of numeric columns, or `microclimate` is a list
// prepared by R/ectophys.R (runs from a microclimate, with behaviour). Returns
// list(output = <list of columns>, info = <named character vector>).
// [[Rcpp::export]]
Rcpp::List model_run_cpp(Rcpp::CharacterVector parameters, Rcpp::Nullable<Rcpp::List> environment,
                         Rcpp::Nullable<Rcpp::List> microclimate = R_NilValue,
                         Rcpp::Nullable<Rcpp::List> life_cycle = R_NilValue)
{
    try
    {
        const ectophys::Parameters p = parameters_from(&parameters);
        ectophys::LifeCycle cycle;
        if (life_cycle.isNull())
        {
            cycle = ectophys::single_animal(&p);
        }
        else
        {
            const Rcpp::List list(life_cycle.get());
            cycle = life_cycle_from(&list);
        }
        if (!microclimate.isNull())
        {
            const Rcpp::List list(microclimate.get());
            const ectophys::Microclimate climate = microclimate_from_list(&list);
            const ectophys::SimulationResult result = ectophys::run_simulation(&cycle, &climate);
            return result_to_list(&result);
        }
        if (environment.isNull())
            Rcpp::stop("ectophys: a run needs an environment or a microclimate");
        // time is needed by a transient run and mode given; the weather is optional in mode given
        const Rcpp::List list(environment.get());
        const auto columns = columns_from(&list);
        const ectophys::EnvironmentTable table =
            ectophys::environment_table(&columns, p.mode == "transient" || p.mode == "given", p.mode != "given");
        const ectophys::SimulationResult result = ectophys::run_simulation(&cycle, &table);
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
        const ectophys::Parameters p = parameters_from(&parameters);
        const std::vector<double> masses = Rcpp::as<std::vector<double>>(standard_masses_g);
        const ectophys::SimulationResult result = ectophys::body_geometry(&p, &masses);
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
        const auto columns = columns_from(&environment);
        const ectophys::EnvironmentTable table = ectophys::environment_table(&columns, false);
        const ectophys::Parameters p = parameters_from(&parameters);
        const ectophys::SimulationResult result = ectophys::core_from_skin(&p, &table);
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
// of the pond, whose profile is water_profile, and the water's conductivity that of
// water_properties. Returns list(columns = <named list>,
// soil_node = <0-based node of the substrate>).
// [[Rcpp::export]]
Rcpp::List microhabitat_environment_cpp(Rcpp::List microclimate, std::string microhabitat, double shade_percent,
                                        int surface_node, double water_depth_fraction, std::string water_profile,
                                        std::string water_properties)
{
    try
    {
        const ectophys::Microclimate climate = microclimate_from_list(&microclimate);
        const ectophys::Microhabitat place =
            ectophys::parse_microhabitat(microhabitat.c_str(), &climate, static_cast<size_t>(surface_node));
        ectophys::Parameters p;
        p.water_profile = water_profile;
        p.water_properties = water_properties;
        const ectophys::ModelOptions options = ectophys::resolve_options(&p);
        const ectophys::PondWater water{options.water_profile, options.water_properties};
        const auto columns =
            ectophys::microhabitat_environment(&climate, &place, shade_percent, water_depth_fraction, &water);
        Rcpp::List output(columns.size());
        Rcpp::CharacterVector names(columns.size());
        for (size_t j = 0; j < columns.size(); ++j)
        {
            output[j] = Rcpp::wrap(columns[j].second);
            names[j] = columns[j].first;
        }
        output.names() = names;
        return Rcpp::List::create(Rcpp::Named("columns") = output,
                                  Rcpp::Named("soil_node") = static_cast<int>(place.node));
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
Rcpp::List explain_behaviour_cpp(Rcpp::CharacterVector parameters, Rcpp::List microclimate, int hour,
                                 double temperature_core_C, double body_mass_kg, std::string microhabitat,
                                 double shade_percent, double water_depth_fraction, double time_since_contact_s)
{
    try
    {
        const ectophys::Parameters p = parameters_from(&parameters);
        const ectophys::Microclimate climate = microclimate_from_list(&microclimate);
        const ectophys::ModelOptions model_options = ectophys::resolve_options(&p);
        const ectophys::PondWater water{model_options.water_profile, model_options.water_properties};
        const ectophys::PlaceConditions places = ectophys::make_place_conditions(&climate, &water);
        ectophys::PlaceRows rows;
        const ectophys::Animal animal = ectophys::make_animal(&p, p.standard_mass_g);
        const ectophys::BodyInputs inputs; // no energy budget, not drinking
        const ectophys::BehaviourRules rules = ectophys::make_behaviour_rules(&p, &animal, &places);
        ectophys::Place current;
        current.microhabitat = ectophys::parse_microhabitat(microhabitat.c_str(), &climate);
        current.shade_percent = shade_percent;
        current.water_depth_fraction = water_depth_fraction;
        current.posture = animal.default_posture;
        ectophys::BehaviourExplanation explanation;
        ectophys::BehaviourMemory memory;
        memory.explanation = &explanation;
        const std::vector<double> &times = places.times;
        if (hour < 0 || hour + 1 >= static_cast<int>(times.size()))
            Rcpp::stop("hour outside the microclimate");
        const ectophys::Place chosen =
            ectophys::choose_place(&rules, &memory, &animal, &inputs, &places, &rows, hour, times[hour],
                                   times[hour + 1], temperature_core_C, body_mass_kg, &current, time_since_contact_s);
        const size_t n = explanation.options.size();
        Rcpp::CharacterVector place_name(n), step(n);
        Rcpp::CharacterVector state_name(n);
        Rcpp::NumericVector shade(n), depth(n), orientation(n), temperature(n), steady(n), hydration(n), thermal(n),
            hydric(n);
        int chosen_row = NA_INTEGER;
        for (size_t i = 0; i < n; ++i)
        {
            const ectophys::BehaviourOption &o = explanation.options[i].option;
            step[i] = explanation.options[i].step;
            const bool retreat = o.place.microhabitat.kind == ectophys::MicrohabitatKind::retreat;
            const bool in_water = o.place.microhabitat.kind == ectophys::MicrohabitatKind::water;
            std::ostringstream label;
            if (retreat)
            {
                label << "retreat_" << (o.place.microhabitat.shaded_ground ? "shade_" : "open_")
                      << climate.depths_cm[o.place.microhabitat.node] << "cm";
            }
            else
            {
                label << (in_water ? "water" : "surface");
            }
            place_name[i] = label.str();
            shade[i] = retreat || in_water ? NA_REAL : o.place.shade_percent;
            depth[i] = in_water ? o.place.water_depth_fraction : NA_REAL;
            const ectophys::Orientation s = o.place.posture.orientation;
            orientation[i] = s == ectophys::Orientation::normal_to_sun     ? 1
                             : s == ectophys::Orientation::parallel_to_sun ? 2
                                                                           : 0;
            state_name[i] = animal.options.body_states.at(o.place.posture.body_state).name;
            temperature[i] = o.temperature_predicted_C;
            steady[i] = o.temperature_steady_C;
            hydration[i] = o.hydration_predicted;
            thermal[i] = o.temperature_shortfall_C;
            hydric[i] = o.hydration_shortfall;
            // the last prediction of the chosen place (a place can be predicted twice)
            if (ectophys::same_place(&o.place, &chosen))
                chosen_row = static_cast<int>(i) + 1;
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
                                  Rcpp::Named("place") = ectophys::describe_place(&chosen, &climate, &animal.options));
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
    const ectophys::Parameters defaults{};
    std::istringstream table(ectophys::parameter_table(&defaults));
    std::string line;
    std::getline(table, line); // header
    std::vector<std::string> name, kind, type, group, value, description;
    while (std::getline(table, line))
    {
        std::istringstream fields(line);
        std::string field[6];
        for (int i = 0; i < 5; ++i)
            std::getline(fields, field[i], '\t');
        std::getline(fields, field[5]);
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
