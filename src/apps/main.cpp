// ectophys: the water and energy model of Tracy (1976) for a terrestrial
// amphibian, with formulations from NicheMapR's ectotherm model (Kearney and Porter 2020)
// and the sources it cites where Tracy gives none. Other body shapes (allometric with any species's coefficients,
// cylinder, ellipsoid) and other formulations of convection, internal conduction and water relations can be selected
// through the parameters, so the same program simulates frogs, newts and lizards.
//
// Usage:
//   ectophys PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [key=value ...]   a run
//   ectophys geometry PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [...]    body geometry
//   ectophys core_from_skin PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [...]
//
// PARAMETER_FILE is a "key = value" file ("-" = built-in Rana pipiens defaults);
// key=value arguments override it. In a run, the parameter mode says how the body
// temperature is found (transient, steady_state or given) and deb switches the energy
// budget on (core/simulation.h). geometry gives the body geometry for each standard_mass_g
// of the environment ('-': for the parameter); core_from_skin, T_c from the measured
// temperature_skin_C of every row. A second file OUTPUT_CSV.info records the parameters
// used and how the run ended.

#include <charconv>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "../core/profiler.h"
#include "../ectophys.cpp" // the whole model (a unity build)

using namespace ectophys;

namespace
{

// An output CSV file, and the line being written (reused, so that writing a row does not
// allocate).
struct CsvFile
{
    std::ofstream file;
    std::string line;
};

void open_csv(CsvFile *csv, const char *path_text)
{
    const std::string path = path_text;
    csv->file.open(path);
    if (!csv->file)
        throw std::runtime_error("cannot write output file: " + path);
}

void write_header(CsvFile *csv, const std::vector<std::string> *names)
{
    for (size_t i = 0; i < names->size(); ++i)
        csv->file << (i ? "," : "") << (*names)[i];
    csv->file << "\n";
}

// 10 significant digits (as std::setprecision(10)), formatted with std::to_chars
void write_row(CsvFile *csv, const std::vector<double> *values)
{
    std::string &line = csv->line;
    line.clear();
    char number[32];
    for (size_t i = 0; i < values->size(); ++i)
    {
        if (i)
            line += ',';
        if (std::isnan((*values)[i]))
        {
            line += "NA";
        }
        else
        {
            const auto end =
                std::to_chars(number, number + sizeof number, (*values)[i], std::chars_format::general, 10).ptr;
            line.append(number, end);
        }
    }
    line += '\n';
    csv->file << line;
}

void write_info(const char *path_text, const Parameters *p,
                const std::vector<std::pair<std::string, std::string>> *info)
{
    const std::string path = path_text;
    std::ofstream file(path + ".info");
    for (const auto &item : *info)
        file << item.first << " = " << item.second << "\n";
    file << "# parameters used\n" << describe_parameters(p);
}

void write_result(const char *path_text, const Parameters *p, const SimulationResult *result)
{
    const std::string path = path_text;
    TimeBlock("write output");
    CsvFile csv = {};
    open_csv(&csv, path.c_str());
    write_header(&csv, &result->columns);
    for (const std::vector<double> &row : result->rows)
        write_row(&csv, &row);
    write_info(path.c_str(), p, &result->info);
    if (result->stopped_early)
    {
        std::cerr << "stopped at t = " << result->stop_time_s << " s: " << result->stop_reason << "\n";
    }
}

} // namespace

int main(int argc, char **argv)
{
    if (argc == 2 && std::string(argv[1]) == "--defaults")
    {
        const Parameters defaults{};
        std::cout << parameter_table(&defaults);
        return 0;
    }
    // a calculation other than a run, named before the files
    const std::string calculation = argc > 1 ? argv[1] : "";
    const bool other = calculation == "geometry" || calculation == "core_from_skin";
    const int first = other ? 2 : 1;
    if (argc < first + 3)
    {
        std::cerr << "usage: ectophys [geometry | core_from_skin] PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV\n"
                     "                [SETTINGS_FILE] [key=value ...]\n"
                     "       ectophys --defaults   (table of all parameters, settings and environment\n"
                     "                              conditions, with their kind and default)\n"
                     "  PARAMETER_FILE: the parameters of the animal (e.g. presets/newt.txt); '-' uses the\n"
                     "    built-in defaults, Tracy's Rana pipiens\n"
                     "  SETTINGS_FILE: the settings of the run (mode, processes, solver, ...)\n"
                     "  key=value: any parameter, setting or environment condition\n"
                     "  ENVIRONMENT_CSV '-' is allowed for geometry (the standard_mass_g of the parameters)\n";
        return 2;
    }
    try
    {
        Parameters parameters = {};
        const std::string parameter_path = argv[first];
        const std::string environment_path = argv[first + 1];
        const std::string output_path = argv[first + 2];
        if (parameter_path != "-")
            read_parameter_file(parameter_path.c_str(), &parameters, "parameters");
        for (int i = first + 3; i < argc; ++i)
        {
            const std::string argument = argv[i];
            const size_t equals = argument.find('=');
            if (equals == std::string::npos)
            {
                if (i != first + 3)
                    throw std::invalid_argument("expected key=value: " + argument);
                read_parameter_file(argument.c_str(), &parameters, "settings");
            }
            else
            {
                set_parameter(&parameters, argument.substr(0, equals).c_str(), argument.substr(equals + 1).c_str());
            }
        }

        if (calculation == "geometry")
        {
            std::vector<double> masses{parameters.standard_mass_g};
            if (environment_path != "-")
            {
                const EnvironmentTable table = read_environment_table(environment_path.c_str(), false, false);
                masses.clear();
                for (const Conditions &row : table.rows)
                {
                    const double mass = row.standard_mass_g;
                    masses.push_back(std::isnan(mass) ? parameters.standard_mass_g : mass);
                }
            }
            const SimulationResult result = body_geometry(&parameters, &masses);
            write_result(output_path.c_str(), &parameters, &result);
        }
        else if (environment_path == "-")
        {
            throw std::invalid_argument("an environment file is needed");
        }
        else if (calculation == "core_from_skin")
        {
            const EnvironmentTable table = read_environment_table(environment_path.c_str(), false);
            const SimulationResult result = core_from_skin(&parameters, &table);
            write_result(output_path.c_str(), &parameters, &result);
        }
        else
        {
            // time is needed by a transient run and mode given; the weather is optional in mode given
            const bool needs_time = parameters.mode == "transient" || parameters.mode == "given";
            const EnvironmentTable environment =
                read_environment_table(environment_path.c_str(), needs_time, parameters.mode != "given");
            const SimulationResult result = run_simulation(&parameters, &environment);
            write_result(output_path.c_str(), &parameters, &result);
        }
    }
    catch (const std::exception &error)
    {
        std::cerr << "ectophys: " << error.what() << "\n";
        return 1;
    }
    print_profile(); // only in bin/ectophys_profile (make PROFILER=1)
    return 0;
}

ProfilerEndOfCompilationUnit;
