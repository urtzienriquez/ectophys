// ectophys: the water and energy model of Tracy (1976) for a terrestrial
// amphibian, with formulations taken from NicheMapR (Kearney and Porter 2020) where Tracy
// gives none. Other body shapes (lizard, cylinder, ellipsoid, custom allometry), other
// formulations of convection, internal conduction and water relations can be selected
// through the parameters,
// so the same program simulates frogs, newts and lizards.
//
// Usage:
//   ectophys PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [key=value ...]
//
// PARAMETER_FILE is a "key = value" file ("-" = built-in Rana pipiens defaults);
// key=value arguments override it. The mode parameter selects the calculation:
//   transient          integrate T_c and body water through the environment time series
//   steady_state       steady-state T_c, T_s and fluxes for every environment row
//   core_from_skin     T_c from Eq. 7 given temperature_skin_C in every row
//   geometry           areas and conductances (one row per environment row)
// A second file OUTPUT_CSV.info records the parameters used and how the run ended.

#include <charconv>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "../core/simulation.h"
#include "../io/environment.h"
#include "../io/parameters.h"
#include "../physics/constants.h"

using namespace ectophys;

namespace {

const double missing = std::numeric_limits<double>::quiet_NaN();

class CsvWriter {
 public:
  explicit CsvWriter(const std::string& path) : file_(path) {
    if (!file_) throw std::runtime_error("cannot write output file: " + path);
  }
  void header(const std::vector<std::string>& names) {
    for (size_t i = 0; i < names.size(); ++i) file_ << (i ? "," : "") << names[i];
    file_ << "\n";
  }
  // 10 significant digits (as std::setprecision(10)), formatted with std::to_chars
  void row(const std::vector<double>& values) {
    line_.clear();
    char number[32];
    for (size_t i = 0; i < values.size(); ++i) {
      if (i) line_ += ',';
      if (std::isnan(values[i])) {
        line_ += "NA";
      } else {
        const auto end = std::to_chars(number, number + sizeof number, values[i],
                                       std::chars_format::general, 10).ptr;
        line_.append(number, end);
      }
    }
    line_ += '\n';
    file_ << line_;
  }

 private:
  std::ofstream file_;
  std::string line_;
};

void write_info(const std::string& path, const Parameters& p,
                const std::vector<std::pair<std::string, std::string>>& info) {
  std::ofstream file(path + ".info");
  for (const auto& item : info) file << item.first << " = " << item.second << "\n";
  file << "# parameters used\n" << describe_parameters(p);
}

void write_result(const std::string& path, const Parameters& p, const SimulationResult& result) {
  CsvWriter csv(path);
  csv.header(result.columns);
  for (const std::vector<double>& row : result.rows) csv.row(row);
  write_info(path, p, result.info);
  if (result.stopped_early) {
    std::cerr << "stopped at t = " << result.stop_time_s << " s: " << result.stop_reason << "\n";
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc == 2 && std::string(argv[1]) == "--defaults") {
    std::cout << parameter_table(Parameters());
    return 0;
  }
  if (argc < 4) {
    std::cerr << "usage: ectophys PARAMETER_FILE ENVIRONMENT_CSV OUTPUT_CSV [key=value ...]\n"
                 "       ectophys --defaults   (table of all parameters and defaults)\n"
                 "  PARAMETER_FILE '-' uses the built-in Rana pipiens defaults\n"
                 "  ENVIRONMENT_CSV '-' is allowed in geometry mode\n";
    return 2;
  }
  try {
    Parameters parameters;
    const std::string parameter_path = argv[1];
    const std::string environment_path = argv[2];
    const std::string output_path = argv[3];
    if (parameter_path != "-") read_parameter_file(parameter_path, parameters);
    for (int i = 4; i < argc; ++i) {
      const std::string argument = argv[i];
      const size_t equals = argument.find('=');
      if (equals == std::string::npos) throw std::invalid_argument("expected key=value: " + argument);
      set_parameter(parameters, argument.substr(0, equals), argument.substr(equals + 1));
    }

    const bool needs_time = parameters.mode == "transient";
    if (environment_path == "-") {
      if (parameters.mode != "geometry") throw std::invalid_argument("an environment file is needed");
      write_result(output_path, parameters, run_simulation(parameters, nullptr));
    } else {
      const EnvironmentTable environment(environment_path, needs_time);
      write_result(output_path, parameters, run_simulation(parameters, &environment));
    }
  } catch (const std::exception& error) {
    std::cerr << "ectophys: " << error.what() << "\n";
    return 1;
  }
  return 0;
}
