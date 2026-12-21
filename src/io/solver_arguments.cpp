#include "solver_arguments.h"

#include <set>
#include <stdexcept>

namespace babelsim::io {
SolverArguments parseSolverArguments(int argc, char* argv[]) {
    SolverArguments result;
    std::set<std::string> used;
    const std::string usage =
        "usage: babelsim-solve -case <directory> [-time <name>] [-performance <directory>]; "
        "or -describe <module> [-format markdown|json]; "
        "or -template <solver> -output <new-directory>; or -list";
    for (int index = 1; index < argc;) {
        const std::string option = argv[index++];
        if (!used.insert(option).second)
            throw std::invalid_argument("duplicate argument " + option);
        if (option == "-list") {
            result.list = true;
            continue;
        }
        if ((option != "-case" && option != "-time" && option != "-performance" &&
             option != "-describe" && option != "-template" && option != "-format" &&
             option != "-output") ||
            index == argc)
            throw std::invalid_argument(usage);
        if (option == "-case")
            result.case_directory = argv[index];
        else if (option == "-time")
            result.time_name = argv[index];
        else if (option == "-performance")
            result.performance_directory = argv[index];
        else if (option == "-describe")
            result.describe = argv[index];
        else if (option == "-template")
            result.case_template = argv[index];
        else if (option == "-format")
            result.format = argv[index];
        else
            result.output_directory = argv[index];
        ++index;
    }
    const int commands = !result.describe.empty() + !result.case_template.empty() + result.list;
    if (commands > 1 || (commands && (!result.case_directory.empty() || !result.time_name.empty() ||
                                      !result.performance_directory.empty())))
        throw std::invalid_argument(usage);
    if (result.case_template.empty() != result.output_directory.empty())
        throw std::invalid_argument(usage);
    if (used.count("-format") && result.describe.empty())
        throw std::invalid_argument(usage);
    if (result.format != "markdown" && result.format != "json")
        throw std::invalid_argument(usage);
    if (!commands && result.case_directory.empty()) {
        throw std::invalid_argument("babelsim-solve needs -case <case-directory>");
    }
    return result;
}

} // namespace babelsim::io
