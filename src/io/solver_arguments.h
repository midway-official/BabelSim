#pragma once

#include <filesystem>
#include <string>

namespace babelsim::io {
struct SolverArguments {
    std::filesystem::path case_directory;
    std::string run_name;
    std::filesystem::path performance_directory;
    std::string describe;
    std::string case_template;
    std::string format = "markdown";
    std::filesystem::path output_directory;
    bool list = false;
    bool check = false;
    bool show_config = false;
};

SolverArguments parseSolverArguments(int argc, char* argv[]);
} // namespace babelsim::io
