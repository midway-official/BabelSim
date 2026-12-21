#pragma once
#include "case_output.h"
#include "babelsim/result.h"

namespace babelsim::io {
struct CaseReport {
    bool run_override=false;
    int faces = 0;
    std::vector<FieldOutputInfo> fields;
    std::vector<std::string> output;
    std::map<std::string,std::string> resolved;
    std::map<std::string,std::string> boundaries;
    std::map<std::string, std::pair<ModuleDescription, ModuleParameters>> modules;
    std::map<std::string, std::pair<std::string, EquationControl>> equations;
};
void writeCaseReport(const Case&, const CaseReport&, const OutputPaths&, bool detailed);
} // namespace babelsim::io
