#pragma once

#include <filesystem>
#include <string>

namespace babelsim::io {
struct TemplateFile { const char* solver; const char* path; const char* content; };
extern const TemplateFile templates[];
void listModule(const std::string& name, bool solver);
void describeModule(const std::string& name, bool solver, const char* summary, bool json);
void writeCaseTemplate(const std::string& name, const std::filesystem::path& directory);
} // namespace babelsim::io
