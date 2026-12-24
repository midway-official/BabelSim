#include "catalog.h"

#include <fstream>
#include <stdexcept>

namespace babelsim::io {

void writeCaseTemplate(const std::string& name, const std::filesystem::path& directory) {
    const TemplateFile* file = templates;
    while (file->solver && name != file->solver) ++file;
    if (!file->solver)
        throw std::invalid_argument("no example case bundled for solver " + name);
    if (directory.empty() || std::filesystem::is_symlink(directory) ||
        !std::filesystem::create_directories(directory))
        throw std::invalid_argument("case template output must be a new directory: " +
                                    directory.string());
    try {
        for (; file->solver && name == file->solver; ++file) {
            const auto path = directory / file->path;
            std::filesystem::create_directories(path.parent_path());
            std::ofstream stream(path);
            stream << file->content;
            stream.close();
            if (!stream) throw std::runtime_error("cannot write " + path.string());
        }
    } catch (...) {
        std::filesystem::remove_all(directory);
        throw;
    }
}

} // namespace babelsim::io
