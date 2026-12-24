#include "case_output.h"
#include "io/parallel_writer.h"

#include <iomanip>
#include <charconv>
#include <sstream>

namespace babelsim::io {

static void requireRelativePath(const std::filesystem::path& path) {
    if (path.empty() || path.is_absolute())
        throw std::invalid_argument("output path must be relative");
    for (const auto& part : path) {
        if (part == ".." || part == ".")
            throw std::invalid_argument("output path cannot contain . or ..");
    }
}

void requireName(const std::string& name) {
    requireRelativePath(name);
    if (std::filesystem::path(name).has_parent_path())
        throw std::invalid_argument("expected a single field/run name: " + name);
}

static void requireRunName(const std::string& name) {
    requireName(name);
    std::size_t consumed = 0;
    try {
        std::stod(name, &consumed);
    } catch (const std::exception&) {
    }
    if (consumed == name.size() || name == "all" || name == "latest")
        throw std::invalid_argument("run/final label must not be a time or reserved selection: " +
                                    name);
}

std::string timeName(double time) {
    char text[64];
    const auto result=std::to_chars(text,text+sizeof(text),time,std::chars_format::general);
    if (result.ec!=std::errc{}) throw std::runtime_error("cannot format result time");
    return std::string(text,result.ptr);
}

OutputPaths outputPaths(const CaseDefinition& definition, const OutputControl& output,
                        const std::string& run_name) {
    requireRelativePath(output.directory);
    requireRunName(output.run);
    const auto& run = run_name.empty() ? output.run : run_name;
    requireRunName(run);
    const auto directory = definition.root / output.directory / run;
    return {directory, directory};
}

void writeResult(const std::filesystem::path& directory, const Mesh& mesh,
                 const ParallelContext& parallel, double time, const OutputFields& fields) {
    // 不删除旧实验，也不把不同分区数量写进同一结果集。预检结果必须全局一致，
    // 否则某个进程抛异常、其他进程进入 writer 的 collective 会造成死锁。
    int incompatible = 0;
    if (parallel.rank == 0) {
        try {
            int ranks = 0;
            if (std::filesystem::exists(directory)) {
                for (const auto& entry : std::filesystem::directory_iterator(directory)) {
                    if (entry.is_directory() &&
                        entry.path().filename().string().rfind("rank-", 0) == 0)
                        ++ranks;
                }
            }
            if (ranks != 0 && ranks != parallel.size)
                incompatible = 1;
        } catch (const std::exception&) {
            incompatible = 1;
        }
    }
    if (parallel.maximum(incompatible))
        throw std::runtime_error(
            "existing result has incompatible partitions; use a new run label: " +
            directory.string());
    std::vector<FieldOutputInfo> info;
    const auto writeFields = [&](const auto& selected, const char* type) {
        for (const auto* field : selected) {
            writeOwnedFieldCsv(directory, *field, parallel);
            info.push_back({field->name(), type, field->location()});
        }
    };
    writeFields(fields.scalars, "scalar");
    writeFields(fields.vectors, "vector");
    writeFields(fields.tensors, "tensor");
    writeOwnedResultMetadata(directory, mesh, parallel, timeName(time), info);
}

} // namespace babelsim::io
