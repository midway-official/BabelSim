#include "babelsim/result_reader.h"

#include "babelsim/config.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace babelsim {
namespace {

struct Metadata {
    int version = 0;
    std::string time_name;
    int ranks = 0;
    Index global_cell_count = 0,global_face_count=0;
    std::vector<FieldOutputInfo> fields;
};

[[noreturn]] void invalid(const std::filesystem::path& path, const std::string& message) {
    throw std::runtime_error("invalid BabelSim result " + path.string() + ": " + message);
}

int components(const std::string& type, const std::filesystem::path& path) {
    if (type == "scalar")
        return 1;
    if (type == "vector")
        return 3;
    if (type == "tensor")
        return 9;
    invalid(path, "unknown field type " + type);
}

FieldLocation location(const std::string& name, const std::filesystem::path& path) {
    if (name == "cell")
        return FieldLocation::Cell;
    if (name == "face")
        return FieldLocation::Face;
    if (name == "vertex")
        return FieldLocation::Vertex;
    invalid(path, "unknown field location " + name);
}

int integer(const std::string& value, const std::filesystem::path& path) {
    try {
        std::size_t consumed = 0;
        const int result = std::stoi(value, &consumed);
        if (consumed == value.size())
            return result;
    } catch (const std::exception&) {
    }
    invalid(path, "expected integer " + value);
}

Metadata readMetadata(const std::filesystem::path& path) {
    Metadata result;
    bool format = false;
    bool time = false;
    bool ranks = false;
    bool global_cell_count = false;
    for (const ConfigLine& line : readConfigLines(path)) {
        const std::string& key = line.tokens.front();
        if (key == "format" && line.tokens.size() == 3 && !format &&
            line.tokens[1] == "babelsim_result" &&
            (line.tokens[2] == "1" || line.tokens[2] == "2" || line.tokens[2] == "3")) {
            format = true;
            result.version = integer(line.tokens[2], path);
        } else if (key == "time" && line.tokens.size() == 2 && !time) {
            result.time_name = line.tokens[1];
            time = true;
        } else if (key == "ranks" && line.tokens.size() == 2 && !ranks) {
            result.ranks = integer(line.tokens[1], path);
            ranks = true;
        } else if (key == "global_cell_count" && line.tokens.size() == 2 && !global_cell_count) {
            result.global_cell_count = integer(line.tokens[1], path);
            global_cell_count = true;
        } else if (key=="global_face_count" && line.tokens.size()==2 && !result.global_face_count) {
            result.global_face_count=integer(line.tokens[1],path);
            if (result.global_face_count<=0) invalid(path,"invalid global face count");
        } else if (key == "field" && line.tokens.size() == 4) {
            const FieldOutputInfo info{line.tokens[1], line.tokens[2],
                                       location(line.tokens[3], path)};
            if (info.location == FieldLocation::Vertex || components(info.type, path) == 0) {
                invalid(path, "unsupported result location");
            }
            if (std::find_if(result.fields.begin(), result.fields.end(),
                             [&](const FieldOutputInfo& other) {
                                 return other.name == info.name;
                             }) != result.fields.end()) {
                invalid(path, "duplicate field " + info.name);
            }
            result.fields.push_back(info);
        } else if (key != "rank" && key != "owned_cells") {
            invalid(path, "invalid metadata record at line " + std::to_string(line.number));
        }
    }
    if (!format || !time || !ranks || !global_cell_count || result.ranks <= 0 ||
        result.global_cell_count <= 0 || result.fields.empty()) {
        invalid(path, "metadata is incomplete");
    }
    return result;
}

std::vector<std::string> csv(const std::string& line) {
    std::vector<std::string> values;
    std::stringstream input(line);
    for (std::string value; std::getline(input, value, ',');)
        values.push_back(std::move(value));
    return values;
}

double number(const std::string& value, const std::filesystem::path& path) {
    try {
        std::size_t consumed = 0;
        const double result = std::stod(value, &consumed);
        if (consumed == value.size() && std::isfinite(result))
            return result;
    } catch (const std::exception&) {
    }
    invalid(path, "expected finite number " + value);
}

bool sameFields(const std::vector<FieldOutputInfo>& a, const std::vector<FieldOutputInfo>& b) {
    if (a.size() != b.size())
        return false;
    for (std::size_t field = 0; field < a.size(); ++field) {
        if (a[field].name != b[field].name || a[field].type != b[field].type ||
            a[field].location != b[field].location)
            return false;
    }
    return true;
}

} // 匿名命名空间

ResultData readParallelResults(const std::filesystem::path& time_directory,
                               Index global_cell_count) {
    if (global_cell_count <= 0 || !std::filesystem::is_directory(time_directory)) {
        throw std::invalid_argument("result directory or global cell count is invalid");
    }
    std::vector<std::filesystem::path> rank_directories;
    for (const auto& entry : std::filesystem::directory_iterator(time_directory)) {
        if (entry.is_directory() && entry.path().filename().string().rfind("rank-", 0) == 0) {
            rank_directories.push_back(entry.path());
        }
    }
    std::sort(rank_directories.begin(), rank_directories.end());
    if (rank_directories.empty())
        invalid(time_directory, "contains no rank directories");

    const Metadata first = readMetadata(rank_directories.front() / "metadata.bs");
    if (static_cast<int>(rank_directories.size()) != first.ranks) {
        invalid(time_directory, "rank directory count does not match metadata");
    }
    if (first.global_cell_count != global_cell_count) {
        invalid(time_directory, "metadata cell count does not match the case mesh");
    }
    ResultData result;
    result.time_name = first.time_name;
    result.global_cell_count = first.global_cell_count;
    result.global_face_count=first.global_face_count;
    if (first.version == 2)
        result.cell_vertices.resize(global_cell_count);
    if (first.version == 3)
        result.cell_geometry.resize(global_cell_count);
    std::vector<bool> geometry_seen(global_cell_count, false);
    result.fields.reserve(first.fields.size());
    std::vector<std::vector<bool>> seen;
    for (const FieldOutputInfo& info : first.fields) {
        const int count = components(info.type, time_directory);
        const bool face=info.location==FieldLocation::Face;
        const Index n=face ? first.global_face_count : global_cell_count;
        if (n<=0) invalid(time_directory,"missing face count");
        (face ? result.face_centres : result.cell_centres).resize(n);
        result.fields.push_back(
            {info, count,
             std::vector<double>(static_cast<std::size_t>(n) * count)});
        seen.emplace_back(static_cast<std::size_t>(n), false);
    }

    for (const auto& rank_directory : rank_directories) {
        const Metadata metadata = readMetadata(rank_directory / "metadata.bs");
        if (metadata.version != first.version || metadata.time_name != first.time_name ||
            metadata.ranks != first.ranks || metadata.global_face_count!=first.global_face_count ||
            metadata.global_cell_count != first.global_cell_count ||
            !sameFields(metadata.fields, first.fields)) {
            invalid(rank_directory, "metadata does not match the other ranks");
        }
        if (first.version == 2 || first.version == 3) {
            const auto path = rank_directory / "mesh.geometry";
            std::ifstream geometry(path);
            if (!geometry)
                invalid(path, "missing mesh provenance");
            for (std::string line; std::getline(geometry, line);) {
                const auto values = csv(line);
                if (values.size() < 2)
                    invalid(path, "invalid mesh provenance");
                const int id = integer(values[0], path);
                if (id < 0 || id >= global_cell_count || geometry_seen[id])
                    invalid(path, "duplicate or out-of-range mesh cell id");
                geometry_seen[id] = true;
                if (first.version == 2) {
                    if (values.size() != 25)
                        invalid(path, "invalid hexahedron provenance");
                    for (int vertex = 0; vertex < 8; ++vertex)
                        result.cell_vertices[id][vertex] = {number(values[1 + 3 * vertex], path),
                                                            number(values[2 + 3 * vertex], path),
                                                            number(values[3 + 3 * vertex], path)};
                } else {
                    const int vertex_count = integer(values[1], path);
                    if (vertex_count < 4 ||
                        values.size() != static_cast<std::size_t>(2 + 3 * vertex_count))
                        invalid(path, "invalid variable-length mesh provenance");
                    auto& geometry_vertices = result.cell_geometry[static_cast<std::size_t>(id)];
                    geometry_vertices.resize(static_cast<std::size_t>(vertex_count));
                    for (int vertex = 0; vertex < vertex_count; ++vertex)
                        geometry_vertices[static_cast<std::size_t>(vertex)] = {
                            number(values[2 + 3 * vertex], path),
                            number(values[3 + 3 * vertex], path),
                            number(values[4 + 3 * vertex], path)};
                }
            }
        }
        for (std::size_t field = 0; field < result.fields.size(); ++field) {
            const ResultField& descriptor = result.fields[field];
            const auto path = rank_directory / (descriptor.info.name + ".csv");
            std::ifstream input(path);
            if (!input)
                invalid(path, "cannot open field data");
            std::string line;
            if (!std::getline(input, line))
                invalid(path, "missing CSV header");
            const std::vector<std::string> header = csv(line);
            if (header.size() != static_cast<std::size_t>(4 + descriptor.components) ||
                header[0] != "global_id" || header[1] != "x" || header[2] != "y" ||
                header[3] != "z") {
                invalid(path, "unexpected CSV header");
            }
            while (std::getline(input, line)) {
                const std::vector<std::string> values = csv(line);
                if (values.size() != header.size())
                    invalid(path, "malformed CSV record");
                const int id = integer(values[0], path);
                if (id < 0 || static_cast<size_t>(id)>=seen[field].size() ||
                    seen[field][static_cast<std::size_t>(id)]) {
                    invalid(path, "duplicate or out-of-range global cell id");
                }
                auto& centres=descriptor.info.location==FieldLocation::Cell ? result.cell_centres : result.face_centres;
                const Vec3 point{number(values[1],path),number(values[2],path),number(values[3],path)};
                for (std::size_t prior=0;prior<field;++prior)
                    if (result.fields[prior].info.location==descriptor.info.location && norm(centres[id]-point)>0)
                        invalid(path,"inconsistent centre across result fields");
                centres[id]=point;
                const std::size_t begin = static_cast<std::size_t>(id) * descriptor.components;
                for (int component = 0; component < descriptor.components; ++component) {
                    result.fields[field].values[begin + component] =
                        number(values[4 + component], path);
                }
                seen[field][static_cast<std::size_t>(id)] = true;
            }
        }
    }
    for (const auto& field_seen : seen) {
        if (std::find(field_seen.begin(), field_seen.end(), false) != field_seen.end()) {
            invalid(time_directory, "rank files do not cover every global cell exactly once");
        }
    }
    if ((first.version == 2 || first.version == 3) &&
        std::find(geometry_seen.begin(), geometry_seen.end(), false) != geometry_seen.end())
        invalid(time_directory, "mesh provenance does not cover every global cell");
    return result;
}

} // babelsim 命名空间
