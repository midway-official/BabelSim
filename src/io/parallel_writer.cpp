#include "internal/mesh_access.h"
#include "internal/field_access.h"
#include "io/parallel_writer.h"

#include <array>
#include <charconv>
#include <fstream>
#include <type_traits>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace babelsim {

void ensureOutputDirectory(const std::filesystem::path& directory, const ParallelContext& parallel) {
    int error = 0;
    if (parallel.rank == 0) {
        std::error_code code;
        std::filesystem::create_directories(directory, code);
        error = code ? 1 : 0;
    }
    if (parallel.maximum(error) != 0) {
        throw std::runtime_error("cannot create result directory: " + directory.string());
    }
    parallel.barrier();
}

namespace {

std::filesystem::path rankDirectory(const std::filesystem::path& time_directory, int rank) {
    std::ostringstream name;
    name << "rank-" << std::setfill('0') << std::setw(4) << rank;
    return time_directory / name.str();
}

void ensureDirectory(const std::filesystem::path& time_directory, const ParallelContext& parallel) {
    ensureOutputDirectory(time_directory, parallel);
    std::error_code code;
    std::filesystem::create_directories(rankDirectory(time_directory, parallel.rank), code);
    if (parallel.maximum(code ? 1 : 0) != 0) {
        throw std::runtime_error("cannot create rank result directory: " + time_directory.string());
    }
}

// Keep the existing 17 significant digits and CSV schema. Batch numeric
// conversions without per-component stream sentries or locale processing.
class CsvBuffer {
public:
    explicit CsvBuffer(std::ostream& stream) : stream_(stream) {}

    CsvBuffer& operator<<(char value) {
        if (used_ == bytes_.size()) flush();
        bytes_[used_++] = value;
        return *this;
    }

    template<class T>
    CsvBuffer& operator<<(T value) {
        // A double in general format with 17 digits fits in 25 characters.
        if (bytes_.size() - used_ < 32) flush();
        auto* first = bytes_.data() + used_;
        auto* last = bytes_.data() + bytes_.size();
        std::to_chars_result result;
        if constexpr (std::is_floating_point_v<T>)
            result = std::to_chars(first, last, value, std::chars_format::general, 17);
        else
            result = std::to_chars(first, last, value);
        if (result.ec != std::errc{}) stream_.setstate(std::ios::failbit);
        else used_ += result.ptr - first;
        return *this;
    }

    void flush() {
        stream_.write(bytes_.data(), static_cast<std::streamsize>(used_));
        used_ = 0;
    }

private:
    std::ostream& stream_;
    std::array<char, 32768> bytes_;
    std::size_t used_ = 0;
};

template <typename T, typename WriteValue>
void writeField(const std::filesystem::path& time_directory, const Field<T>& field,
                const ParallelContext& parallel, int components, WriteValue write_value) {
    const Mesh& mesh = field.mesh();
    if (field.location() == FieldLocation::Vertex || field.name().empty()) {
        throw std::invalid_argument("parallel result output requires a named cell or face field");
    }
    ensureDirectory(time_directory, parallel);
    const auto path = rankDirectory(time_directory, parallel.rank) / (field.name() + ".csv");
    std::ofstream output(path);
    if (parallel.maximum(output ? 0 : 1) != 0) {
        throw std::runtime_error("cannot create field output: " + path.string());
    }
    output << "global_id,x,y,z";
    for (int component = 0; component < components; ++component) {
        output << ",value" << component;
    }
    output << '\n';
    CsvBuffer csv(output);
    const bool face=field.location()==FieldLocation::Face;
    for (Index cell : face ? detail::meshData(mesh).owned_faces : detail::meshData(mesh).owned_cells) {
        if (face && detail::faceOwnerRank(mesh,cell)!=parallel.rank) continue;
        const Vec3& centre = face ? mesh.faceCentre(cell) : mesh.cellCentre(cell);
        csv << (face ? detail::globalFaceId(mesh,cell) : detail::globalCellId(mesh, cell)) << ',' << centre.x << ',' << centre.y << ','
               << centre.z;
        write_value(csv, detail::fieldData(field)[cell]);
        csv << '\n';
    }
    csv.flush();
    output.close();
    if (parallel.maximum(output ? 0 : 1) != 0) {
        throw std::runtime_error("cannot flush field output: " + path.string());
    }
    parallel.barrier();
}

const char* locationName(FieldLocation location) {
    switch (location) {
    case FieldLocation::Cell:
        return "cell";
    case FieldLocation::Face:
        return "face";
    case FieldLocation::Vertex:
        return "vertex";
    }
    throw std::invalid_argument("unknown field location");
}

} // 匿名命名空间

void writeOwnedFieldCsv(const std::filesystem::path& time_directory, const ScalarField& field,
                        const ParallelContext& parallel) {
    writeField(time_directory, field, parallel, 1,
               [](CsvBuffer& output, double value) { output << ',' << value; });
}

void writeOwnedFieldCsv(const std::filesystem::path& time_directory, const VectorField& field,
                        const ParallelContext& parallel) {
    writeField(time_directory, field, parallel, 3, [](CsvBuffer& output, const Vec3& value) {
        output << ',' << value.x << ',' << value.y << ',' << value.z;
    });
}

void writeOwnedFieldCsv(const std::filesystem::path& time_directory, const TensorField& field,
                        const ParallelContext& parallel) {
    writeField(time_directory, field, parallel, 9, [](CsvBuffer& output, const Tensor3& value) {
        for (const Vec3& row : value.rows)
            output << ',' << row.x << ',' << row.y << ',' << row.z;
    });
}

void writeOwnedResultMetadata(const std::filesystem::path& time_directory, const Mesh& mesh,
                              const ParallelContext& parallel, const std::string& time_name,
                              const std::vector<FieldOutputInfo>& fields) {
    if (time_name.empty() || fields.empty()) {
        throw std::invalid_argument("result metadata needs a time name and fields");
    }
    ensureDirectory(time_directory, parallel);
    const auto path = rankDirectory(time_directory, parallel.rank) / "metadata.bs";
    std::ofstream geometry(rankDirectory(time_directory, parallel.rank) / "mesh.geometry");
    if (parallel.maximum(geometry ? 0 : 1) != 0)
        throw std::runtime_error("cannot create result mesh provenance");
    CsvBuffer csv(geometry);
    for (Index cell : detail::meshData(mesh).owned_cells) {
        csv << detail::globalCellId(mesh, cell);
        const IndexRange vertices = mesh.cellVertices(cell);
        csv << ',' << vertices.size();
        for (Index vertex : vertices) {
            const Vec3& value = mesh.vertex(vertex);
            csv << ',' << value.x << ',' << value.y << ',' << value.z;
        }
        csv << '\n';
    }
    csv.flush();
    geometry.close();
    if (parallel.maximum(geometry ? 0 : 1) != 0)
        throw std::runtime_error("cannot flush result mesh provenance");
    std::ofstream output(path);
    if (parallel.maximum(output ? 0 : 1) != 0) {
        throw std::runtime_error("cannot create result metadata: " + path.string());
    }
    output << "format babelsim_result 3\n"
           << "time " << time_name << '\n'
           << "rank " << parallel.rank << '\n'
           << "ranks " << parallel.size << '\n'
           << "global_cell_count " << mesh.globalCellCount() << '\n'
           << "owned_cells " << detail::ownedCellCount(mesh) << '\n';
    if (std::any_of(fields.begin(),fields.end(),[](const auto& f){return f.location==FieldLocation::Face;})) {
        output<<"global_face_count "<<mesh.globalFaceCount()<<'\n';
    }
    for (const FieldOutputInfo& field : fields) {
        if (field.name.empty() || field.type.empty()) {
            throw std::invalid_argument("result metadata field is incomplete");
        }
        output << "field " << field.name << ' ' << field.type << ' ' << locationName(field.location)
               << '\n';
    }
    output.close();
    if (parallel.maximum(output ? 0 : 1) != 0) {
        throw std::runtime_error("cannot flush result metadata: " + path.string());
    }
    parallel.barrier();
}

} // babelsim 命名空间
