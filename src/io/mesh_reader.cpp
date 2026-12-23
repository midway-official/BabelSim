#include "babelsim/mesh_io.h"
#include "io/numeric_input.h"

#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace babelsim {
namespace {

[[noreturn]] void invalidFile(const std::filesystem::path& path, const std::string& message) {
    throw std::runtime_error("invalid BabelSim mesh file " + path.string() + ": " + message);
}

class MeshInput {
public:
    explicit MeshInput(const std::filesystem::path& path) : file_(path), path_(path) {
        if (!file_)
            throw std::runtime_error("cannot open BabelSim mesh file: " + path.string());
    }

    bool more() {
        while (row_.empty()) {
            if (!std::getline(file_, line_)) {
                if (file_.bad()) invalidFile(path_, "error reading data");
                return false;
            }
            row_ = detail::NumericInput(line_);
        }
        return true;
    }

    template<class T>
    T read(const char* what) {
        if (!more()) invalidFile(path_, std::string("missing ") + what);
        if constexpr (std::is_same_v<T, std::string>) {
            return std::string(row_.word());
        } else {
            T value{};
            if (!row_.number(value)) invalidFile(path_, std::string("invalid ") + what);
            return value;
        }
    }

    Index count(const char* what) {
        const Index value = read<Index>(what);
        if (value <= 0 || value == std::numeric_limits<Index>::max())
            invalidFile(path_, std::string(what) + " must be positive");
        return value;
    }

private:
    std::ifstream file_;
    const std::filesystem::path& path_;
    std::string line_;
    detail::NumericInput row_;
};

PatchKind patchKind(const std::string& name, const std::filesystem::path& path) {
    if (name == "generic")
        return PatchKind::Generic;
    if (name == "wall")
        return PatchKind::Wall;
    if (name == "inlet")
        return PatchKind::Inlet;
    if (name == "outlet")
        return PatchKind::Outlet;
    if (name == "symmetry" || name == "mirror")
        return PatchKind::Symmetry;
    if (name == "processor")
        return PatchKind::Processor;
    invalidFile(path, "unknown patch kind " + name);
}

} // namespace

Mesh readMeshFile(const std::filesystem::path& path) {
    MeshInput input(path);
    const std::string magic = input.read<std::string>("file header");
    const int version = input.read<int>("format version");
    if (magic != "BABELSIM_MESH" || version != 3) {
        invalidFile(path, "only BABELSIM_MESH version 3 is supported");
    }
    if (input.read<std::string>("vertices keyword") != "vertices") {
        invalidFile(path, "expected vertices");
    }
    const Index vertex_count = input.count("vertex count");
    std::vector<Vec3> vertices(static_cast<std::size_t>(vertex_count));
    for (Vec3& vertex : vertices) {
        vertex = {input.read<double>("vertex x"), input.read<double>("vertex y"),
                  input.read<double>("vertex z")};
        if (!isFinite(vertex))
            invalidFile(path, "vertex must be finite");
    }

    if (input.read<std::string>("faces keyword") != "faces") {
        invalidFile(path, "expected faces");
    }
    const Index face_count = input.count("face count");
    std::vector<PolyhedralFaceSpec> faces;
    faces.reserve(static_cast<std::size_t>(face_count));
    for (Index face = 0; face < face_count; ++face) {
        if (input.read<std::string>("face keyword") != "face") {
            invalidFile(path, "expected face");
        }
        const Index vertex_count_face = input.count("face vertex count");
        PolyhedralFaceSpec specification;
        specification.owner = input.read<Index>("face owner");
        specification.neighbour = input.read<Index>("face neighbour");
        specification.patch = input.read<Index>("face patch");
        specification.vertices.resize(static_cast<std::size_t>(vertex_count_face));
        for (Index& vertex : specification.vertices) {
            vertex = input.read<Index>("face vertex index");
        }
        faces.push_back(std::move(specification));
    }

    if (input.read<std::string>("patches keyword") != "patches") {
        invalidFile(path, "expected patches");
    }
    const Index patch_count = input.count("patch count");
    std::vector<PatchSpec> patches;
    patches.reserve(static_cast<std::size_t>(patch_count));
    for (Index patch = 0; patch < patch_count; ++patch) {
        if (input.read<std::string>("patch keyword") != "patch") {
            invalidFile(path, "expected patch");
        }
        const std::string name = input.read<std::string>("patch name");
        const PatchKind kind = patchKind(input.read<std::string>("patch kind"), path);
        if (name.empty())
            invalidFile(path, "patch name must not be empty");
        patches.push_back({name, kind});
    }
    const std::string end = input.read<std::string>("end marker");
    if (end != "end")
        invalidFile(path, "expected end");
    if (input.more())
        invalidFile(path, "unexpected trailing token " + input.read<std::string>("token"));

    try {
        return Mesh::polyhedral(std::move(vertices), std::move(faces), std::move(patches));
    } catch (const std::exception& error) {
        invalidFile(path, error.what());
    }
}

} // namespace babelsim
