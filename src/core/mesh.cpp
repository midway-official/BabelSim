#include "babelsim/mesh.h"
#include "internal/mesh_access.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

namespace babelsim {
namespace {

void requireIndex(Index value, Index count, const char* what) {
    if (value < 0 || value >= count) {
        throw std::invalid_argument(std::string(what) + " references an invalid vertex");
    }
}

struct PolygonTriangle {
    Index a;
    Index b;
    Index c;
};

struct ProjectedPoint {
    double x;
    double y;
};

ProjectedPoint project(const Vec3& point, int dropped_axis) {
    if (dropped_axis == 0)
        return {point.y, point.z};
    if (dropped_axis == 1)
        return {point.z, point.x};
    return {point.x, point.y};
}

double cross2d(const ProjectedPoint& a, const ProjectedPoint& b, const ProjectedPoint& c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

bool insideOrOnTriangle(const ProjectedPoint& point, const ProjectedPoint& a,
                        const ProjectedPoint& b, const ProjectedPoint& c, double orientation,
                        double tolerance) {
    const double ab = orientation * cross2d(a, b, point);
    const double bc = orientation * cross2d(b, c, point);
    const double ca = orientation * cross2d(c, a, point);
    return ab >= -tolerance && bc >= -tolerance && ca >= -tolerance;
}

std::vector<PolygonTriangle> polygonTriangles(const std::vector<Index>& ids,
                                              const MeshStorage<Vec3>& vertices) {
    if (ids.size() < 3)
        throw std::invalid_argument("polyhedral face has fewer than three vertices");

    Vec3 normal{};
    double minimum[3]{std::numeric_limits<double>::infinity(),
                      std::numeric_limits<double>::infinity(),
                      std::numeric_limits<double>::infinity()};
    double maximum[3]{-std::numeric_limits<double>::infinity(),
                      -std::numeric_limits<double>::infinity(),
                      -std::numeric_limits<double>::infinity()};
    for (std::size_t i = 0; i < ids.size(); ++i) {
        const Vec3& current = vertices[static_cast<std::size_t>(ids[i])];
        const Vec3& next = vertices[static_cast<std::size_t>(ids[(i + 1U) % ids.size()])];
        normal += 0.5 * cross(current, next);
        minimum[0] = std::min(minimum[0], current.x);
        minimum[1] = std::min(minimum[1], current.y);
        minimum[2] = std::min(minimum[2], current.z);
        maximum[0] = std::max(maximum[0], current.x);
        maximum[1] = std::max(maximum[1], current.y);
        maximum[2] = std::max(maximum[2], current.z);
    }
    const double normal_components[3]{std::abs(normal.x), std::abs(normal.y), std::abs(normal.z)};
    const int dropped_axis = normal_components[1] > normal_components[0]
                                 ? (normal_components[2] > normal_components[1] ? 2 : 1)
                                 : (normal_components[2] > normal_components[0] ? 2 : 0);
    const double scale =
        std::max({maximum[0] - minimum[0], maximum[1] - minimum[1], maximum[2] - minimum[2], 1.0});
    const double tolerance = 1e-13 * scale * scale;
    std::vector<ProjectedPoint> projected;
    projected.reserve(ids.size());
    for (Index id : ids)
        projected.push_back(project(vertices[static_cast<std::size_t>(id)], dropped_axis));

    double signed_area = 0.0;
    for (std::size_t i = 0; i < projected.size(); ++i) {
        const auto& current = projected[i];
        const auto& next = projected[(i + 1U) % projected.size()];
        signed_area += current.x * next.y - next.x * current.y;
    }
    if (std::abs(signed_area) <= tolerance) {
        throw std::invalid_argument("polyhedral face projects to zero area");
    }
    const double orientation = signed_area > 0.0 ? 1.0 : -1.0;

    bool convex = true;
    bool saw_turn = false;
    for (std::size_t i = 0; i < projected.size(); ++i) {
        const double turn =
            orientation * cross2d(projected[(i + projected.size() - 1U) % projected.size()],
                                  projected[i], projected[(i + 1U) % projected.size()]);
        saw_turn = saw_turn || std::abs(turn) > tolerance;
        if (turn < -tolerance) {
            convex = false;
            break;
        }
    }
    if (!saw_turn)
        throw std::invalid_argument("polyhedral face is collinear");
    if (convex) {
        std::vector<PolygonTriangle> triangles;
        triangles.reserve(ids.size() - 2U);
        for (Index i = 1; i + 1 < static_cast<Index>(ids.size()); ++i)
            triangles.push_back(
                {ids[0], ids[static_cast<std::size_t>(i)], ids[static_cast<std::size_t>(i + 1)]});
        return triangles;
    }

    // Ear clipping is only needed for concave rings.  Convex rings retain the
    // historical fan triangulation so old warped-hex geometry remains stable.
    std::vector<std::size_t> remaining(ids.size());
    for (std::size_t i = 0; i < remaining.size(); ++i)
        remaining[i] = i;
    std::vector<PolygonTriangle> triangles;
    triangles.reserve(ids.size() - 2U);
    while (remaining.size() > 3U) {
        bool clipped = false;
        for (std::size_t position = 0; position < remaining.size(); ++position) {
            const std::size_t previous =
                remaining[(position + remaining.size() - 1U) % remaining.size()];
            const std::size_t current = remaining[position];
            const std::size_t next = remaining[(position + 1U) % remaining.size()];
            if (orientation * cross2d(projected[previous], projected[current], projected[next]) <=
                tolerance)
                continue;
            bool contains_vertex = false;
            for (std::size_t candidate : remaining) {
                if (candidate == previous || candidate == current || candidate == next)
                    continue;
                if (insideOrOnTriangle(projected[candidate], projected[previous],
                                       projected[current], projected[next], orientation,
                                       tolerance)) {
                    contains_vertex = true;
                    break;
                }
            }
            if (contains_vertex)
                continue;
            triangles.push_back({ids[previous], ids[current], ids[next]});
            remaining.erase(remaining.begin() + static_cast<std::ptrdiff_t>(position));
            clipped = true;
            break;
        }
        if (!clipped)
            throw std::invalid_argument("polyhedral face is self-intersecting or not simple");
    }
    triangles.push_back({ids[remaining[0]], ids[remaining[1]], ids[remaining[2]]});
    return triangles;
}

// Accumulate in input-face order, exactly as in the cell-face rows. Reuse
// the final oriented triangulation for the face geometry and both cells.
void accumulateCellGeometry(const std::vector<PolygonTriangle>& triangles,
                            const MeshStorage<Vec3>& vertices, const Vec3& reference,
                            double sign, double& volume, Vec3& moment) {
    for (const auto& triangle : triangles) {
        const Vec3& a = vertices[triangle.a];
        const Vec3& b = vertices[triangle.b];
        const Vec3& d = vertices[triangle.c];
        const double tetra =
            sign * dot(a - reference, cross(b - reference, d - reference)) / 6.0;
        volume += tetra;
        moment += tetra * ((reference + a + b + d) / 4.0);
    }
}

struct FaceGeometry {
    Vec3 centre{};
    Vec3 area_vector{};
    double area = 0.0;
};

FaceGeometry polygonGeometry(const std::vector<PolygonTriangle>& triangles,
                             const MeshStorage<Vec3>& vertices) {
    FaceGeometry result;
    for (const auto& triangle : triangles) {
        const Vec3& a = vertices[triangle.a];
        const Vec3& b = vertices[triangle.b];
        const Vec3& c = vertices[triangle.c];
        const Vec3 area = 0.5 * cross(b - a, c - a);
        const double weight = norm(area);
        if (!(weight > 0.0) || !std::isfinite(weight))
            throw std::invalid_argument("polyhedral mesh contains a degenerate face triangle");
        result.area_vector += area;
        result.centre += weight * ((a + b + c) / 3.0);
        result.area += weight;
    }
    if (!(result.area > 0.0) || !std::isfinite(result.area))
        throw std::invalid_argument("polyhedral mesh contains a degenerate face");
    result.centre = result.centre / result.area;
    return result;
}

void computeFaceInterpolationGeometry(Mesh& mesh) {
    auto& storage = detail::meshData(mesh);
    storage.orthogonal_geometry = true;
    for (Index face = 0; face < mesh.faceCount(); ++face) {
        const std::size_t f = static_cast<std::size_t>(face);
        const Index owner = storage.face_owner[f];
        const Index neighbour = storage.face_neighbour[f];
        const Vec3 delta =
            neighbour == invalid_index
                ? storage.face_centres[f] - storage.cell_centres[static_cast<std::size_t>(owner)]
                : storage.cell_centres[static_cast<std::size_t>(neighbour)] -
                      storage.cell_centres[static_cast<std::size_t>(owner)];
        const double delta_squared = squaredNorm(delta);
        const double projected = dot(storage.face_area_vectors[f], delta);
        if (!(delta_squared > 0.0) || !(projected > 0.0)) {
            throw std::invalid_argument(
                "polyhedral face geometry has invalid owner/neighbour direction");
        }
        const Vec3 normal = storage.face_normals[f];
        storage.face_orthogonal_coefficients[f] = projected / delta_squared;
        storage.face_non_orthogonal[f] =
            storage.face_area_vectors[f] - storage.face_orthogonal_coefficients[f] * delta;
        if (norm(storage.face_non_orthogonal[f]) > 1e-12 * storage.face_areas[f]) {
            storage.orthogonal_geometry = false;
        }
        if (neighbour != invalid_index) {
            const double owner_distance = std::abs(
                dot(storage.face_centres[f] - storage.cell_centres[static_cast<std::size_t>(owner)],
                    normal));
            const double neighbour_distance = std::abs(dot(
                storage.cell_centres[static_cast<std::size_t>(neighbour)] - storage.face_centres[f],
                normal));
            const double distance_sum = owner_distance + neighbour_distance;
            if (!(distance_sum > 0.0))
                throw std::invalid_argument("polyhedral interpolation distance is invalid");
            storage.face_owner_weights[f] = neighbour_distance / distance_sum;
            const double denominator = dot(delta, normal);
            if (!(denominator > 0.0) || !std::isfinite(denominator)) {
                throw std::invalid_argument("polyhedral face interpolation direction is invalid");
            }
            const double fraction =
                dot(storage.face_centres[f] - storage.cell_centres[static_cast<std::size_t>(owner)],
                    normal) /
                denominator;
            storage.face_skewness[f] =
                storage.face_centres[f] -
                (storage.cell_centres[static_cast<std::size_t>(owner)] + fraction * delta);
            if (norm(storage.face_skewness[f]) > 1e-12 * std::sqrt(delta_squared)) {
                storage.orthogonal_geometry = false;
            }
        }
    }
}

} // namespace

bool Mesh::isOwned(Index cell) const {
    return ownedIndex(cell) != invalid_index;
}

Index Mesh::ownedIndex(Index cell) const {
    if (cell < 0 || static_cast<std::size_t>(cell) >= m_storage.cell_owned_indices.size()) {
        throw std::out_of_range("cell index is outside the local mesh");
    }
    return m_storage.cell_owned_indices[static_cast<std::size_t>(cell)];
}

Index Mesh::globalCellId(Index cell) const {
    if (cell < 0 || static_cast<std::size_t>(cell) >= m_storage.cell_global_ids.size()) {
        throw std::out_of_range("cell index is outside the local mesh");
    }
    return m_storage.cell_global_ids[static_cast<std::size_t>(cell)];
}

Index Mesh::globalFaceId(Index face) const {
    if (face < 0 || static_cast<std::size_t>(face) >= m_storage.face_global_ids.size()) {
        throw std::out_of_range("face index is outside the local mesh");
    }
    return m_storage.face_global_ids[static_cast<std::size_t>(face)];
}

Index Mesh::cellOwnerRank(Index cell) const {
    if (cell < 0 || static_cast<std::size_t>(cell) >= m_storage.cell_owner_ranks.size()) {
        throw std::out_of_range("cell index is outside the local mesh");
    }
    return m_storage.cell_owner_ranks[static_cast<std::size_t>(cell)];
}

Index Mesh::faceOwnerRank(Index face) const {
    if (face < 0 || static_cast<std::size_t>(face) >= m_storage.face_owner_ranks.size()) {
        throw std::out_of_range("face index is outside the local mesh");
    }
    return m_storage.face_owner_ranks[static_cast<std::size_t>(face)];
}

MeshPartitionInfo Mesh::partitionInfo() const {
    MeshPartitionInfo result;
    result.global_cells = m_storage.global_cell_count;
    result.local_cells = cellCount();
    result.owned_cells = static_cast<Index>(m_storage.owned_cells.size());
    result.ghost_cells = result.local_cells - result.owned_cells;
    result.local_faces = faceCount();
    result.owned_faces = static_cast<Index>(m_storage.owned_faces.size());
    for (Index patch = 0; patch < patchCount(); ++patch) {
        const auto& boundary = m_storage.patches[static_cast<std::size_t>(patch)];
        if (boundary.kind != PatchKind::Processor || boundary.faces.empty())
            continue;
        ++result.neighbour_ranks;
        result.communication_faces += static_cast<Index>(boundary.faces.size());
    }
    return result;
}

void Mesh::setPartition(Index global_cells, Index global_faces, Index layers, std::vector<Index> cell_ids,
                        std::vector<Index> cell_owners, std::vector<Index> cell_depths,
                        std::vector<Index> face_ids, std::vector<Index> face_owners,
                        Index local_rank) {
    if (global_cells <= 0 || layers < 0 || local_rank < 0 ||
        cell_ids.size() != static_cast<std::size_t>(cellCount()) ||
        cell_owners.size() != cell_ids.size() || cell_depths.size() != cell_ids.size() ||
        face_ids.size() != static_cast<std::size_t>(faceCount()) ||
        face_owners.size() != face_ids.size()) {
        throw std::invalid_argument("unstructured partition metadata is invalid");
    }
    if (!detail::uniqueMeshIds(cell_ids))
        throw std::invalid_argument("unstructured partition cell metadata is invalid");
    for (std::size_t cell = 0; cell < cell_ids.size(); ++cell) {
        if (cell_ids[cell] < 0 || cell_ids[cell] >= global_cells || cell_owners[cell] < 0 ||
            cell_depths[cell] < 0) {
            throw std::invalid_argument("unstructured partition cell metadata is invalid");
        }
    }
    if (!detail::uniqueMeshIds(face_ids))
        throw std::invalid_argument("unstructured partition face metadata is invalid");
    for (std::size_t face = 0; face < face_ids.size(); ++face) {
        if (face_ids[face] < 0 || face_ids[face]>=global_faces || face_owners[face] < 0) {
            throw std::invalid_argument("unstructured partition face metadata is invalid");
        }
    }

    m_storage.global_cell_count = global_cells;
    m_storage.global_face_count = global_faces;
    m_storage.ghost_layers = layers;
    m_storage.cell_global_ids.assign(std::move(cell_ids));
    m_storage.cell_owner_ranks.assign(std::move(cell_owners));
    m_storage.cell_ghost_depths.assign(std::move(cell_depths));
    m_storage.face_global_ids.assign(std::move(face_ids));
    m_storage.face_owner_ranks.assign(std::move(face_owners));
    m_storage.owned_cells.clear();
    m_storage.owned_cells.reserve(cellCount());
    m_storage.cell_owned_indices.assign(static_cast<std::size_t>(cellCount()), invalid_index);
    for (Index cell = 0; cell < cellCount(); ++cell) {
        const std::size_t c = static_cast<std::size_t>(cell);
        if (m_storage.cell_owner_ranks[c] == local_rank) {
            if (m_storage.cell_ghost_depths[c] != 0) {
                throw std::invalid_argument("owned unstructured cell has ghost depth");
            }
            m_storage.cell_owned_indices[c] = static_cast<Index>(m_storage.owned_cells.size());
            m_storage.owned_cells.push_back(cell);
        }
    }
    if (m_storage.owned_cells.empty()) {
        throw std::invalid_argument("partition owns no cells on this rank");
    }
    m_storage.owned_faces.clear();
    m_storage.owned_faces.reserve(faceCount());
    for (Index face = 0; face < faceCount(); ++face) {
        const std::size_t f = static_cast<std::size_t>(face);
        const Index owner = m_storage.face_owner[f];
        const Index neighbour = m_storage.face_neighbour[f];
        if (isOwned(owner) || (neighbour != invalid_index && isOwned(neighbour))) {
            m_storage.owned_faces.push_back(face);
        }
    }
}

Mesh Mesh::polyhedral(std::vector<Vec3> vertices, std::vector<PolyhedralFaceSpec> faces,
                      std::vector<PatchSpec> patches) {
    if (vertices.empty() || faces.empty() || patches.empty() ||
        vertices.size() > static_cast<std::size_t>(std::numeric_limits<Index>::max()) ||
        faces.size() > static_cast<std::size_t>(std::numeric_limits<Index>::max())) {
        throw std::invalid_argument("polyhedral mesh arrays are empty or exceed 32-bit indexing");
    }
    if (!std::all_of(vertices.begin(), vertices.end(), isFinite)) {
        throw std::invalid_argument("polyhedral mesh has a non-finite vertex");
    }
    for (const PatchSpec& patch : patches) {
        if (patch.name.empty())
            throw std::invalid_argument("polyhedral mesh has an unnamed patch");
    }

    Index cell_count = 0;
    for (const PolyhedralFaceSpec& face : faces) {
        if (face.owner < 0 || face.neighbour < invalid_index ||
            face.owner == std::numeric_limits<Index>::max() ||
            face.neighbour == std::numeric_limits<Index>::max() ||
            (face.neighbour != invalid_index && face.neighbour == face.owner)) {
            throw std::invalid_argument("polyhedral face has invalid owner/neighbour");
        }
        cell_count = std::max(cell_count, face.owner + 1);
        if (face.neighbour != invalid_index)
            cell_count = std::max(cell_count, face.neighbour + 1);
    }
    if (cell_count <= 0)
        throw std::invalid_argument("polyhedral mesh has no cells");

    Mesh mesh;
    mesh.m_storage.vertices.assign(std::move(vertices));
    mesh.m_storage.patches.reserve(patches.size());
    for (PatchSpec& patch : patches) {
        mesh.m_storage.patches.push_back({std::move(patch.name), patch.kind, {}});
    }

    std::vector<Vec3> cell_point_sums(static_cast<std::size_t>(cell_count));
    std::vector<Index> cell_point_counts(static_cast<std::size_t>(cell_count), 0);
    auto& storage = mesh.m_storage;
    storage.cell_face_offsets.resize(static_cast<std::size_t>(cell_count) + 1);
    std::size_t point_count = 0, incidence_count = 0;

    // Establish a stable orientation reference before processing any face.  A
    // running average would make the orientation depend on input face order.
    for (const PolyhedralFaceSpec& face : faces) {
        point_count += face.vertices.size();
        incidence_count += face.neighbour == invalid_index ? 1 : 2;
        if (point_count > std::numeric_limits<Index>::max() ||
            incidence_count > std::numeric_limits<Index>::max())
            throw std::invalid_argument("polyhedral connectivity exceeds 32-bit indexing");
        ++storage.cell_face_offsets[face.owner + 1];
        if (face.neighbour != invalid_index)
            ++storage.cell_face_offsets[face.neighbour + 1];
        Vec3 sum{};
        for (Index vertex : face.vertices) {
            requireIndex(vertex, mesh.vertexCount(), "face");
            sum += mesh.m_storage.vertices[static_cast<std::size_t>(vertex)];
        }
        cell_point_sums[static_cast<std::size_t>(face.owner)] += sum;
        cell_point_counts[static_cast<std::size_t>(face.owner)] +=
            static_cast<Index>(face.vertices.size());
        if (face.neighbour != invalid_index) {
            cell_point_sums[static_cast<std::size_t>(face.neighbour)] += sum;
            cell_point_counts[static_cast<std::size_t>(face.neighbour)] +=
                static_cast<Index>(face.vertices.size());
        }
    }

    for (Index cell = 0; cell < cell_count; ++cell) {
        if (!storage.cell_face_offsets[cell + 1])
            throw std::invalid_argument("polyhedral cell has no faces");
        cell_point_sums[cell] = cell_point_sums[cell] /
            static_cast<double>(std::max<Index>(1, cell_point_counts[cell]));
    }
    // Count first, then write directly into the final CSR layout.
    auto& offsets = storage.cell_face_offsets;
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    std::vector<Index> cursor(offsets.begin(), offsets.end() - 1);
    storage.cell_face_ids.resize(incidence_count);
    storage.cell_face_signs.resize(incidence_count);
    storage.cell_centres.resize(cell_count);
    storage.cell_volumes.resize(cell_count);
    storage.cell_inverse_volumes.resize(cell_count);
    storage.face_point_offsets.reserve(faces.size() + 1);
    storage.face_point_offsets.push_back(0);
    storage.face_point_ids.reserve(point_count);
    storage.face_neighbour.reserve(faces.size());
    storage.face_owner.reserve(faces.size());
    storage.face_patch.reserve(faces.size());
    storage.boundary_slot.assign(faces.size(), invalid_index);
    storage.face_centres.reserve(faces.size());
    storage.face_area_vectors.reserve(faces.size());
    storage.face_areas.reserve(faces.size());
    storage.face_normals.reserve(faces.size());
    storage.face_owner_weights.resize(faces.size());
    storage.face_non_orthogonal.resize(faces.size());
    storage.face_skewness.resize(faces.size());
    storage.face_orthogonal_coefficients.resize(faces.size());
    std::vector<Index> last_face(mesh.vertexCount(), invalid_index);
    for (std::size_t input_face = 0; input_face < faces.size(); ++input_face) {
        PolyhedralFaceSpec face = std::move(faces[input_face]);
        if (face.vertices.size() < 3) {
            throw std::invalid_argument("polyhedral face has fewer than three vertices");
        }
        Vec3 face_point_sum{};
        for (Index vertex : face.vertices) {
            requireIndex(vertex, mesh.vertexCount(), "face");
            if (last_face[vertex] == static_cast<Index>(input_face)) {
                throw std::invalid_argument("polyhedral face repeats a vertex");
            }
            last_face[vertex] = static_cast<Index>(input_face);
            face_point_sum += mesh.m_storage.vertices[static_cast<std::size_t>(vertex)];
        }
        const Vec3 point_average = face_point_sum / static_cast<double>(face.vertices.size());
        if (face.neighbour != invalid_index) {
            if (face.patch != invalid_index) {
                throw std::invalid_argument(
                    "internal polyhedral face cannot belong to a boundary patch");
            }
        } else if (face.patch < 0 || face.patch >= mesh.patchCount()) {
            throw std::invalid_argument("boundary polyhedral face " + std::to_string(input_face) +
                                        " has invalid patch " + std::to_string(face.patch) +
                                        " of " + std::to_string(mesh.patchCount()));
        }

        // Orient the ring from the owner toward the exterior.  The arithmetic
        // average is only used to choose orientation; the final cell centre is
        // computed from signed face tetrahedra below.
        auto triangles = polygonTriangles(face.vertices, storage.vertices);
        auto geometry = polygonGeometry(triangles, storage.vertices);
        if (dot(geometry.area_vector, point_average - cell_point_sums[face.owner]) < 0.0) {
            std::reverse(face.vertices.begin() + 1, face.vertices.end());
            triangles = polygonTriangles(face.vertices, storage.vertices);
            geometry = polygonGeometry(triangles, storage.vertices);
        }
        if (!(norm(geometry.area_vector) > 0.0) || !isFinite(geometry.area_vector))
            throw std::invalid_argument("polyhedral face has zero area");
        const auto add_to_cell = [&](Index cell, Index sign) {
            const Index pos = cursor[cell]++;
            storage.cell_face_ids[pos] = static_cast<Index>(input_face);
            storage.cell_face_signs[pos] = sign;
            accumulateCellGeometry(triangles, storage.vertices, cell_point_sums[cell], sign,
                                   storage.cell_volumes[cell], storage.cell_centres[cell]);
        };
        add_to_cell(face.owner, 1);
        if (face.neighbour != invalid_index)
            add_to_cell(face.neighbour, -1);
        for (Index vertex : face.vertices)
            mesh.m_storage.face_point_ids.push_back(vertex);
        mesh.m_storage.face_point_offsets.push_back(
            static_cast<Index>(mesh.m_storage.face_point_ids.size()));
        mesh.m_storage.face_owner.push_back(face.owner);
        mesh.m_storage.face_neighbour.push_back(face.neighbour);
        mesh.m_storage.face_patch.push_back(face.patch);
        storage.face_centres.push_back(geometry.centre);
        storage.face_area_vectors.push_back(geometry.area_vector);
        storage.face_areas.push_back(geometry.area);
        storage.face_normals.push_back(geometry.area_vector / geometry.area);
        storage.face_owner_weights[input_face] = 1.0;
        if (face.patch != invalid_index) {
            storage.boundary_slot[input_face] = storage.boundary_count++;
            storage.patches[face.patch].faces.push_back(
                static_cast<Index>(input_face));
        }
    }

    storage.cell_vertex_offsets.reserve(cell_count + 1U);
    storage.cell_neighbour_offsets.reserve(cell_count + 1U);
    storage.cell_neighbour_ids.reserve(incidence_count);
    storage.cell_vertex_ids.reserve(incidence_count);
    storage.cell_neighbour_offsets.push_back(0);
    storage.cell_vertex_offsets.push_back(0);
    // Preserve the sorted, duplicate-free connectivity of split and concave
    // faces without allocating a tree node per vertex and neighbour.
    std::vector<Index> neighbours, vertices_of_cell;
    const auto append_unique = [](std::vector<Index>& row, MeshStorage<Index>& ids,
                                  MeshStorage<Index>& row_offsets) {
        std::sort(row.begin(), row.end());
        auto last = std::unique(row.begin(), row.end());
        for (auto it = row.begin(); it != last; ++it)
            ids.push_back(*it);
        if (ids.size() > std::numeric_limits<Index>::max())
            throw std::invalid_argument("polyhedral connectivity exceeds 32-bit indexing");
        row_offsets.push_back(static_cast<Index>(ids.size()));
        row.clear();
    };
    for (Index cell = 0; cell < cell_count; ++cell) {
        for (Index face : mesh.cellFaces(cell)) {
            const auto points = mesh.facePoints(face);
            vertices_of_cell.insert(vertices_of_cell.end(), points.begin(), points.end());
            const auto other = storage.face_owner[face] == cell ?
                storage.face_neighbour[face] : storage.face_owner[face];
            if (other != invalid_index)
                neighbours.push_back(other);
        }
        append_unique(neighbours, storage.cell_neighbour_ids, storage.cell_neighbour_offsets);
        append_unique(vertices_of_cell, storage.cell_vertex_ids, storage.cell_vertex_offsets);
        const double volume = storage.cell_volumes[cell];
        if (!(volume > 0.0) || !std::isfinite(volume))
            throw std::invalid_argument("polyhedral cell has non-positive signed volume");
        storage.cell_inverse_volumes[cell] = 1.0 / volume;
        storage.cell_centres[cell] = storage.cell_centres[cell] / volume;
    }
    computeFaceInterpolationGeometry(mesh);

    std::vector<Index> cell_ids(static_cast<std::size_t>(cell_count));
    std::vector<Index> cell_owners(static_cast<std::size_t>(cell_count), 0);
    std::vector<Index> cell_depths(static_cast<std::size_t>(cell_count), 0);
    std::vector<Index> face_ids(static_cast<std::size_t>(mesh.faceCount()));
    std::vector<Index> face_owners(static_cast<std::size_t>(mesh.faceCount()), 0);
    for (Index cell = 0; cell < cell_count; ++cell)
        cell_ids[static_cast<std::size_t>(cell)] = cell;
    for (Index face = 0; face < mesh.faceCount(); ++face)
        face_ids[static_cast<std::size_t>(face)] = face;
    mesh.setPartition(cell_count, mesh.faceCount(), 0, std::move(cell_ids), std::move(cell_owners),
                      std::move(cell_depths), std::move(face_ids), std::move(face_owners), 0);
    mesh.validate();
    mesh.m_storage.least_squares_cache = std::make_shared<detail::LeastSquaresCache>();
    return mesh;
}

Mesh Mesh::polyhedral(std::vector<Vec3> vertices, std::vector<std::vector<Index>> face_vertices,
                      std::vector<Index> owners, std::vector<Index> neighbours,
                      std::vector<Index> face_patches, std::vector<PatchSpec> patches) {
    if (face_vertices.size() != owners.size() || owners.size() != neighbours.size() ||
        owners.size() != face_patches.size()) {
        throw std::invalid_argument("polyhedral face arrays have mismatched lengths");
    }
    std::vector<PolyhedralFaceSpec> faces;
    faces.reserve(face_vertices.size());
    for (std::size_t i = 0; i < face_vertices.size(); ++i) {
        faces.push_back({std::move(face_vertices[i]), owners[i], neighbours[i], face_patches[i]});
    }
    return polyhedral(std::move(vertices), std::move(faces), std::move(patches));
}

} // namespace babelsim
