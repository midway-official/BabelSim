#pragma once

#include "babelsim/mesh.h"
#include <algorithm>
#include <mutex>

namespace babelsim::detail {

// File-order partitions already have strictly increasing IDs. Only a
// reordered partition needs scratch space, bounded by its local size.
template<class Range>
bool uniqueMeshIds(const Range& ids) {
    if (std::is_sorted(ids.begin(), ids.end()))
        return std::adjacent_find(ids.begin(), ids.end()) == ids.end();
    std::vector<Index> sorted(ids.begin(), ids.end());
    std::sort(sorted.begin(), sorted.end());
    return std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end();
}

// Mesh::polyhedral and partition finalization validate connectivity and
// ownership. Consumers only need to reject empty or moved-from storage.
void requireFinalizedMesh(const Mesh& mesh);

// Partitioning preserves global order. Reordered meshes use a local sorted
// index instead of allocating one tree node per entity for every halo plan.
class LocalIndex {
public:
    explicit LocalIndex(const MeshStorage<Index>& ids) : ids_(ids) {
        if (std::is_sorted(ids.begin(), ids.end())) return;
        sorted_.reserve(ids.size());
        for (std::size_t i = 0; i < ids.size(); ++i)
            sorted_.emplace_back(ids[i], static_cast<Index>(i));
        std::sort(sorted_.begin(), sorted_.end());
    }
    Index find(Index id) const {
        if (sorted_.empty()) {
            auto it = std::lower_bound(ids_.begin(), ids_.end(), id);
            return it == ids_.end() || *it != id ? invalid_index
                                                  : static_cast<Index>(it - ids_.begin());
        }
        auto it = std::lower_bound(sorted_.begin(), sorted_.end(), std::make_pair(id, Index{0}));
        return it == sorted_.end() || it->first != id ? invalid_index : it->second;
    }
private:
    const MeshStorage<Index>& ids_;
    std::vector<std::pair<Index, Index>> sorted_;
};

struct LeastSquaresGeometry;
struct LeastSquaresCache {
    std::once_flag initialized;
    std::shared_ptr<const LeastSquaresGeometry> geometry;
};

// 维护接口：仅网格构造、分区和离散实现可访问缓存/映射；普通 Solver 只读几何。
struct MeshAccess {
    static auto& data(Mesh& mesh) {
        return mesh.m_storage;
    }
    static const auto& data(const Mesh& mesh) {
        return mesh.m_storage;
    }
    static Index ownedCellCount(const Mesh& mesh) {
        return mesh.ownedCellCount();
    }
    static bool isOwned(const Mesh& mesh, Index cell) {
        return mesh.isOwned(cell);
    }
    static Index ownedIndex(const Mesh& mesh, Index cell) {
        return mesh.ownedIndex(cell);
    }
    static Index globalCellId(const Mesh& mesh, Index cell) {
        return mesh.globalCellId(cell);
    }
    static void replace(Mesh& target, Mesh source) {
        target = std::move(source);
    }
    static Index globalFaceId(const Mesh& mesh, Index face) {
        return mesh.globalFaceId(face);
    }
    static Index cellOwnerRank(const Mesh& mesh, Index cell) {
        return mesh.cellOwnerRank(cell);
    }
    static Index faceOwnerRank(const Mesh& mesh, Index face) {
        return mesh.faceOwnerRank(face);
    }
    static void setPartition(Mesh& mesh, Index global_cells, Index global_faces, Index layers,
                             std::vector<Index> cell_ids, std::vector<Index> cell_owners,
                             std::vector<Index> cell_depths, std::vector<Index> face_ids,
                             std::vector<Index> face_owners, Index local_rank) {
        mesh.setPartition(global_cells, global_faces, layers, std::move(cell_ids), std::move(cell_owners),
                          std::move(cell_depths), std::move(face_ids), std::move(face_owners),
                          local_rank);
    }
};

inline auto& meshData(Mesh& mesh) {
    return MeshAccess::data(mesh);
}
inline const auto& meshData(const Mesh& mesh) {
    return MeshAccess::data(mesh);
}
inline Index ownedCellCount(const Mesh& mesh) {
    return MeshAccess::ownedCellCount(mesh);
}
inline bool isOwned(const Mesh& mesh, Index cell) {
    return MeshAccess::isOwned(mesh, cell);
}
inline Index ownedIndex(const Mesh& mesh, Index cell) {
    return MeshAccess::ownedIndex(mesh, cell);
}
inline Index globalCellId(const Mesh& mesh, Index cell) {
    return MeshAccess::globalCellId(mesh, cell);
}
inline Index globalFaceId(const Mesh& mesh, Index face) {
    return MeshAccess::globalFaceId(mesh, face);
}
inline Index cellOwnerRank(const Mesh& mesh, Index cell) {
    return MeshAccess::cellOwnerRank(mesh, cell);
}
inline Index faceOwnerRank(const Mesh& mesh, Index face) {
    return MeshAccess::faceOwnerRank(mesh, face);
}

} // babelsim::detail 命名空间
