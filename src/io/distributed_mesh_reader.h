#pragma once

#include "babelsim/mesh_io.h"
#include "parallel/parallel.h"

namespace babelsim::io {

inline Mesh readDistributedMesh(const std::filesystem::path& path, const ParallelContext& parallel,
                                Index ghost_layers = 3) {
    return distributeMesh(parallel, ghost_layers, [&path] { return readMeshFile(path); });
}

} // namespace babelsim::io
