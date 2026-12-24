#include "internal/mesh_access.h"
#include "babelsim/mesh_io.h"

#include "test_util.h"

#include <filesystem>
#include <fstream>
#include <iostream>

using namespace babelsim;

int main() {
    const Mesh mesh = readMeshFile("tests/data/babelsim_channel.mesh");
    require(mesh.cellCount() == 9, "native mesh cell count is incorrect");
    require(mesh.globalCellCount() == 9, "native mesh global cell count is incorrect");
    require(detail::meshData(mesh).patches.size() == 6, "native mesh patch count is incorrect");
    for (double volume : detail::meshData(mesh).cell_volumes) {
        require(near(volume, 1.0), "native mesh cell volume is incorrect");
    }
    require(
        near(detail::meshData(mesh).cell_centres[0],
             {0.5, 0.5, 0.5}),
        "native mesh cell centre is incorrect");

    int walls = 0;
    int inlets = 0;
    int outlets = 0;
    int symmetry = 0;
    for (const BoundaryPatch& patch : detail::meshData(mesh).patches) {
        walls += patch.kind == PatchKind::Wall;
        inlets += patch.kind == PatchKind::Inlet;
        outlets += patch.kind == PatchKind::Outlet;
        symmetry += patch.kind == PatchKind::Symmetry;
    }
    require(
        walls == 2 && inlets == 1 && outlets == 1 && symmetry == 2,
        "native physical patch roles are incorrect");

    const Mesh vertices = readMeshFile("tests/data/babelsim_vertices.mesh");
    require(vertices.cellCount() == 1 && near(detail::meshData(vertices).cell_volumes[0], 1.0),
            "native explicit-vertex geometry is incorrect");

    const Mesh concave = readMeshFile("tests/data/babelsim_concave.mesh");
    require(concave.cellCount() == 1 && concave.faceCount() == 8 &&
                near(concave.cellVolume(0), 3.0) && concave.facePoints(0).size() == 6,
            "native variable polygon mesh was not reconstructed");

    const auto path = std::filesystem::path("build/mesh-token-test.mesh");
    std::filesystem::create_directories(path.parent_path());
    std::ifstream fixture("tests/data/babelsim_vertices.mesh");
    std::string data((std::istreambuf_iterator<char>(fixture)), {});
    const auto pos = data.find("0 0 0");
    require(pos != std::string::npos, "missing mesh coordinate fixture");
    std::ofstream(path) << data.substr(0, pos) << " +0.0e0\t0\r\n-0 " << data.substr(pos + 5);
    require(near(readMeshFile(path).cellVolume(0), 1.0), "mesh token wrapping changed values");
    for (const auto& invalid : {"1abc", "+-1", "nan", "inf", "1e9999"}) {
        std::ofstream(path) << data.substr(0, pos) << invalid << data.substr(pos + 1);
        bool rejected = false;
        try { (void)readMeshFile(path); }
        catch (const std::runtime_error& e) {
            rejected = std::string(e.what()).find("vertex x") != std::string::npos;
        }
        require(rejected, "invalid mesh number was not rejected by the reader");
    }
    std::filesystem::remove(path);

    std::cout << "mesh_file_test: cells=" << mesh.cellCount()
              << " patches=" << detail::meshData(mesh).patches.size() << '\n';
}
