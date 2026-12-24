#include "runtime/runtime.h"
#include "parallel/mpi_support.h"
#include "parallel/parallel.h"
#include "discretization/operators.h"
#include "internal/field_access.h"
#include "internal/fvm_execution.h"
#include "internal/mesh_access.h"
#include "internal/backend_session.h"
#include "test_util.h"

#include <iostream>

using namespace babelsim;

namespace {
double magnitude(double value) { return std::abs(value); }
double magnitude(Vec3 value) { return norm(value); }
double difference(double a, double b) { return magnitude(a-b); }
double difference(Vec3 a, Vec3 b) { return magnitude(a-b); }
double difference(const Tensor3& a, const Tensor3& b) {
    return difference(a[0], b[0]) + difference(a[1], b[1]) + difference(a[2], b[2]);
}

// 测试维护接口故意破坏 ghost/重复面值，确保每个公开 math 操作独立履行同步契约。
template <typename T>
void poison(Field<T>& field) {
    const Mesh& mesh = field.mesh();
    // 维护入口的可写借用会使 halo 在所有 rank 上同时失效；随后只改实际存在的
    // ghost/重复面，避免 rank 间 validity 分支不一致造成 collective 失配。
    (void)detail::fieldData(field);
    if (field.location() == FieldLocation::Cell) {
        for (Index cell = 0; cell < mesh.cellCount(); ++cell)
            if (!detail::isOwned(mesh, cell)) detail::fieldData(field)[cell] = T{};
    } else {
        for (Index face = 0; face < mesh.faceCount(); ++face) {
            if (!detail::isOwned(mesh, mesh.owner(face))) detail::fieldData(field)[face] = T{};
        }
    }
}

template <typename T>
double compare(const Field<T>& local, const Field<T>& serial) {
    const Mesh& mesh = local.mesh();
    double error = 0.0;
    if (local.location() == FieldLocation::Cell) {
        for (Index cell = 0; cell < mesh.cellCount(); ++cell)
            error = std::max(error, difference(detail::fieldData(local)[cell],
                detail::fieldData(serial)[detail::globalCellId(mesh, cell)]));
    } else {
        for (Index face : detail::meshData(mesh).owned_faces) {
            bool found = false;
            for (Index other = 0; other < serial.mesh().faceCount(); ++other) {
                if (norm(mesh.faceCentre(face) - serial.mesh().faceCentre(other)) > 1e-12) continue;
                error = std::max(error, difference(detail::fieldData(local)[face], detail::fieldData(serial)[other]));
                found = true;
                break;
            }
            require(found, "serial face mapping missing");
        }
    }
    return error;
}

struct Fields {
    explicit Fields(const Mesh& mesh)
        : p(mesh, FieldLocation::Cell, "p"), k(mesh, FieldLocation::Cell, "k"),
          U(mesh, FieldLocation::Cell, "U"), gradP(mesh, FieldLocation::Cell),
          gradU(mesh, FieldLocation::Cell), phi(mesh, FieldLocation::Face),
          scalar(mesh, FieldLocation::Cell), vector(mesh, FieldLocation::Cell),
          faceScalar(mesh, FieldLocation::Face), faceVector(mesh, FieldLocation::Face) {
        gradU.useCalculatedBoundary();
        p.evaluate([](Vec3 x) { return 1 + 2*x.x*x.x - 0.7*x.y + 0.3*x.z; });
        k.evaluate([](Vec3 x) { return 2 + 0.2*x.x; });
        U.evaluate([](Vec3 x) { return Vec3{x.x + 0.3*x.y, -x.y + 0.1*x.z, 0.5*x.z}; });
        for (Index patch = 0; patch < mesh.patchCount(); ++patch) {
            if (mesh.patchKind(patch) == PatchKind::Processor) continue;
            if (detail::meshData(mesh).patches[patch].faces.empty()) continue;
            // Identical physical constraints on every partition, including curved patches.
            p.boundary(patch) = BoundaryCondition<double>::zeroGradient();
            k.boundary(patch) = BoundaryCondition<double>::zeroGradient();
            U.boundary(patch) = BoundaryCondition<Vec3>::zeroGradient();
        }
    }
    ScalarField p, k;
    VectorField U, gradP;
    TensorField gradU;
    ScalarField phi, scalar;
    VectorField vector;
    ScalarField faceScalar;
    VectorField faceVector;
};

// 两个运行阶段按同一操作序列记录/比较，串行参考在 MPI_Init 之前计算。
struct Answers {
    std::vector<ScalarField> scalars;
    std::vector<VectorField> vectors;
    std::vector<TensorField> tensors;
    std::size_t si = 0, vi = 0, ti = 0;
    double error = 0;
    void check(const ScalarField& value, bool record) {
        if (record) scalars.push_back(value); else error = std::max(error, compare(value, scalars.at(si++)));
    }
    void check(const VectorField& value, bool record) {
        if (record) vectors.push_back(value); else error = std::max(error, compare(value, vectors.at(vi++)));
    }
    void check(const TensorField& value, bool record) {
        if (record) tensors.push_back(value); else error = std::max(error, compare(value, tensors.at(ti++)));
    }
};

void exercise(Fields& f, Answers& answers, bool record, const OperatorOptions& options) {
    const auto check = [&](const auto& field) { answers.check(field, record); };
    poison(f.p); math::evaluate(math::grad(f.p, options), f.gradP); check(f.gradP);
    poison(f.U); math::evaluate(math::grad(f.U, options), f.gradU); check(f.gradU);
    poison(f.U); math::evaluate(math::flux(f.U, options), f.phi); check(f.phi);
    poison(f.phi); math::evaluate(math::div(f.phi), f.scalar); check(f.scalar);
    poison(f.U); math::evaluate(math::div(f.U, options), f.scalar); check(f.scalar);
    poison(f.p); math::evaluate(math::interpolate(f.p, options), f.faceScalar); check(f.faceScalar);
    poison(f.U); math::evaluate(math::interpolate(f.U, options), f.faceVector); check(f.faceVector);
    poison(f.p); poison(f.gradP);
    math::evaluate(math::reconstruct(f.p, f.gradP), f.faceScalar); check(f.faceScalar);
    poison(f.U); poison(f.gradU);
    math::evaluate(math::reconstruct(f.U, f.gradU), f.faceVector); check(f.faceVector);
    poison(f.phi); poison(f.p); math::evaluate(math::div(f.phi, f.p, options), f.scalar); check(f.scalar);
    poison(f.phi); poison(f.U); math::evaluate(math::div(f.phi, f.U, options), f.vector); check(f.vector);
    poison(f.p); math::evaluate(math::laplacian(f.p, options), f.scalar); check(f.scalar);
    poison(f.p); poison(f.k); math::evaluate(math::laplacian(f.k, f.p, options), f.scalar); check(f.scalar);
    poison(f.p); poison(f.k); math::evaluate(math::flux(f.k, f.p, options), f.faceScalar); check(f.faceScalar);
    poison(f.p); math::evaluate(math::normalGradient(f.p, options), f.faceScalar); check(f.faceScalar);
    f.vector.fill({1, 2, 3}); poison(f.k); poison(f.p);
    math::subtract(f.k, math::grad(f.p, options), f.vector); check(f.vector);
    f.faceScalar.fill(3); poison(f.k); poison(f.p);
    math::subtract(math::flux(f.k, f.p, options), f.faceScalar); check(f.faceScalar);

    poison(f.faceVector);
    math::evaluate(math::flux(f.faceVector, options), f.phi); check(f.phi);
    f.phi.fill(3); poison(f.phi); poison(f.faceVector);
    math::add(math::flux(f.faceVector, options), f.phi); check(f.phi);
    f.phi.fill(3); poison(f.phi); poison(f.faceVector);
    math::add(math::flux(f.faceVector, options), f.phi, math::FaceRegion::Interior); check(f.phi);
    // 给定梯度有意不等于 grad(p)，确保执行层确实使用传入的重构量。
    f.gradP.fill({0.7, -0.2, 0.4});
    f.faceScalar.evaluate([](Vec3 x) { return 1.7 + 0.1*x.x; });
    poison(f.faceScalar); poison(f.p); poison(f.gradP); poison(f.phi);
    math::subtract(math::flux(f.faceScalar, f.p, f.gradP, options),
                  f.phi, math::FaceRegion::Interior); check(f.phi);
    // 与原 Rhie--Chow 逐面数学式直接对照，尤其检查分区界面与物理边界的区别。
    const Mesh& mesh = f.p.mesh();
    for (Index face : detail::meshData(mesh).owned_faces) {
        double expected = 3.0;
        if (detail::meshData(mesh).face_neighbour[face] != invalid_index)
            expected += dot(detail::fieldData(f.faceVector)[face], mesh.faceAreaVector(face)) -
                detail::fieldData(f.faceScalar)[face] * integratedNormalGradient(
                    f.p, f.gradP, face, *options.diffusion);
        require(near(detail::fieldData(f.phi)[face], expected, 1e-12), "composed flux differs from the original face formula");
    }
    poison(f.faceScalar); poison(f.p); poison(f.gradP);
    math::evaluate(math::flux(f.faceScalar, f.p, f.gradP, options), f.phi); check(f.phi);
    poison(f.gradU); math::evaluate(math::div(f.gradU, options), f.vector); check(f.vector);
}
}  // 匿名命名空间

int main(int argc, char* argv[]) {
    // 非仿射三维扭曲网格、非线性场和组合梯度覆盖三层 halo 依赖。
    std::vector<Vec3> points;
    for (int k = 0; k <= 3; ++k)
        for (int j = 0; j <= 4; ++j)
            for (int i = 0; i <= 16; ++i) {
                const double x = i/16.0, y = j/4.0, z = k/3.0;
                points.push_back({x+0.2*y+0.05*x*y, y+0.15*z+0.03*y*z, z+0.1*x});
            }
    const Mesh global = makeHexFromVertices({16, 4, 3}, std::move(points));
    Answers answers;
    {
    // Keep one serial Runtime alive for the entire oracle pass. PETSc may
    // initialize MPI on first use; creating another Runtime on the replicated
    // full mesh afterward would then mistake it for a distributed partition.
    RunTime serial_time = RunTime::forMesh(global);
    for (GradientMethod gradient : {GradientMethod::LeastSquares, GradientMethod::GreenGauss})
    for (DiffusionMethod method : {DiffusionMethod::Orthogonal, DiffusionMethod::Corrected,
                                   DiffusionMethod::LimitedCorrected}) {
        OperatorOptions options;
        options.interpolation = InterpolationMethod::Corrected;
        options.gradient = gradient;
        options.convection = ConvectionMethod::Upwind;
        options.diffusion = method;
        Fields serial(global);
        exercise(serial, answers, true, options);
    }
    }
    int initialized = 0;
    detail::checkMpi(MPI_Initialized(&initialized), "MPI_Initialized");
    if (!initialized) detail::checkMpi(MPI_Init(&argc, &argv), "MPI_Init");
    try {
        const ParallelContext parallel = ParallelContext::world();
        const Mesh local = decompose(global, parallel, argc > 1 ? std::stoi(argv[1]) : 3);
        for (GradientMethod gradient : {GradientMethod::LeastSquares, GradientMethod::GreenGauss})
        for (DiffusionMethod method : {DiffusionMethod::Orthogonal, DiffusionMethod::Corrected,
                                       DiffusionMethod::LimitedCorrected}) {
            OperatorOptions options;
            options.interpolation = InterpolationMethod::Corrected;
            options.gradient = gradient;
            options.convection = ConvectionMethod::Upwind;
            options.diffusion = method;
            RunTime time = RunTime::forMesh(local);
            Fields fields(local);
            exercise(fields, answers, false, options);
            const double normP = math::normL2(fields.p), normK = math::normL2(fields.k);
            const double normU = math::normL2(fields.U);
            poison(fields.p); poison(fields.k); poison(fields.U);
            const auto normBefore = detail::execution().performance();
            const auto scalarNorms = math::normsL2({fields.p, fields.k});
            const auto vectorNorms = math::normsL2({fields.U});
            const auto normAfter = detail::execution().performance();
            require(near(scalarNorms[0], normP, 1e-11) && near(scalarNorms[1], normK, 1e-11)
                && near(vectorNorms[0], normU, 1e-11), "batched norm included poisoned ghosts");
            require(normAfter.global_reductions - normBefore.global_reductions == 2
                && normAfter.halo_exchanges == normBefore.halo_exchanges,
                "each norm batch must use one reduction and no halo exchange");
            const PerformanceCounters before = detail::execution().performance();
            poison(fields.p);
            math::evaluate(math::grad(fields.p, options), fields.gradP);
            const PerformanceCounters first = detail::execution().performance();
            math::evaluate(math::grad(fields.p, options), fields.gradP);
            const PerformanceCounters second = detail::execution().performance();
            if (parallel.distributed()) {
                require(first.halo_exchanges > before.halo_exchanges,
                        "invalid input did not trigger halo synchronization");
                require(second.halo_exchanges - first.halo_exchanges == 1,
                        "valid input was synchronized redundantly");
            }
        }
        double maximum = 0;
        parallel.maximum(&answers.error, &maximum, 1);
        require(maximum < 1e-9, "public math synchronization differs from serial oracle");
        if (parallel.rank == 0) std::cout << "parallel_math_test: 23 operations x 3 diffusion x 2 gradient methods, poisoned halos, maxError=" << maximum << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        detail::checkMpi(MPI_Abort(MPI_COMM_WORLD, 1), "MPI_Abort");
    }
    detail::finalizeBackendSession();
    int finalized = 0;
    detail::checkMpi(MPI_Finalized(&finalized), "MPI_Finalized");
    if (!finalized) detail::checkMpi(MPI_Finalize(), "MPI_Finalize");
}
