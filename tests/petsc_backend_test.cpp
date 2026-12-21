#include "internal/compute_backend.h"
#include "internal/field_access.h"
#include "internal/mesh_access.h"
#include "backend/petsc_session.h"
#include "internal/backend_session.h"

#include "parallel/parallel.h"
#include "parallel/mpi_support.h"

#include "test_util.h"

#include <mpi.h>
#include <petscsys.h>
#include <petscoptions.h>

#include <cmath>
#include <iostream>
#include <vector>

using namespace babelsim;

namespace {

double exactValue(const Mesh& mesh, Index cell) {
    return 1.0 + 0.01 * static_cast<double>(detail::globalCellId(mesh, cell));
}

void assembleManufactured(ScalarDiscreteEquation& equation, double scale = 1.0) {
    const Mesh& mesh = *equation.mesh;
    std::fill(equation.diagonal.begin(), equation.diagonal.end(), 6.0);
    std::fill(equation.upper.begin(), equation.upper.end(), -1.0);
    std::fill(equation.lower.begin(), equation.lower.end(), -1.0);
    std::fill(equation.source.begin(), equation.source.end(), 0.0);
    for (Index cell : detail::meshData(mesh).owned_cells)
        equation.source[static_cast<std::size_t>(cell)] = 6.0 * exactValue(mesh, cell);
    for (Index face = 0; face < mesh.faceCount(); ++face) {
        const Index owner = mesh.owner(face);
        const Index neighbour = mesh.neighbour(face);
        if (neighbour == invalid_index) continue;
        if (detail::isOwned(mesh, owner))
            equation.source[static_cast<std::size_t>(owner)] -= exactValue(mesh, neighbour);
        if (detail::isOwned(mesh, neighbour))
            equation.source[static_cast<std::size_t>(neighbour)] -= exactValue(mesh, owner);
    }
    for (Index cell : detail::meshData(mesh).owned_cells)
        equation.source[static_cast<std::size_t>(cell)] *= scale;
}

void verifyField(const ScalarField& field, double scale, double tolerance) {
    for (Index cell = 0; cell < field.mesh().cellCount(); ++cell)
        require(std::abs(detail::fieldValues(field)[static_cast<std::size_t>(cell)] -
                         scale * exactValue(field.mesh(), cell)) <= tolerance,
                "PETSc field differs from manufactured solution");
}

void verifyHypreOptionsIsolation(const Mesh& mesh, const ParallelContext& parallel) {
    detail::ensurePetscSession();
    const char* key = "-pc_hypre_boomeramg_coarsen_type";
    char previous[256] = {};
    PetscBool existed = PETSC_FALSE;
    require(PetscOptionsGetString(nullptr, nullptr, key, previous, sizeof(previous), &existed) == 0,
            "cannot save global Hypre option");
    require(PetscOptionsSetValue(nullptr, key, "invalid-global-coarsening") == 0,
            "cannot set global Hypre option probe");

    auto backend = detail::makeComputeBackend(mesh, parallel);
    ScalarField field(mesh, FieldLocation::Cell, "isolatedOptions");
    ScalarDiscreteEquation equation(mesh);
    equation.numerical_identity = "isolatedOptions";
    assembleManufactured(equation);
    LinearSolverConfig config;
    config.solver = LinearSolverType::ConjugateGradient;
    config.absolute_tolerance = 1e-13;
    config.relative_tolerance = 1e-12;
    config.max_iterations = 200;
    // Switching away and back also exercises destruction of the Hypre PC
    // after its temporary options database has already gone out of scope.
    for (auto solver : {LinearSolverType::ConjugateGradient,
                        LinearSolverType::BiCGSTAB, LinearSolverType::GMRES,
                        LinearSolverType::FGMRES}) {
        config.solver = solver;
        for (auto pc : {PreconditionerType::Hypre, PreconditionerType::Jacobi,
                        PreconditionerType::Hypre}) {
            config.preconditioner = pc;
            require(backend->solve(equation, field, config).converged(),
                    "typed PC configuration read unrelated global options");
            verifyField(field, 1.0, 5e-11);
        }
    }
    char current[256] = {};
    PetscBool present = PETSC_FALSE;
    require(PetscOptionsGetString(nullptr, nullptr, key, current, sizeof(current), &present) == 0 &&
                present && std::string(current) == "invalid-global-coarsening",
            "equation PC configuration changed the global options database");
    require((existed ? PetscOptionsSetValue(nullptr, key, previous)
                     : PetscOptionsClearValue(nullptr, key)) == 0,
            "cannot restore global Hypre option");
}

void verifyWarmResidualScale(const Mesh& mesh, const ParallelContext& parallel) {
    auto backend = detail::makeComputeBackend(mesh, parallel);
    ScalarField field(mesh, FieldLocation::Cell, "warmScale");
    ScalarDiscreteEquation equation(mesh);
    LinearSolverConfig config;
    config.solver = LinearSolverType::ConjugateGradient;
    config.preconditioner = PreconditionerType::BlockJacobi;
    config.warm_start = true;
    config.relative_tolerance = 1e-12;
    config.absolute_tolerance = 1e-28;
    // Exercise both branches of max(||b||, ||r0||), including changes in
    // scale and repeated split reductions on the same communicator.
    for (double scale : {1e-12, 1.0, 1e12}) {
        assembleManufactured(equation, scale);
        double local_squared = 0.0;
        for (Index cell : detail::meshData(mesh).owned_cells)
            local_squared += equation.source[cell] * equation.source[cell];
        double global_squared = 0.0;
        parallel.sum(&local_squared, &global_squared, 1);
        const double rhs_norm = std::sqrt(global_squared);
        for (double factor : {0.5, 20.0}) {
            for (Index cell = 0; cell < mesh.cellCount(); ++cell)
                detail::fieldData(field)[cell] = factor * scale * exactValue(mesh, cell);
            const auto result = backend->solve(equation, field, config);
            const double expected_initial = std::abs(1.0 - factor) * rhs_norm;
            if (std::abs(result.initial_residual / expected_initial - 1.0) >= 1e-12)
                std::cerr << "warm scale=" << scale << " factor=" << factor
                          << " initial=" << result.initial_residual
                          << " expected=" << expected_initial << '\n';
            require(result.converged(), "warm residual scaling solve failed");
            require(std::abs(result.initial_residual / expected_initial - 1.0) < 1e-12,
                    "warm initial norm differs from independently known residual");
            require(result.final_residual <= std::max(config.absolute_tolerance,
                        config.relative_tolerance * std::max(rhs_norm, expected_initial)),
                    "warm solve violated original true residual target");
            verifyField(field, scale, scale * 1e-9);
        }
    }
}

void verifyPreconditionerReuse(const Mesh& mesh, const ParallelContext& parallel) {
    // Independently known solutions for changed operators, including a change
    // confined to one rank. PC reuse must never suppress an update of A.
    for (const auto pc : {PreconditionerType::BlockJacobi, PreconditionerType::Hypre,
                          PreconditionerType::GAMG}) {
        auto backend = detail::makeComputeBackend(mesh, parallel);
        ScalarField field(mesh, FieldLocation::Cell, "lagged");
        ScalarDiscreteEquation equation(mesh);
        equation.numerical_identity = "lagged";
        LinearSolverConfig config;
        config.solver = LinearSolverType::ConjugateGradient;
        config.preconditioner = pc;
        config.absolute_tolerance = 1e-13;
        config.relative_tolerance = 1e-12;
        config.max_iterations = 200;
        config.preconditioner_rebuild_interval = 3;
        for (int version = 0; version < 7; ++version) {
            assembleManufactured(equation);
            const double factor = 1.0 + 0.01 * version;
            for (auto* values : {&equation.diagonal, &equation.upper,
                                 &equation.lower, &equation.source})
                for (double& value : *values) value *= factor;
            const auto result = backend->solve(equation, field, config);
            require(result.converged(), "lagged PC did not solve the current operator");
            verifyField(field, 1.0, 5e-11);
        }
        auto counters = backend->performance();
        require(counters.matrix_value_updates == 7 && counters.preconditioner_setups == 3,
                "PC rebuild interval did not retain the current matrix updates");
        require(counters.preconditioner_reuses == 4 && counters.preconditioner_retries == 0,
                "ordinary PC reuse accounting is incorrect");
        // Warm-start from an exact solution; configuration changes must invalidate
        // the old setup even though matrix values and the RHS are unchanged.
        config.warm_start = true;
        const auto warm = backend->solve(equation, field, config);
        require(warm.converged() && warm.iterations == 0,
                "warm-start true initial residual was replaced by the RHS norm");
        require(warm.initial_residual < 1e-10, "warm start did not measure b-A*x0");
        if (parallel.rank == 0) {
            for (Index cell : detail::meshData(mesh).owned_cells) {
                equation.diagonal[cell] += 0.1;
                equation.source[cell] += 0.1 * exactValue(mesh, cell);
            }
        }
        require(backend->solve(equation, field, config).converged(),
                "rank-local matrix change was not handled collectively");
        verifyField(field, 1.0, 5e-11);

        // Multiple RHS on an unchanged A keep its PC. Once A changes, their
        // accumulated work requests a fresh PC before another RHS batch.
        backend = detail::makeComputeBackend(mesh, parallel);
        config.warm_start = false;
        for (int rhs = 1; rhs <= 5; ++rhs) {
            assembleManufactured(equation, static_cast<double>(rhs));
            require(backend->solve(equation, field, config).converged(),
                    "unchanged-matrix RHS batch failed");
            verifyField(field, static_cast<double>(rhs), 3e-10);
        }
        require(backend->performance().preconditioner_setups == 1 &&
                backend->performance().matrix_value_updates == 1,
                "RHS work budget rebuilt an unchanged matrix's PC");
        assembleManufactured(equation, 6.0);
        if (parallel.rank == 0) {
            for (Index cell : detail::meshData(mesh).owned_cells) {
                equation.diagonal[cell] += 0.1;
                equation.source[cell] += 0.6 * exactValue(mesh, cell);
            }
        }
        require(backend->solve(equation, field, config).converged(),
                "changed matrix after RHS batch failed");
        verifyField(field, 6.0, 4e-10);
        require(backend->performance().preconditioner_setups == 2 &&
                backend->performance().matrix_value_updates == 2 &&
                backend->performance().preconditioner_reuses == 0,
                "RHS work budget did not refresh collectively after A changed");

    }

    auto backend = detail::makeComputeBackend(mesh, parallel);
    ScalarField field(mesh, FieldLocation::Cell, "retry");
    ScalarDiscreteEquation equation(mesh);
    equation.numerical_identity = "retry";
    LinearSolverConfig config;
    config.solver = LinearSolverType::ConjugateGradient;
    config.preconditioner = PreconditionerType::Jacobi;
    config.absolute_tolerance = 1e-13;
    config.relative_tolerance = 1e-12;
    config.max_iterations = 2;
    config.preconditioner_rebuild_interval = 8;
    for (Index cell : detail::meshData(mesh).owned_cells) {
        equation.diagonal[cell] = 2.0;
        equation.source[cell] = 2.0 * exactValue(mesh, cell);
    }
    require(backend->solve(equation, field, config).converged(), "fresh Jacobi solve failed");
    if (parallel.rank == 0) {
        for (Index cell : detail::meshData(mesh).owned_cells) {
            equation.diagonal[cell] = 3.0 + detail::globalCellId(mesh, cell);
            equation.source[cell] = equation.diagonal[cell] * exactValue(mesh, cell);
        }
    }
    const auto recovered = backend->solve(equation, field, config);
    require(recovered.converged(), "failed stale PC was not rebuilt and retried");
    verifyField(field, 1.0, 5e-11);
    const auto counters = backend->performance();
    require(counters.preconditioner_retries == 1 && counters.preconditioner_setups == 2 &&
            counters.true_residual_checks == 3,
            "PC retry did not retain both attempts and the rebuild in metrics");
    require(recovered.iterations == 3, "PC retry lost the failed attempt's iterations");

    // A successful but more expensive lagged solve must request a new PC on
    // the next RHS, even without another matrix update.
    backend = detail::makeComputeBackend(mesh, parallel);
    config.max_iterations = 200;
    for (Index cell : detail::meshData(mesh).owned_cells) {
        equation.diagonal[cell] = 2.0;
        equation.source[cell] = 2.0 * exactValue(mesh, cell);
    }
    require(backend->solve(equation, field, config).iterations == 1,
            "fresh diagonal solve should require one CG iteration");
    if (parallel.rank == 0) {
        for (Index cell : detail::meshData(mesh).owned_cells) {
            equation.diagonal[cell] = 3.0 + detail::globalCellId(mesh, cell);
            equation.source[cell] = equation.diagonal[cell] * exactValue(mesh, cell);
        }
    }
    const auto growing = backend->solve(equation, field, config);
    require(growing.converged() && growing.iterations > 2,
            "iteration growth probe did not exercise a deteriorated PC");
    const auto refreshed = backend->solve(equation, field, config);
    require(refreshed.converged() && refreshed.iterations == 1,
            "iteration growth failed to rebuild before the next unchanged-matrix RHS");
    require(backend->performance().preconditioner_setups == 2 &&
            backend->performance().preconditioner_retries == 0 &&
            backend->performance().matrix_value_updates == 2,
            "adaptive rebuild accounting is incorrect");
    verifyField(field, 1.0, 5e-11);
}

}  // namespace

int main(int argc, char** argv) {
    int initialized = 0;
    detail::checkMpi(MPI_Initialized(&initialized), "MPI_Initialized");
    const bool owns_mpi = initialized == 0;
    if (owns_mpi) detail::checkMpi(MPI_Init(&argc, &argv), "MPI_Init");
    try {
        const ParallelContext parallel = ParallelContext::world();
        const Mesh global = makeHexBox({4, 2, 2}, {0, 0, 0}, {1, 1, 1});
        const Mesh mesh = parallel.size == 1 ? global : decompose(global, parallel, 3);
        verifyHypreOptionsIsolation(mesh, parallel);
        verifyPreconditionerReuse(mesh, parallel);
        verifyWarmResidualScale(mesh, parallel);
        auto backend = detail::makeComputeBackend(mesh, parallel);

        // Only one owner changes its values after all ranks cache a valid halo.
        // Every rank must still participate in the next synchronization.
        ScalarField asymmetric(mesh, FieldLocation::Cell, "asymmetric");
        asymmetric.fill(0.0);
        backend->synchronize(asymmetric);
        if (parallel.rank == 0) {
            double* values = detail::fieldData(asymmetric);
            for (Index cell : detail::meshData(mesh).owned_cells) values[cell] = 7.0;
        }
        backend->synchronize(asymmetric);
        for (Index cell = 0; cell < mesh.cellCount(); ++cell)
            require(detail::fieldValues(asymmetric)[cell] ==
                        (detail::cellOwnerRank(mesh, cell) == 0 ? 7.0 : 0.0),
                    "rank-local update did not reach cached ghost values");
        const auto cached = backend->performance().halo_exchanges;
        backend->synchronize(asymmetric);
        require(backend->performance().halo_exchanges == cached,
                "globally valid halo was exchanged redundantly");

        LinearSolverConfig config;
        config.solver = LinearSolverType::ConjugateGradient;
        config.preconditioner = PreconditionerType::BlockJacobi;
        config.absolute_tolerance = 1e-13;
        config.relative_tolerance = 1e-12;
        config.max_iterations = 200;

        ScalarField scalar(mesh, FieldLocation::Cell, "petscScalar");
        ScalarDiscreteEquation scalar_equation(mesh);
        scalar_equation.numerical_identity = "petscScalarEquation";
        assembleManufactured(scalar_equation);
        SolveResult scalar_first = backend->solve(scalar_equation, scalar, config);
        require(scalar_first.converged(), "PETSc scalar manufactured solve did not converge");
        backend->synchronize(scalar);
        verifyField(scalar, 1.0, 2e-11);

        assembleManufactured(scalar_equation, 2.0);
        SolveResult scalar_rhs_only = backend->solve(scalar_equation, scalar, config);
        require(scalar_rhs_only.converged(), "PETSc scalar RHS-only solve did not converge");
        backend->synchronize(scalar);
        verifyField(scalar, 2.0, 4e-11);

        VectorField vector(mesh, FieldLocation::Cell, "petscVector");
        VectorDiscreteEquation vector_equation(mesh);
        vector_equation.numerical_identity = "petscVectorEquation";
        std::fill(vector_equation.diagonal.begin(), vector_equation.diagonal.end(), 6.0);
        std::fill(vector_equation.upper.begin(), vector_equation.upper.end(), -1.0);
        std::fill(vector_equation.lower.begin(), vector_equation.lower.end(), -1.0);
        for (Index cell : detail::meshData(mesh).owned_cells) {
            const double base = exactValue(mesh, cell);
            vector_equation.source[static_cast<std::size_t>(cell)] = {6.0 * base, -12.0 * base, 3.0 * base};
        }
        for (Index face = 0; face < mesh.faceCount(); ++face) {
            const Index owner = mesh.owner(face);
            const Index neighbour = mesh.neighbour(face);
            if (neighbour == invalid_index) continue;
            for (int endpoint = 0; endpoint < 2; ++endpoint) {
                const Index row = endpoint == 0 ? owner : neighbour;
                const Index column = endpoint == 0 ? neighbour : owner;
                if (!detail::isOwned(mesh, row)) continue;
                const double base = exactValue(mesh, column);
                Vec3& source = vector_equation.source[static_cast<std::size_t>(row)];
                source.x -= base;
                source.y += 2.0 * base;
                source.z -= 0.5 * base;
            }
        }
        const auto vector_results = backend->solve(vector_equation, vector, config);
        for (const SolveResult& result : vector_results) {
            if (!result.converged())
                std::cerr << "vector solve status=" << static_cast<int>(result.status)
                          << " iterations=" << result.iterations
                          << " initial=" << result.initial_residual
                          << " final=" << result.final_residual
                          << " relative=" << result.relative_residual << '\n';
            require(result.converged(), "PETSc vector component did not converge");
        }
        backend->synchronize(vector);
        for (Index cell = 0; cell < mesh.cellCount(); ++cell) {
            const double base = exactValue(mesh, cell);
            const Vec3& actual = detail::fieldValues(vector)[static_cast<std::size_t>(cell)];
            require(std::abs(actual.x - base) < 2e-11, "PETSc x component is inaccurate");
            require(std::abs(actual.y + 2.0 * base) < 4e-11, "PETSc y component is inaccurate");
            require(std::abs(actual.z - 0.5 * base) < 1e-11, "PETSc z component is inaccurate");
        }

        std::unique_ptr<detail::ComputeBackend> split_backend;
        if (parallel.size == 1) {
            // Two triangular subfaces connect the same cell pair. The COO
            // pattern therefore contains repeated coordinates whose values
            // must be summed by PETSc without losing either face contribution.
            const Mesh split_mesh = makeSplitInterfaceMesh();
            split_backend = detail::makeComputeBackend(split_mesh, parallel);
            ScalarField split_field(split_mesh, FieldLocation::Cell, "splitInterface");
            ScalarDiscreteEquation split_equation(split_mesh);
            split_equation.numerical_identity = "splitInterfaceEquation";
            std::fill(split_equation.diagonal.begin(), split_equation.diagonal.end(), 2.0);
            std::fill(split_equation.upper.begin(), split_equation.upper.end(), -0.5);
            std::fill(split_equation.lower.begin(), split_equation.lower.end(), -0.5);
            for (Index cell : detail::meshData(split_mesh).owned_cells)
                split_equation.source[static_cast<std::size_t>(cell)] = 2.0 * exactValue(split_mesh, cell);
            for (Index face = 0; face < split_mesh.faceCount(); ++face) {
                const Index owner = split_mesh.owner(face);
                const Index neighbour = split_mesh.neighbour(face);
                if (neighbour == invalid_index) continue;
                split_equation.source[static_cast<std::size_t>(owner)] -= 0.5 * exactValue(split_mesh, neighbour);
                split_equation.source[static_cast<std::size_t>(neighbour)] -= 0.5 * exactValue(split_mesh, owner);
            }
            require(split_backend->solve(split_equation, split_field, config).converged(),
                    "PETSc repeated-COO interface solve did not converge");
            for (Index cell = 0; cell < split_mesh.cellCount(); ++cell)
                require(std::abs(detail::fieldValues(split_field)[static_cast<std::size_t>(cell)] -
                                 exactValue(split_mesh, cell)) < 1e-12,
                        "PETSc repeated-COO interface lost a face contribution");
        }

        if (parallel.distributed()) {
            // One disconnected cube per rank: a valid partition with zero
            // communication neighbours still participates in collective solves.
            Mesh isolated = makeHexBox({1, 1, 1}, {0, 0, 0}, {1, 1, 1});
            std::vector<Index> face_ids(static_cast<std::size_t>(isolated.faceCount()));
            for (Index face = 0; face < isolated.faceCount(); ++face)
                face_ids[face] = parallel.rank * isolated.faceCount() + face;
            detail::MeshAccess::setPartition(isolated, parallel.size, parallel.size*isolated.faceCount(), 3,
                {parallel.rank}, {parallel.rank}, {0}, std::move(face_ids),
                std::vector<Index>(static_cast<std::size_t>(isolated.faceCount()), parallel.rank),
                parallel.rank);
            auto isolated_backend = detail::makeComputeBackend(isolated, parallel);
            ScalarField isolated_field(isolated, FieldLocation::Cell, "isolated");
            ScalarDiscreteEquation isolated_equation(isolated);
            isolated_equation.diagonal[0] = 2.0;
            isolated_equation.source[0] = 2.0 * (parallel.rank + 1.0);
            require(isolated_backend->solve(isolated_equation, isolated_field, config).converged(),
                    "zero-neighbour partition failed to solve");
            require(std::abs(detail::fieldValues(isolated_field)[0] - (parallel.rank + 1.0)) < 1e-12,
                    "zero-neighbour partition solution is incorrect");
            require(isolated_backend->performance().halo_bytes == 0,
                    "zero-neighbour partition transferred halo values");
        }

        const PerformanceCounters counters = backend->performance();
        require(counters.matrix_pattern_builds == 2, "PETSc did not retain one system per equation");
        require(counters.matrix_value_updates == 2, "PETSc matrix update count is incorrect");
        require(counters.rhs_only_solves == 1, "PETSc did not detect the unchanged scalar matrix");
        require(counters.true_residual_checks == 5, "PETSc true residual checks were not recorded");
        require(counters.equation_systems.size() == 2,
                "PETSc per-equation performance snapshots are missing");
        if (parallel.rank == 0)
            std::cout << "petsc_backend_test: ranks=" << parallel.size
                      << " owned=" << detail::ownedCellCount(mesh)
                      << " iterations=" << counters.krylov_iterations << '\n';
        backend.reset();
        split_backend.reset();
        detail::finalizeBackendSession();
    } catch (const std::exception& error) {
        std::cerr << "petsc_backend_test: " << error.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    if (owns_mpi) detail::checkMpi(MPI_Finalize(), "MPI_Finalize");
}
