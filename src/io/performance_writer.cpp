#include "performance_writer.h"
#include "internal/performance_fields.h"
#include "io/parallel_writer.h"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace babelsim::io {
namespace {
void writeCounters(std::ostream& output, const PerformanceCounters& counters, const char* indent) {
    bool first = true;
    const auto write = [&](const auto& field) {
        if (!first)
            output << ",\n";
        first = false;
        output << indent << '"' << field.name << "\": " << counters.*field.member;
    };
    for (auto field : detail::performance_counters)
        write(field);
    for (auto field : detail::performance_timers)
        write(field);
}
} // namespace

static const char* statusName(SolveStatus status) {
    switch (status) {
    case SolveStatus::Converged:
        return "converged";
    case SolveStatus::MaxIterations:
        return "maxIterations";
    case SolveStatus::NumericalFailure:
        return "numericalFailure";
    }
    return "unknown";
}

void writePerformance(const std::filesystem::path& directory, const ParallelContext& parallel,
                      const PerformanceReport& report) {
    ensureOutputDirectory(directory, parallel);
    const auto& counters = report.counters;
    const auto& local = report.local;
    const auto& partition = report.partition;
    const double solver_compute_seconds =
        std::max(0.0, report.solver_seconds - local.output_seconds);
    std::ostringstream name;
    name << "rank-" << std::setw(4) << std::setfill('0') << parallel.rank << ".json";
    std::ofstream output(directory / name.str());
    if (!output)
        throw std::runtime_error("cannot write performance report");
    output << std::setprecision(17) << "{\n  \"rank\": " << parallel.rank
           << ",\n  \"ranks\": " << parallel.size << ",\n  \"status\": \""
           << statusName(report.status) << "\""
           << ",\n  \"mpiInitSeconds\": " << report.mpi_init_seconds
           << ",\n  \"caseSetupSeconds\": " << report.case_setup_seconds
           << ",\n  \"solverSeconds\": " << report.solver_seconds
           << ",\n  \"solverComputeSeconds\": " << solver_compute_seconds
           << ",\n  \"iterationComputeSeconds\": " << local.iteration_compute_seconds
           << ",\n  \"reportedIterationIntervals\": " << local.reported_iteration_intervals
           << ",\n  \"applicationSeconds\": " << report.application_seconds
           << ",\n  \"partition\": {"
           << "\n    \"globalCells\": " << partition.global_cells
           << ",\n    \"localCells\": " << partition.local_cells
           << ",\n    \"ownedCells\": " << partition.owned_cells
           << ",\n    \"ghostCells\": " << partition.ghost_cells
           << ",\n    \"localFaces\": " << partition.local_faces
           << ",\n    \"ownedFaces\": " << partition.owned_faces
           << ",\n    \"communicationFaces\": " << partition.communication_faces
           << ",\n    \"neighbourRanks\": " << partition.neighbour_ranks << "\n  }"
           << ",\n";
    writeCounters(output, counters, "  ");
    output << ",\n  \"local\": {\n";
    writeCounters(output, local, "    ");
    output << ",\n    \"equationSystems\": [";

    for (std::size_t index = 0; index < local.equation_systems.size(); ++index) {
        const auto& equation = local.equation_systems[index];
        if (index != 0)
            output << ',';
        output << "\n      {\"identity\": \"" << equation.identity << "\", \"kspType\": \""
               << equation.ksp_type << "\", \"pcType\": \"" << equation.pc_type
               << "\", \"lastStatus\": \"" << equation.last_status
               << "\", \"matrixPatternBuilds\": " << equation.matrix_pattern_builds
               << ", \"matrixValueUpdates\": " << equation.matrix_value_updates
               << ", \"rhsOnlySolves\": " << equation.rhs_only_solves
               << ", \"linearSolves\": " << equation.linear_solves
               << ", \"krylovIterations\": " << equation.krylov_iterations
               << ", \"preconditionerSetups\": " << equation.preconditioner_setups
               << ", \"preconditionerReuses\": " << equation.preconditioner_reuses
               << ", \"preconditionerRetries\": " << equation.preconditioner_retries
               << ", \"trueResidualChecks\": " << equation.true_residual_checks
               << ", \"lastInitialResidual\": " << equation.last_initial_residual
               << ", \"lastFinalResidual\": " << equation.last_final_residual
               << ", \"lastRelativeResidual\": " << equation.last_relative_residual
               << ", \"patternBuildSeconds\": " << equation.pattern_build_seconds
               << ", \"matrixUpdateSeconds\": " << equation.matrix_update_seconds
               << ", \"preconditionerSeconds\": " << equation.preconditioner_seconds
               << ", \"rhsSeconds\": " << equation.rhs_seconds
               << ", \"solveSeconds\": " << equation.solve_seconds
               << ", \"residualCheckSeconds\": " << equation.residual_check_seconds << '}';
    }
    output << "\n    ]\n  }\n}\n";
    if (!output)
        throw std::runtime_error("cannot finish performance report");
}

} // namespace babelsim::io
