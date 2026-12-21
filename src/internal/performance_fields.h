#pragma once

#include "babelsim/solver_control.h"

#include <array>

namespace babelsim::detail {
template <class T>
struct PerformanceMember {
    const char* name;
    T PerformanceCounters::*member;
};
inline constexpr auto performance_counters = std::array{
    PerformanceMember<std::uint64_t>{"linearSolves", &PerformanceCounters::linear_solves},
    PerformanceMember<std::uint64_t>{"krylovIterations", &PerformanceCounters::krylov_iterations},
    PerformanceMember<std::uint64_t>{"sparseMatvecs", &PerformanceCounters::sparse_matvecs},
    PerformanceMember<std::uint64_t>{"haloExchanges", &PerformanceCounters::halo_exchanges},
    PerformanceMember<std::uint64_t>{"haloBytes", &PerformanceCounters::halo_bytes},
    PerformanceMember<std::uint64_t>{"globalReductions", &PerformanceCounters::global_reductions},
    PerformanceMember<std::uint64_t>{"equationAssemblies",
                                     &PerformanceCounters::equation_assemblies},
    PerformanceMember<std::uint64_t>{"preconditionerSetups",
                                     &PerformanceCounters::preconditioner_setups},
    PerformanceMember<std::uint64_t>{"preconditionerApplications",
                                     &PerformanceCounters::preconditioner_applications},
    PerformanceMember<std::uint64_t>{"outputWrites", &PerformanceCounters::output_writes},
    PerformanceMember<std::uint64_t>{"matrixPatternBuilds",
                                     &PerformanceCounters::matrix_pattern_builds},
    PerformanceMember<std::uint64_t>{"matrixValueUpdates",
                                     &PerformanceCounters::matrix_value_updates},
    PerformanceMember<std::uint64_t>{"rhsOnlySolves", &PerformanceCounters::rhs_only_solves},
    PerformanceMember<std::uint64_t>{"trueResidualChecks",
                                     &PerformanceCounters::true_residual_checks},
    PerformanceMember<std::uint64_t>{"preconditionerReuses",
                                     &PerformanceCounters::preconditioner_reuses},
    PerformanceMember<std::uint64_t>{"preconditionerRetries",
                                     &PerformanceCounters::preconditioner_retries}};
inline constexpr auto performance_timers = std::array{
    PerformanceMember<double>{"elapsedSeconds", &PerformanceCounters::elapsed_seconds},
    PerformanceMember<double>{"assemblySeconds", &PerformanceCounters::assembly_seconds},
    PerformanceMember<double>{"preconditionerSeconds",
                              &PerformanceCounters::preconditioner_seconds},
    PerformanceMember<double>{"preconditionerApplySeconds",
                              &PerformanceCounters::preconditioner_apply_seconds},
    PerformanceMember<double>{"linearSolveSeconds", &PerformanceCounters::linear_solve_seconds},
    PerformanceMember<double>{"sparseMatvecSeconds", &PerformanceCounters::sparse_matvec_seconds},
    PerformanceMember<double>{"haloSeconds", &PerformanceCounters::halo_seconds},
    PerformanceMember<double>{"globalReductionSeconds",
                              &PerformanceCounters::global_reduction_seconds},
    PerformanceMember<double>{"outputSeconds", &PerformanceCounters::output_seconds},
    PerformanceMember<double>{"matrixUpdateSeconds", &PerformanceCounters::matrix_update_seconds},
    PerformanceMember<double>{"rhsSeconds", &PerformanceCounters::rhs_seconds},
    PerformanceMember<double>{"residualCheckSeconds", &PerformanceCounters::residual_check_seconds},
    PerformanceMember<double>{"patternBuildSeconds", &PerformanceCounters::pattern_build_seconds}};
} // namespace babelsim::detail
