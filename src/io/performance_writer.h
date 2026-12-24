#pragma once

#include "babelsim/mesh.h"
#include "babelsim/solver_control.h"

#include <filesystem>

namespace babelsim {
struct ParallelContext;
}

namespace babelsim::io {
struct PerformanceReport {
    SolveStatus status;
    MeshPartitionInfo partition;
    PerformanceCounters counters;
    PerformanceCounters local;
    double mpi_init_seconds;
    double case_setup_seconds;
    double solver_seconds;
    double application_seconds;
};

void writePerformance(const std::filesystem::path&, const ParallelContext&,
                      const PerformanceReport&);
} // namespace babelsim::io
