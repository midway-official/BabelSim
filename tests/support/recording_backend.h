#pragma once

#include "babelsim/solver_control.h"

struct RecordingStats {
    babelsim::LinearSolverConfig selected;
    int configured_solves = 0;
    int scalar_solves = 0;
    int vector_solves = 0;
    int synchronizations = 0;
};

extern RecordingStats* recording;
