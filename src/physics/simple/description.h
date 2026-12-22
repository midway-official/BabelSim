#pragma once

#include "../RANS/config.h"
#include "babelsim/model_description.h"

namespace babelsim::physics::simple {

struct CouplingConfig {
    int maxIterations;
    int nonOrthogonalCorrections;
    double velocityRelaxation;
    double pressureRelaxation;
};

struct ConvergenceConfig {
    double continuity;
    double velocity;
    double momentum;
    double pressureCorrection;
};

struct Config {
    rans::FluidConfig fluid;
    CouplingConfig coupling;
    ConvergenceConfig convergence;
};

const ConfigurationDescription<Config>& description();

} // namespace babelsim::physics::simple
