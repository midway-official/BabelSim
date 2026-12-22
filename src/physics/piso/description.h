#pragma once

#include "../RANS/config.h"
#include "babelsim/model_description.h"

namespace babelsim::physics::piso {

struct CouplingConfig {
    int maxIterations, correctors, maxCorrectors, nonOrthogonalCorrections, initialNonOrthogonalCorrections;
    double tolerance, velocityRelaxation;
    int initializePotentialFlow;
    int consistentPressureCorrection;
    std::optional<double> intermediatePressureRelativeTolerance;
};

struct ConvergenceConfig {
    double continuity;
    double velocity;
    double momentum;
    double pressureCorrection;
};

struct TurbulenceConfig {
    std::string mode;
    int maxIterations;
    std::optional<int> correctors;
};

struct Config {
    rans::FluidConfig fluid;
    CouplingConfig coupling;
    ConvergenceConfig convergence;
    TurbulenceConfig turbulence;
};

const ConfigurationDescription<Config>& description();

} // namespace babelsim::physics::piso
