#pragma once

#include <optional>
#include <string>

namespace babelsim::rans {

// Values supplied by an incompressible host solver to the selected closure.
struct FluidConfig {
    double density;
    double dynamicViscosity;
    std::string turbulenceModel;
};

struct Controls {
    double relaxation;
    double tolerance;
};

struct SAConfig {
    Controls controls;
    double nuTildaMin, wallDistanceMin, cb1, cb2, sigma, kappa, cw2, cw3, cv1, ct3, ct4, cw1;
};

struct KOmegaConfig {
    Controls controls;
    double kMin, omegaMin, viscosityRatioMax, betaStar, beta, gamma, sigmaK, sigmaOmega;
};

struct KEpsilonConfig {
    Controls controls;
    double kMin, epsilonMin, Cmu, C1, C2, sigmaK, sigmaEpsilon;
};

} // namespace babelsim::rans
