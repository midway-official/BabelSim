#include "description.h"

namespace babelsim::rans {
namespace {
ModuleDescription makeDescription() {
    ModuleDescription result;
    result.name = "kOmega";
    result.explanation = "Wilcox 1988 k-omega eddy-viscosity transport.";
    result.addVectorField("U", "m/s", "Velocity supplied by the flow solver.").initialization = FieldInitialization::Provided;
    result.addFaceScalarField("phi", "m^3/s", "Volume flux supplied by the flow solver.").initialization = FieldInitialization::Provided;
    result.addScalarField("muEffective", "Pa*s", "Effective dynamic viscosity.", FieldRole::Output).initialization = FieldInitialization::Provided;
    result.addScalarField("mut", "Pa*s", "Turbulent dynamic viscosity.", FieldRole::Output);
    result.addScalarField("k", "m^2/s^2", "Turbulent kinetic energy.");
    result.addScalarField("omega", "1/s", "Specific dissipation rate.");

    result.solutionNumber("turbulence.relaxation", "Turbulence transport underrelaxation.")
        .defaultValue(0.7).positive().max(1);
    result.solutionNumber("convergence.turbulence", "Model transport residual and change tolerance.")
        .defaultValue(1e-6).positive();
    result.physicsNumber("kMin", "m^2/s^2", "Positive lower bound for k.")
        .defaultValue(1e-12).positive();
    result.physicsNumber("omegaMin", "1/s", "Positive lower bound for omega.")
        .defaultValue(1e-12).positive();
    result.physicsNumber("maxTurbulentViscosityRatio", "1",
        "Upper bound on turbulent/molecular viscosity ratio.").defaultValue(1e5).positive();
    result.physicsNumber("kOmegaBetaStar", "1", "k destruction constant.")
        .defaultValue(0.09).positive();
    result.physicsNumber("kOmegaBeta", "1", "omega destruction constant.")
        .defaultValue(3.0 / 40.0).positive();
    result.physicsNumber("kOmegaGamma", "1", "omega production constant.")
        .defaultValue(5.0 / 9.0).positive();
    result.physicsNumber("kOmegaSigmaK", "1", "k diffusion constant.")
        .defaultValue(0.5).positive();
    result.physicsNumber("kOmegaSigmaOmega", "1", "omega diffusion constant.")
        .defaultValue(0.5).positive();

    result.addEquation("kTransport", "k", {"convection", "diffusion"}, "Turbulent kinetic energy.");
    result.addEquation("omegaTransport", "omega", {"convection", "diffusion"}, "Specific dissipation rate.");
    result.time_methods = {TimeMethod::Steady, TimeMethod::Euler, TimeMethod::BDF2};
    result.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry", "inletOutlet"};
    result.compatible_solvers = {"simple", "transientSimple", "piso"};
    result.limitations = {
        "Constant-density incompressible eddy-viscosity closure; density and molecular viscosity come from the host solver.",
        "The host solver owns flow coupling and saves model histories once per physical step."};
    return result;
}
const ModuleDescription& storedDescription() {
    static const ModuleDescription description = makeDescription();
    return description;
}
const ModuleRegistration registration(storedDescription());
}

const ModuleDescription& kOmegaDescription() {
    return storedDescription();
}

} // namespace babelsim::rans
