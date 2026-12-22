#include "description.h"

namespace babelsim::rans {
namespace {
ModuleDescription makeDescription() {
    ModuleDescription result;
    result.name = "kEpsilon";
    result.explanation = "Standard k-epsilon eddy-viscosity transport.";
    result.addVectorField("U", "m/s", "Velocity supplied by the flow solver.").initialization = FieldInitialization::Provided;
    result.addFaceScalarField("phi", "m^3/s", "Volume flux supplied by the flow solver.").initialization = FieldInitialization::Provided;
    result.addScalarField("muEffective", "Pa*s", "Effective dynamic viscosity.", FieldRole::Output).initialization = FieldInitialization::Provided;
    result.addScalarField("mut", "Pa*s", "Turbulent dynamic viscosity.", FieldRole::Output);
    result.addScalarField("k", "m^2/s^2", "Turbulent kinetic energy.");
    result.addScalarField("epsilon", "m^2/s^3", "Turbulent dissipation rate.");

    result.solutionNumber("turbulence.relaxation", "Turbulence transport underrelaxation.")
        .defaultValue(0.7).positive().max(1);
    result.solutionNumber("convergence.turbulence", "Model transport residual and change tolerance.")
        .defaultValue(1e-6).positive();
    result.physicsNumber("kMin", "m^2/s^2", "Positive lower bound for k.")
        .defaultValue(1e-12).positive();
    result.physicsNumber("epsilonMin", "m^2/s^3", "Positive lower bound for epsilon.")
        .defaultValue(1e-12).positive();
    result.physicsNumber("kEpsilonCmu", "1", "Eddy-viscosity constant.")
        .defaultValue(0.09).positive();
    result.physicsNumber("kEpsilonC1", "1", "epsilon production constant.")
        .defaultValue(1.44).positive();
    result.physicsNumber("kEpsilonC2", "1", "epsilon destruction constant.")
        .defaultValue(1.92).positive();
    result.physicsNumber("kEpsilonSigmaK", "1", "k diffusion denominator.")
        .defaultValue(1.0).positive();
    result.physicsNumber("kEpsilonSigmaEpsilon", "1", "epsilon diffusion denominator.")
        .defaultValue(1.3).positive();

    result.addEquation("kTransport", "k", {"convection", "diffusion"}, "Turbulent kinetic energy.");
    result.addEquation("epsilonTransport", "epsilon", {"convection", "diffusion"}, "Turbulent dissipation rate.");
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

const ModuleDescription& kEpsilonDescription() {
    return storedDescription();
}

} // namespace babelsim::rans
