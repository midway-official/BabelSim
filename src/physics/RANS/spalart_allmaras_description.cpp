#include "description.h"

namespace babelsim::rans {
namespace {
ParameterValue saCw1(const ParameterValues& values) {
    const double kappa = values.number("saKappa");
    return values.number("saCb1") / (kappa * kappa)
        + (1.0 + values.number("saCb2")) / values.number("saSigma");
}
ModuleDescription makeDescription() {
    ModuleDescription result;
    result.name = "SA";
    result.explanation = "Positive-variable Spalart-Allmaras with ft2 and supplied geometric wall distance.";
    result.addVectorField("U", "m/s", "Velocity supplied by the flow solver.").initialization = FieldInitialization::Provided;
    result.addFaceScalarField("phi", "m^3/s", "Volume flux supplied by the flow solver.").initialization = FieldInitialization::Provided;
    result.addScalarField("muEffective", "Pa*s", "Effective dynamic viscosity.", FieldRole::Output).initialization = FieldInitialization::Provided;
    result.addScalarField("mut", "Pa*s", "Turbulent dynamic viscosity.", FieldRole::Output);
    result.addScalarField("nuTilda", "m^2/s", "SA working variable.");
    result.addScalarField("wallDistance", "m", "Distance to the nearest wall.").boundary_types =
        {"fixedValue", "fixedGradient", "zeroGradient", "symmetry"};

    result.solutionNumber("turbulence.relaxation", "Turbulence transport underrelaxation.")
        .defaultValue(0.7).positive().max(1);
    result.solutionNumber("convergence.turbulence", "Model transport residual and change tolerance.")
        .defaultValue(1e-6).positive();
    result.physicsNumber("saNuTildaMin", "m^2/s", "Positive lower bound for nuTilda.")
        .defaultValue(1e-14).positive();
    result.physicsNumber("saWallDistanceMin", "m", "Positive lower bound for wall distance.")
        .defaultValue(1e-12).positive();
    result.physicsNumber("saCb1", "1", "SA cb1 constant.").defaultValue(0.1355).positive();
    result.physicsNumber("saCb2", "1", "SA cb2 constant.").defaultValue(0.622).positive();
    result.physicsNumber("saSigma", "1", "SA sigma constant.").defaultValue(2.0 / 3.0).positive();
    result.physicsNumber("saKappa", "1", "von Karman constant.").defaultValue(0.41).positive();
    result.physicsNumber("saCw2", "1", "SA cw2 constant.").defaultValue(0.3).positive();
    result.physicsNumber("saCw3", "1", "SA cw3 constant.").defaultValue(2.0).positive();
    result.physicsNumber("saCv1", "1", "SA cv1 constant.").defaultValue(7.1).positive();
    result.physicsNumber("saCt3", "1", "SA ct3 constant.").defaultValue(1.2).positive();
    result.physicsNumber("saCt4", "1", "SA ct4 constant.").defaultValue(0.5).positive();
    result.physicsNumber("saCw1", "1", "SA cw1 constant.")
        .defaultFrom(saCw1, "saCb1/(saKappa*saKappa) + (1+saCb2)/saSigma").positive();

    result.addEquation("nuTildaTransport", "nuTilda", {"convection", "diffusion"}, "SA transport equation.");
    result.time_methods = {TimeMethod::Steady, TimeMethod::Euler, TimeMethod::BDF2};
    result.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry", "inletOutlet"};
    result.compatible_solvers = {"simple", "transientSimple", "piso"};
    result.limitations = {
        "Constant-density incompressible eddy-viscosity closure; density and molecular viscosity come from the host solver.",
        "The host solver owns flow coupling and saves model histories once per physical step.",
        "Requires supplied wallDistance; no primary trip term and no negative-variable SA formulation."};
    return result;
}
const ModuleDescription& storedDescription() {
    static const ModuleDescription description = makeDescription();
    return description;
}
const ModuleRegistration registration(storedDescription());
}

const ModuleDescription& spalartAllmarasDescription() {
    return storedDescription();
}

} // namespace babelsim::rans
