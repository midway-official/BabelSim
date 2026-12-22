#include "description.h"

namespace babelsim::physics::simple {
namespace {

void addFlowFieldsAndEquations(ConfigurationDescription<Config>& result) {
    result.addVectorField("U", "m/s", "Velocity.");
    auto& pressure = result.addScalarField("p", "Pa", "Pressure.");
    pressure.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry"};
    result.addFaceScalarField("phi", "m^3/s", "Oriented volume flux supplied by the flow solver.", FieldRole::Output);
    result.addScalarField("muEffective", "Pa*s", "Molecular plus turbulent dynamic viscosity.", FieldRole::Output);
    result.addEquation("momentum", "U", {"convection", "diffusion"}, "Velocity equation.");
    result.addEquation("pressureCorrection", "pPrime", {"diffusion"}, "Pressure correction equation.");
    result.addScalarField("pPrime", "Pa", "Pressure correction.", FieldRole::Work).correctionOf("p");
    result.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry", "inletOutlet"};
    result.limitations = {
        "Constant-density incompressible flow. Pressure and flux correction remain explicit solver algorithms.",
        "A selected RANS model adds its own description, input fields, and numerical profiles."};
}

void addFlowProperties(ConfigurationDescription<Config>& result) {
    result.physics("density", &Config::fluid, &rans::FluidConfig::density)
        .unit("kg/m^3").positive().example(1).description("Constant fluid density.");
    result.physics("dynamicViscosity", &Config::fluid, &rans::FluidConfig::dynamicViscosity)
        .unit("Pa*s").positive().example(0.01).description("Molecular dynamic viscosity.");
    result.physics("turbulenceModel", &Config::fluid, &rans::FluidConfig::turbulenceModel)
        .defaultValue(std::string("none")).choices({"none", "SA", "kOmega", "kEpsilon"})
        .description("Optional RANS closure.");
}

void addConvergence(ConfigurationDescription<Config>& result) {
    result.solution("coupling.maxIterations", &Config::coupling, &CouplingConfig::maxIterations)
        .defaultValue(1000).min(1).description("Maximum SIMPLE coupling iterations.");
    result.solution("coupling.nonOrthogonalCorrections", &Config::coupling, &CouplingConfig::nonOrthogonalCorrections)
        .defaultValue(1).min(0).max(20).description("Extra pressure nonorthogonal corrections.");
    result.solution("coupling.velocityRelaxation", &Config::coupling, &CouplingConfig::velocityRelaxation)
        .defaultValue(0.7).positive().max(1).description("Momentum underrelaxation.");
    result.solution("coupling.pressureRelaxation", &Config::coupling, &CouplingConfig::pressureRelaxation)
        .defaultValue(0.3).positive().max(1).description("Pressure underrelaxation.");
    result.solution("convergence.continuity", &Config::convergence, &ConvergenceConfig::continuity)
        .defaultValue(1e-8).positive().description("Normalized continuity acceptance tolerance.");
    result.solution("convergence.velocity", &Config::convergence, &ConvergenceConfig::velocity)
        .defaultValue(1e-7).positive().description("Relative velocity change tolerance.");
    result.solution("convergence.momentum", &Config::convergence, &ConvergenceConfig::momentum)
        .defaultValue(1e-6).positive().description("Normalized momentum residual tolerance.");
    result.solution("convergence.pressureCorrection", &Config::convergence, &ConvergenceConfig::pressureCorrection)
        .defaultValue(1e-6).positive().description("Normalized pressure correction residual tolerance.");
}

} // namespace

const ConfigurationDescription<Config>& description() {
    static const ConfigurationDescription<Config> spec = [] {
        ConfigurationDescription<Config> result;
        result.name = "simple";
        result.explanation = "Steady incompressible SIMPLE coupling.";
        addFlowFieldsAndEquations(result);
        addFlowProperties(result);
        addConvergence(result);
        result.time_methods = {TimeMethod::Steady};
        result.supports_case_template = true;
        return result;
    }();
    return spec;
}

} // namespace babelsim::physics::simple
