#include "description.h"

#include <limits>

namespace babelsim::physics::piso {
namespace {

ParameterValue maxCorrectors(const ParameterValues& values) {
    return values.integer("coupling.nCorrectors");
}

ParameterValue initialCorrections(const ParameterValues& values) {
    return values.integer("coupling.nonOrthogonalCorrections");
}

} // namespace

const ConfigurationDescription<Config>& description() {
    static const ConfigurationDescription<Config> spec = [] {
        ConfigurationDescription<Config> result;
        result.name = "piso";
        result.explanation = "Transient incompressible PISO pressure-velocity coupling.";
        result.addVectorField("U", "m/s", "Velocity.");
        auto& pressure = result.addScalarField("p", "Pa", "Pressure.");
        pressure.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry"};
        result.addFaceScalarField("phi", "m^3/s", "Oriented volume flux supplied by the flow solver.", FieldRole::Output);
        result.addScalarField("muEffective", "Pa*s", "Molecular plus turbulent dynamic viscosity.", FieldRole::Output);
        result.addScalarField("pPrime", "Pa", "Pressure correction.", FieldRole::Work).correctionOf("p");
        result.addEquation("momentum", "U", {"convection", "diffusion"}, "Velocity equation.");
        result.addEquation("pressureCorrection", "p", {"diffusion"}, "Pressure correction equation.");

        result.physics("density", &Config::fluid, &rans::FluidConfig::density)
            .unit("kg/m^3").positive().example(1).description("Constant fluid density.");
        result.physics("dynamicViscosity", &Config::fluid, &rans::FluidConfig::dynamicViscosity)
            .unit("Pa*s").positive().example(0.01).description("Molecular dynamic viscosity.");
        result.physics("turbulenceModel", &Config::fluid, &rans::FluidConfig::turbulenceModel)
            .defaultValue(std::string("none")).choices({"none", "SA", "kOmega", "kEpsilon"})
            .description("Optional RANS closure.");

        result.solution("coupling.maxIterations", &Config::coupling, &CouplingConfig::maxIterations)
            .defaultValue(1).min(1).description("Momentum passes per physical step.");
        result.solution("coupling.nCorrectors", &Config::coupling, &CouplingConfig::correctors)
            .defaultValue(2).min(1).max(100).description("Minimum pressure-velocity corrections per pass.");
        result.solution("coupling.maxCorrectors", &Config::coupling, &CouplingConfig::maxCorrectors)
            .min(1).max(100).defaultFrom(maxCorrectors, "coupling.nCorrectors")
            .description("Maximum pressure-velocity corrections per pass.");
        result.solution("convergence.coupling", &Config::coupling, &CouplingConfig::tolerance)
            .defaultValue(std::numeric_limits<double>::max()).positive()
            .description("Optional corrected frozen momentum residual gate.");
        result.solution("coupling.nonOrthogonalCorrections", &Config::coupling, &CouplingConfig::nonOrthogonalCorrections)
            .defaultValue(1).min(0).max(20).description("Extra nonorthogonal pressure corrections.");
        result.solution("coupling.initialNonOrthogonalCorrections", &Config::coupling, &CouplingConfig::initialNonOrthogonalCorrections)
            .min(0).max(20).defaultFrom(initialCorrections, "coupling.nonOrthogonalCorrections")
            .description("Nonorthogonal corrections for the initial projection.");
        result.solution("coupling.velocityRelaxation", &Config::coupling, &CouplingConfig::velocityRelaxation)
            .defaultValue(1.0).positive().max(1).description("Momentum underrelaxation.");
        result.solution("coupling.initializePotentialFlow", &Config::coupling, &CouplingConfig::initializePotentialFlow)
            .defaultValue(0).min(0).max(1).description("Enable initial potential-flow projection.");
        result.solution("coupling.consistentPressureCorrection", &Config::coupling, &CouplingConfig::consistentPressureCorrection)
            .defaultValue(0).min(0).max(1)
            .description("Use the consistent momentum response in the pressure correction.");
        result.solution("coupling.intermediatePressureRelativeTolerance", &Config::coupling,
                        &CouplingConfig::intermediatePressureRelativeTolerance)
            .optional().positive()
            .description("Optional relative tolerance for pressure solves before the minimum corrector count.");

        result.solution("convergence.continuity", &Config::convergence, &ConvergenceConfig::continuity)
            .defaultValue(1e-8).positive().description("Normalized continuity tolerance.");
        result.solution("convergence.velocity", &Config::convergence, &ConvergenceConfig::velocity)
            .defaultValue(1e-7).positive().description("Relative velocity change tolerance.");
        result.solution("convergence.momentum", &Config::convergence, &ConvergenceConfig::momentum)
            .defaultValue(1e-6).positive().description("Normalized momentum residual tolerance.");
        result.solution("convergence.pressureCorrection", &Config::convergence, &ConvergenceConfig::pressureCorrection)
            .defaultValue(1e-6).positive().description("Pressure residual tolerance.");
        result.solution("turbulence.coupling", &Config::turbulence, &TurbulenceConfig::mode)
            .defaultValue(std::string("iterated")).choices({"iterated", "segregated"})
            .description("Turbulence coupling strategy.");
        result.solution("turbulence.maxIterations", &Config::turbulence, &TurbulenceConfig::maxIterations)
            .defaultValue(1000).min(1).description("Maximum turbulence Picard corrections.");
        result.solution("turbulence.correctors", &Config::turbulence, &TurbulenceConfig::correctors)
            .optional().min(1)
            .description("Model/flow-dependent correction count; host solver computes the effective default.");

        result.parameter_constraints = {
            {ParameterDictionary::Solution, "coupling.maxCorrectors", ParameterRelation::GreaterEqual,
                "coupling.nCorrectors", "The maximum must cover the minimum correction count."},
            {ParameterDictionary::Solution, "turbulence.correctors", ParameterRelation::LessEqual,
                "turbulence.maxIterations", "Turbulence corrections cannot exceed their limit."}};
        result.time_methods = {TimeMethod::Euler, TimeMethod::BDF2};
        result.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry", "inletOutlet"};
        result.limitations = {
            "Constant-density incompressible flow. Pressure and flux correction remain explicit solver algorithms.",
            "Segregated turbulence requires coupling.maxIterations=1, turbulence.relaxation=1 when a model is active, and one transport correction; these conditional rules remain checked by the host algorithm."};
        result.supports_case_template = true;
        return result;
    }();
    return spec;
}

} // namespace babelsim::physics::piso
