#include "description.h"
#include "../RANS/api.h"

#include <limits>

namespace babelsim::physics::piso {
namespace {
ParameterValue minimumCorrectors(const ParameterValues& values) {
    return values.integer("coupling.nCorrectors");
}
ParameterValue initialCorrections(const ParameterValues& values) {
    return values.integer("coupling.nonOrthogonalCorrections");
}
ModuleDescription makeDescription() {
    ModuleDescription result;
    result.solver("piso", "Transient incompressible PISO pressure-velocity coupling.",
                  {TimeMethod::Euler, TimeMethod::BDF2});
    result.addVectorField("U", "m/s", "Velocity.");
    auto& pressure = result.addScalarField("p", "Pa", "Pressure.");
    pressure.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry"};
    result.addFaceScalarField("phi", "m^3/s",
        "Oriented volume flux supplied by the flow solver.", FieldRole::Output);
    result.addScalarField("muEffective", "Pa*s",
        "Molecular plus turbulent dynamic viscosity.", FieldRole::Output);
    result.addScalarField("pPrime", "Pa", "Pressure correction.", FieldRole::Work).correctionOf("p");
    result.addEquation("momentum", "U", {"convection", "diffusion"}, "Velocity equation.");
    result.addEquation("pressureCorrection", "p", {"diffusion"}, "Pressure correction equation.");
    result.boundary_types.push_back("inletOutlet");
    rans::describeFluidProperties(result);

    result.solutionInteger("coupling.maxIterations", "Momentum passes per physical step.")
        .defaultValue(1).min(1);
    result.solutionInteger("coupling.nCorrectors", "Minimum pressure-velocity corrections per pass.")
        .defaultValue(2).min(1).max(100);
    result.solutionInteger("coupling.maxCorrectors", "Maximum pressure-velocity corrections per pass.")
        .defaultFrom(minimumCorrectors, "coupling.nCorrectors").min(1).max(100);
    result.solutionNumber("convergence.coupling", "Optional corrected frozen momentum residual gate.")
        .defaultValue(std::numeric_limits<double>::max()).positive();
    result.solutionInteger("coupling.nonOrthogonalCorrections", "Extra nonorthogonal pressure corrections.")
        .defaultValue(1).min(0).max(20);
    result.solutionInteger("coupling.initialNonOrthogonalCorrections", "Nonorthogonal corrections for the initial projection.")
        .defaultFrom(initialCorrections, "coupling.nonOrthogonalCorrections").min(0).max(20);
    result.solutionNumber("coupling.velocityRelaxation", "Momentum underrelaxation.")
        .defaultValue(1.0).positive().max(1);
    result.solutionInteger("coupling.initializePotentialFlow", "Enable initial potential-flow projection.")
        .defaultValue(0).min(0).max(1);
    result.solutionInteger("coupling.consistentPressureCorrection",
        "Use the consistent momentum response in the pressure correction.")
        .defaultValue(0).min(0).max(1);
    result.solutionNumber("coupling.intermediatePressureRelativeTolerance",
        "Optional relative tolerance for pressure solves before the minimum corrector count.")
        .optional().positive();

    result.solutionNumber("convergence.continuity", "Normalized continuity tolerance.")
        .defaultValue(1e-8).positive();
    result.solutionNumber("convergence.velocity", "Relative velocity change tolerance.")
        .defaultValue(1e-7).positive();
    result.solutionNumber("convergence.momentum", "Normalized momentum residual tolerance.")
        .defaultValue(1e-6).positive();
    result.solutionNumber("convergence.pressureCorrection", "Pressure residual tolerance.")
        .defaultValue(1e-6).positive();
    result.solutionWord("turbulence.coupling", "Turbulence coupling strategy.")
        .defaultValue(std::string("iterated")).oneOf({"iterated", "segregated"});
    result.solutionInteger("turbulence.maxIterations", "Maximum turbulence Picard corrections.")
        .defaultValue(1000).min(1);
    result.solutionInteger("turbulence.correctors",
        "Model/flow-dependent correction count; host solver computes the effective default.")
        .optional().min(1);

    result.parameter_constraints = {
        {ParameterDictionary::Solution, "coupling.maxCorrectors", ParameterRelation::GreaterEqual,
            "coupling.nCorrectors", "The maximum must cover the minimum correction count."},
        {ParameterDictionary::Solution, "turbulence.correctors", ParameterRelation::LessEqual,
            "turbulence.maxIterations", "Turbulence corrections cannot exceed their limit."}};
    result.limitations = {
        "Constant-density incompressible flow. Pressure and flux correction remain explicit solver algorithms.",
        "Segregated turbulence requires coupling.maxIterations=1, turbulence.relaxation=1 when a model is active, and one transport correction; these conditional rules remain checked by the host algorithm."};
    return result;
}
} // namespace

const ModuleDescription& description() {
    static const ModuleDescription spec = makeDescription();
    return spec;
}

} // namespace babelsim::physics::piso
