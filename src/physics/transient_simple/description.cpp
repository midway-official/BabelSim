#include "description.h"
#include "../RANS/api.h"

namespace babelsim::physics::transient_simple {
namespace {
void addFlowFields(ModuleDescription& result) {
    result.addVectorField("U", "m/s", "Velocity.");
    auto& pressure = result.addScalarField("p", "Pa", "Pressure.");
    pressure.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry"};
    result.addFaceScalarField("phi", "m^3/s",
        "Oriented volume flux supplied by the flow solver.", FieldRole::Output);
    result.addScalarField("muEffective", "Pa*s",
        "Molecular plus turbulent dynamic viscosity.", FieldRole::Output);
    result.addScalarField("pPrime", "Pa", "Pressure correction.", FieldRole::Work).correctionOf("p");
    result.addEquation("momentum", "U", {"convection", "diffusion"}, "Velocity equation.");
    result.addEquation("pressureCorrection", "pPrime", {"diffusion"}, "Pressure correction equation.");
    result.boundary_types.push_back("inletOutlet");
}
ModuleDescription makeDescription() {
    ModuleDescription result;
    result.solver("transientSimple", "Transient incompressible SIMPLE coupling.",
                  {TimeMethod::Euler, TimeMethod::BDF2});
    addFlowFields(result);
    rans::describeFluidProperties(result);
    result.solutionInteger("coupling.maxIterations", "Maximum SIMPLE coupling iterations.")
        .defaultValue(1000).min(1);
    result.solutionInteger("coupling.nonOrthogonalCorrections", "Extra pressure nonorthogonal corrections.")
        .defaultValue(1).min(0).max(20);
    result.solutionNumber("coupling.velocityRelaxation", "Momentum underrelaxation.")
        .defaultValue(0.7).positive().max(1);
    result.solutionNumber("coupling.pressureRelaxation", "Pressure underrelaxation.")
        .defaultValue(0.3).positive().max(1);
    result.solutionNumber("convergence.continuity", "Normalized continuity acceptance tolerance.")
        .defaultValue(1e-8).positive();
    result.solutionNumber("convergence.velocity", "Relative velocity change tolerance.")
        .defaultValue(1e-7).positive();
    result.solutionNumber("convergence.momentum", "Normalized momentum residual tolerance.")
        .defaultValue(1e-6).positive();
    result.solutionNumber("convergence.pressureCorrection", "Normalized pressure correction residual tolerance.")
        .defaultValue(1e-6).positive();
    result.limitations = {
        "Constant-density incompressible flow. Pressure and flux correction remain explicit solver algorithms.",
        "A selected RANS model adds its own description, input fields, and numerical profiles."};
    return result;
}
} // namespace

const ModuleDescription& description() {
    static const ModuleDescription spec = makeDescription();
    return spec;
}

} // namespace babelsim::physics::transient_simple
