#include "description.h"

namespace babelsim::rans {
namespace {

const ConfigurationDescription<KEpsilonConfig>& makeDescription() {
    static const ConfigurationDescription<KEpsilonConfig> spec = [] {
        ConfigurationDescription<KEpsilonConfig> result;
        result.name = "kEpsilon";
        result.explanation = "Standard k-epsilon eddy-viscosity transport.";
        auto& velocity = result.addVectorField("U", "m/s", "Velocity supplied by the flow solver.");
        velocity.initialization = FieldInitialization::Provided;
        auto& flux = result.addFaceScalarField("phi", "m^3/s", "Volume flux supplied by the flow solver.");
        flux.initialization = FieldInitialization::Provided;
        auto& effectiveViscosity = result.addScalarField("muEffective", "Pa*s", "Effective dynamic viscosity.", FieldRole::Output);
        effectiveViscosity.initialization = FieldInitialization::Provided;
        result.addScalarField("mut", "Pa*s", "Turbulent dynamic viscosity.", FieldRole::Output);
        result.addScalarField("k", "m^2/s^2", "Turbulent kinetic energy.");
        result.addScalarField("epsilon", "m^2/s^3", "Turbulent dissipation rate.");

        result.solution("turbulence.relaxation", &KEpsilonConfig::controls, &Controls::relaxation)
            .defaultValue(0.7).positive().max(1).description("Turbulence transport underrelaxation.");
        result.solution("convergence.turbulence", &KEpsilonConfig::controls, &Controls::tolerance)
            .defaultValue(1e-6).positive().description("Model transport residual and change tolerance.");
        result.physics("kMin", &KEpsilonConfig::kMin).defaultValue(1e-12).positive().unit("m^2/s^2").description("Positive lower bound for k.");
        result.physics("epsilonMin", &KEpsilonConfig::epsilonMin).defaultValue(1e-12).positive().unit("m^2/s^3").description("Positive lower bound for epsilon.");
        result.physics("kEpsilonCmu", &KEpsilonConfig::Cmu).defaultValue(0.09).positive().description("Eddy-viscosity constant.");
        result.physics("kEpsilonC1", &KEpsilonConfig::C1).defaultValue(1.44).positive().description("epsilon production constant.");
        result.physics("kEpsilonC2", &KEpsilonConfig::C2).defaultValue(1.92).positive().description("epsilon destruction constant.");
        result.physics("kEpsilonSigmaK", &KEpsilonConfig::sigmaK).defaultValue(1.0).positive().description("k diffusion denominator.");
        result.physics("kEpsilonSigmaEpsilon", &KEpsilonConfig::sigmaEpsilon).defaultValue(1.3).positive().description("epsilon diffusion denominator.");

        result.addEquation("kTransport", "k", {"convection", "diffusion"}, "Turbulent kinetic energy.");
        result.addEquation("epsilonTransport", "epsilon", {"convection", "diffusion"}, "Turbulent dissipation rate.");
        result.time_methods = {TimeMethod::Steady, TimeMethod::Euler, TimeMethod::BDF2};
        result.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry", "inletOutlet"};
        result.compatible_solvers = {"simple", "transientSimple", "piso"};
        result.limitations = {
            "Constant-density incompressible eddy-viscosity closure; density and molecular viscosity come from the host solver.",
            "The host solver owns flow coupling and saves model histories once per physical step."};
        return result;
    }();
    return spec;
}

const ModuleRegistration registration(makeDescription());

} // namespace

const ConfigurationDescription<KEpsilonConfig>& kEpsilonDescription() {
    return makeDescription();
}

} // namespace babelsim::rans
