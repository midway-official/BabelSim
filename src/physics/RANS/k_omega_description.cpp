#include "description.h"

namespace babelsim::rans {
namespace {

const ConfigurationDescription<KOmegaConfig>& makeDescription() {
    static const ConfigurationDescription<KOmegaConfig> spec = [] {
        ConfigurationDescription<KOmegaConfig> result;
        result.name = "kOmega";
        result.explanation = "Wilcox 1988 k-omega eddy-viscosity transport.";
        auto& velocity = result.addVectorField("U", "m/s", "Velocity supplied by the flow solver.");
        velocity.initialization = FieldInitialization::Provided;
        auto& flux = result.addFaceScalarField("phi", "m^3/s", "Volume flux supplied by the flow solver.");
        flux.initialization = FieldInitialization::Provided;
        auto& effectiveViscosity = result.addScalarField("muEffective", "Pa*s", "Effective dynamic viscosity.", FieldRole::Output);
        effectiveViscosity.initialization = FieldInitialization::Provided;
        result.addScalarField("mut", "Pa*s", "Turbulent dynamic viscosity.", FieldRole::Output);
        result.addScalarField("k", "m^2/s^2", "Turbulent kinetic energy.");
        result.addScalarField("omega", "1/s", "Specific dissipation rate.");

        result.solution("turbulence.relaxation", &KOmegaConfig::controls, &Controls::relaxation)
            .defaultValue(0.7).positive().max(1).description("Turbulence transport underrelaxation.");
        result.solution("convergence.turbulence", &KOmegaConfig::controls, &Controls::tolerance)
            .defaultValue(1e-6).positive().description("Model transport residual and change tolerance.");
        result.physics("kMin", &KOmegaConfig::kMin).defaultValue(1e-12).positive().unit("m^2/s^2").description("Positive lower bound for k.");
        result.physics("omegaMin", &KOmegaConfig::omegaMin).defaultValue(1e-12).positive().unit("1/s").description("Positive lower bound for omega.");
        result.physics("maxTurbulentViscosityRatio", &KOmegaConfig::viscosityRatioMax)
            .defaultValue(1e5).positive().description("Upper bound on turbulent/molecular viscosity ratio.");
        result.physics("kOmegaBetaStar", &KOmegaConfig::betaStar).defaultValue(0.09).positive().description("k destruction constant.");
        result.physics("kOmegaBeta", &KOmegaConfig::beta).defaultValue(3.0 / 40.0).positive().description("omega destruction constant.");
        result.physics("kOmegaGamma", &KOmegaConfig::gamma).defaultValue(5.0 / 9.0).positive().description("omega production constant.");
        result.physics("kOmegaSigmaK", &KOmegaConfig::sigmaK).defaultValue(0.5).positive().description("k diffusion constant.");
        result.physics("kOmegaSigmaOmega", &KOmegaConfig::sigmaOmega).defaultValue(0.5).positive().description("omega diffusion constant.");

        result.addEquation("kTransport", "k", {"convection", "diffusion"}, "Turbulent kinetic energy.");
        result.addEquation("omegaTransport", "omega", {"convection", "diffusion"}, "Specific dissipation rate.");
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

const ConfigurationDescription<KOmegaConfig>& kOmegaDescription() {
    return makeDescription();
}

} // namespace babelsim::rans
