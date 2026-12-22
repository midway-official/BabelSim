#include "description.h"

namespace babelsim::rans {
namespace {

ParameterValue saCw1(const ParameterValues& values) {
    const double kappa = values.number("saKappa");
    return values.number("saCb1") / (kappa * kappa)
        + (1.0 + values.number("saCb2")) / values.number("saSigma");
}

const ConfigurationDescription<SAConfig>& makeDescription() {
    static const ConfigurationDescription<SAConfig> spec = [] {
        ConfigurationDescription<SAConfig> result;
        result.name = "SA";
        result.explanation = "Positive-variable Spalart-Allmaras with ft2 and supplied geometric wall distance.";
        auto& velocity = result.addVectorField("U", "m/s", "Velocity supplied by the flow solver.");
        velocity.initialization = FieldInitialization::Provided;
        auto& flux = result.addFaceScalarField("phi", "m^3/s", "Volume flux supplied by the flow solver.");
        flux.initialization = FieldInitialization::Provided;
        auto& effectiveViscosity = result.addScalarField("muEffective", "Pa*s", "Effective dynamic viscosity.", FieldRole::Output);
        effectiveViscosity.initialization = FieldInitialization::Provided;
        result.addScalarField("mut", "Pa*s", "Turbulent dynamic viscosity.", FieldRole::Output);
        result.addScalarField("nuTilda", "m^2/s", "SA working variable.");
        result.addScalarField("wallDistance", "m", "Distance to the nearest wall.").boundary_types =
            {"fixedValue", "fixedGradient", "zeroGradient", "symmetry"};

        result.solution("turbulence.relaxation", &SAConfig::controls, &Controls::relaxation)
            .defaultValue(0.7).positive().max(1).description("Turbulence transport underrelaxation.");
        result.solution("convergence.turbulence", &SAConfig::controls, &Controls::tolerance)
            .defaultValue(1e-6).positive().description("Model transport residual and change tolerance.");
        result.physics("saNuTildaMin", &SAConfig::nuTildaMin)
            .defaultValue(1e-14).positive().unit("m^2/s").description("Positive lower bound for nuTilda.");
        result.physics("saWallDistanceMin", &SAConfig::wallDistanceMin)
            .defaultValue(1e-12).positive().unit("m").description("Positive lower bound for wall distance.");
        result.physics("saCb1", &SAConfig::cb1).defaultValue(0.1355).positive().description("SA cb1 constant.");
        result.physics("saCb2", &SAConfig::cb2).defaultValue(0.622).positive().description("SA cb2 constant.");
        result.physics("saSigma", &SAConfig::sigma).defaultValue(2.0 / 3.0).positive().description("SA sigma constant.");
        result.physics("saKappa", &SAConfig::kappa).defaultValue(0.41).positive().description("von Karman constant.");
        result.physics("saCw2", &SAConfig::cw2).defaultValue(0.3).positive().description("SA cw2 constant.");
        result.physics("saCw3", &SAConfig::cw3).defaultValue(2.0).positive().description("SA cw3 constant.");
        result.physics("saCv1", &SAConfig::cv1).defaultValue(7.1).positive().description("SA cv1 constant.");
        result.physics("saCt3", &SAConfig::ct3).defaultValue(1.2).positive().description("SA ct3 constant.");
        result.physics("saCt4", &SAConfig::ct4).defaultValue(0.5).positive().description("SA ct4 constant.");
        result.physics("saCw1", &SAConfig::cw1)
            .defaultFrom(saCw1, "saCb1/(saKappa*saKappa) + (1+saCb2)/saSigma")
            .positive().description("SA cw1 constant.");

        result.addEquation("nuTildaTransport", "nuTilda", {"convection", "diffusion"}, "SA transport equation.");
        result.time_methods = {TimeMethod::Steady, TimeMethod::Euler, TimeMethod::BDF2};
        result.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry", "inletOutlet"};
        result.compatible_solvers = {"simple", "transientSimple", "piso"};
        result.limitations = {
            "Constant-density incompressible eddy-viscosity closure; density and molecular viscosity come from the host solver.",
            "The host solver owns flow coupling and saves model histories once per physical step.",
            "Requires supplied wallDistance; no primary trip term and no negative-variable SA formulation."};
        return result;
    }();
    return spec;
}

const ModuleRegistration registration(makeDescription());

} // namespace

const ConfigurationDescription<SAConfig>& spalartAllmarasDescription() {
    return makeDescription();
}

} // namespace babelsim::rans
