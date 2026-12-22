#include "description.h"

namespace babelsim::physics::transport {

const ConfigurationDescription<Config>& description() {
    static const ConfigurationDescription<Config> spec = [] {
        ConfigurationDescription<Config> result;
        result.name = "transport";
        result.explanation = "Scalar transport: storage*dC/dt + div(phi*C) - div(D*grad(C)) = S.";
        result.addScalarField("C", "1", "Transported concentration.");
        result.addVectorField("U", "m/s", "Prescribed velocity.");
        result.addFaceScalarField("phi", "m^3/s", "Oriented volume flux supplied by the flow solver.", FieldRole::Output);
        result.physics("storage", &Config::storage)
            .unit("1").positive().example(1).description("Constant scalar capacity.");
        result.physics("diffusivity", &Config::diffusivity)
            .unit("m^2/s").min(0).example(0.1).description("Scalar diffusivity.");
        result.physics("source", &Config::source)
            .unit("1/s").example(1)
            .description("Volumetric scalar source; integration is performed by equ::source.");
        result.addEquation("transport", "C", {"convection", "diffusion"},
            "Prescribed velocity; no flow coupling.");
        result.time_methods = {TimeMethod::Euler, TimeMethod::BDF2};
        result.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry", "inletOutlet"};
        result.limitations = {
            "The prescribed U has fixed cell values and may use time-dependent patch values. phi is a volume flux; storage is a constant capacity.",
            "The generic tutorial uses U=0 to give the analytic source accumulation C=S*t/storage. Configure velocity and inflow/outflow boundaries together when adding convection."};
        result.supports_case_template = true;
        return result;
    }();
    return spec;
}

} // namespace babelsim::physics::transport
