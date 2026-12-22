#include "description.h"

namespace babelsim::physics::scalar_decay {

const ConfigurationDescription<Config>& description() {
    static const ConfigurationDescription<Config> spec = [] {
        ConfigurationDescription<Config> result;
        result.name = "scalarDecay";
        result.explanation = "Transient diffusion and first-order decay of a scalar.";
        result.addScalarField("C", "1", "Scalar concentration.").template_value = "1";
        result.physics("diffusivity", &Config::diffusivity)
            .unit("m^2/s").min(0).example(0.01)
            .description("Scalar diffusion coefficient.");
        result.physics("decayRate", &Config::decay_rate)
            .unit("1/s").min(0).example(2)
            .description("First-order decay rate.");
        result.physics("source", &Config::source)
            .unit("1/s").defaultValue(0).example(0.1)
            .description("Uniform scalar source.");
        result.addEquation("decay", "C", {"diffusion"},
            "dC/dt - div(D*grad(C)) + decayRate*C = source.");
        result.time_methods = {TimeMethod::Euler};
        result.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry"};
        result.supports_case_template = true;
        return result;
    }();
    return spec;
}

} // namespace babelsim::physics::scalar_decay
