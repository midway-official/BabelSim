#include "description.h"

namespace babelsim::physics::scalar_decay {
namespace {
ModuleDescription makeDescription() {
    ModuleDescription result;
    result.solver("scalarDecay", "Transient diffusion and first-order decay of a scalar.",
                  {TimeMethod::Euler});
    result.addScalarField("C", "1", "Scalar concentration.").template_value = "1";
    result.physicsNumber("diffusivity", "m^2/s", "Scalar diffusion coefficient.")
        .min(0).example(0.01);
    result.physicsNumber("decayRate", "1/s", "First-order decay rate.")
        .min(0).example(2.0);
    result.physicsNumber("source", "1/s", "Uniform scalar source.")
        .defaultValue(0.0).example(0.1);
    result.addEquation("decay", "C", {"diffusion"},
                       "dC/dt - div(D*grad(C)) + decayRate*C = source.");
    return result;
}
} // namespace

const ModuleDescription& description() {
    static const ModuleDescription spec = makeDescription();
    return spec;
}

} // namespace babelsim::physics::scalar_decay
