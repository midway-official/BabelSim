#include "description.h"

#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"

namespace babelsim {

SolverResult runScalarDecay(Case& problem) {
    const auto config = problem.read.config(physics::scalar_decay::description());
    const auto& physics = config.physics;
    const double diffusivity = physics.number("diffusivity");
    const double decayRate = physics.number("decayRate");
    const double source = physics.number("source");
    auto& concentration = problem.load.scalarField("C");
    auto decay = problem.equation("decay", concentration);
    auto time = problem.timeStepper();
    auto& previous = time.history(concentration);
    problem.finalizeInitialization();

    while (!time.finished()) {
        time.advance();
        decay.reset();
        decay.ddt(1.0, previous);
        decay.diffusion(diffusivity);
        decay.reaction(decayRate);
        decay.source(source);
        const auto result = decay.solve();
        if (!result.converged()) return SolverResult{result.status};
        problem.output.writeIfDue(time);
    }
    return SolverResult::completed();
}

const SolverRegistration scalarDecay(physics::scalar_decay::description(), runScalarDecay);

} // namespace babelsim
