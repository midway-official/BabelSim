#include "description.h"

#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"

namespace babelsim {

SolverResult runScalarDecay(Case& problem) {
    const auto config = problem.read.config(physics::scalar_decay::description());
    auto& concentration = problem.load.scalarField("C");
    auto decay = problem.equation("decay", concentration);
    auto time = problem.timeStepper();
    auto& previous = time.history(concentration);
    problem.finalizeInitialization();

    while (!time.finished()) {
        time.advance();
        decay.reset();
        decay.ddt(1.0, previous);
        decay.diffusion(config.diffusivity);
        decay.reaction(config.decay_rate);
        decay.source(config.source);
        const auto result = decay.solve();
        if (!result.converged()) return SolverResult{result.status};
        problem.output.writeIfDue(time);
    }
    return SolverResult::completed();
}

const SolverRegistration scalarDecay("scalarDecay", runScalarDecay,
                                     &physics::scalar_decay::description());

} // namespace babelsim
