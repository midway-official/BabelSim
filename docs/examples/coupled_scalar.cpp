#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"
#include "babelsim/monitor.h"
#include "babelsim/solver.h"

#include <algorithm>

namespace {

babelsim::SolverResult runCoupled(babelsim::Case& problem) {
    using namespace babelsim;

    problem.read.timeMethod({TimeMethod::Euler});
    const auto& physics = problem.read.physics();
    const double diffusivity = physics.number("diffusivity");
    const double coupling = physics.number("coupling");
    const auto settings = problem.read.solution("coupling");
    const int maxIterations = settings.integer("maxIterations");
    const double tolerance = problem.read.solution("convergence").number("coupling");

    auto& temperature = problem.load.cellScalar("T");
    auto& concentration = problem.load.cellScalar("C");
    auto& total = problem.create.cellScalar("total");
    problem.output.select(total);
    auto temperatureEquation =
        problem.equation("temperature", temperature, {"diffusion"});
    auto concentrationEquation =
        problem.equation("concentration", concentration, {"diffusion"});
    auto clock = problem.timeStepper();
    auto& oldTemperature = clock.history(temperature);
    auto& oldConcentration = clock.history(concentration);
    const monitor::Reporter reporter("coupledScalar");
    problem.finalizeInitialization();

    while (!clock.finished()) {
        clock.advance();
        bool settled = false;
        for (int iteration = 0; iteration < maxIterations; ++iteration) {
            const auto previousTemperature = temperature.snapshot();
            const auto previousConcentration = concentration.snapshot();

            temperatureEquation.reset();
            temperatureEquation.ddt(1.0, oldTemperature);
            temperatureEquation.diffusion(diffusivity);
            temperatureEquation.reaction(coupling);
            temperatureEquation.source(concentration, coupling);
            const auto temperatureResult = temperatureEquation.solve();
            if (!temperatureResult.converged()) return SolverResult{temperatureResult.status};

            concentrationEquation.reset();
            concentrationEquation.ddt(1.0, oldConcentration);
            concentrationEquation.diffusion(diffusivity);
            concentrationEquation.reaction(coupling);
            concentrationEquation.source(temperature, coupling);
            const auto concentrationResult = concentrationEquation.solve();
            if (!concentrationResult.converged()) return SolverResult{concentrationResult.status};

            const double change = std::max(
                diagnostics::relativeChange(temperature, previousTemperature),
                diagnostics::relativeChange(concentration, previousConcentration));
            if (change <= tolerance) {
                settled = true;
                break;
            }
        }
        reporter.record({{"time", clock.value()}, {"settled", settled ? 1.0 : 0.0}});
        if (!settled) return SolverResult::notConverged();
        total.assign(temperature);
        math::add(concentration, total);
        problem.output.writeIfDue(clock);
    }
    return SolverResult::completed();
}

const babelsim::SolverRegistration registration(
    "coupledScalar", runCoupled, "Two coupled transient scalar equations.");

} // namespace
