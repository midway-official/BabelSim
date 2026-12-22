#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"
#include "babelsim/monitor.h"

namespace {

babelsim::SolverResult runCustomHeat(babelsim::Case& problem) {
    using namespace babelsim;

    problem.read.timeMethod({TimeMethod::Euler, TimeMethod::BDF2});
    const auto& physics = problem.read.physics();
    const double capacity = physics.number("density") * physics.number("heatCapacity");
    const double conductivity = physics.number("conductivity");
    const double source = physics.number("source");

    auto& temperature = problem.load.cellScalar("T");
    auto equation = problem.equation("temperature", temperature, {"diffusion"});
    auto clock = problem.timeStepper();
    auto& previous = clock.history(temperature);
    const monitor::Reporter reporter("customHeat");
    problem.finalizeInitialization();

    while (!clock.finished()) {
        clock.advance();
        equation.reset();
        equation.ddt(capacity, previous);
        equation.diffusion(conductivity);
        equation.source(source);
        const auto result = equation.solve();
        reporter.record({{"time", clock.value()}, {"residual", result.relative_residual}});
        if (!result.converged()) return SolverResult{result.status};
        problem.output.writeIfDue(clock);
    }
    return SolverResult::completed();
}

const babelsim::SolverRegistration registration(
    "customHeat", runCustomHeat, "External transient heat solver.");

} // namespace
