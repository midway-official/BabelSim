#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"
#include "babelsim/math.h"
#include "babelsim/monitor.h"
#include "babelsim/solver.h"
#include "babelsim/time_step.h"
#include <algorithm>
#include <stdexcept>

namespace {
const babelsim::ModuleDescription& description() {
    using namespace babelsim;
    static const auto spec = [] {
        ModuleDescription result;
        result.solver("coupledScalar", "Two scalar diffusion equations with conservative exchange.",
                      {TimeMethod::Euler});
        result.addScalarField("T", "1", "First scalar.").template_value = "1";
        result.addScalarField("C", "1", "Second scalar.");
        result.addScalarField("total", "1", "Conserved sum.", FieldRole::Output);
        result.physicsNumber("diffusivity", "m^2/s", "Common diffusion coefficient.")
            .min(0).example(0.1);
        result.physicsNumber("coupling", "1/s", "Exchange coefficient.")
            .min(0).example(0.2);
        result.solutionInteger("coupling.maxIterations", "Maximum iterations per time step.")
            .defaultValue(100).min(1).max(10000);
        result.solutionNumber("convergence.coupling", "Relative change tolerance.")
            .defaultValue(1e-10).positive();
        result.addEquation("temperature", "T", {"diffusion"}, "First exchange equation.");
        result.addEquation("concentration", "C", {"diffusion"}, "Second exchange equation.");
        return result;
    }();
    return spec;
}

babelsim::SolverResult runCoupled(babelsim::Case& problem) {
    using namespace babelsim;
    const auto& spec = description();
    const auto config = problem.read.config(spec);
    const double diffusivity = config.physics.number("diffusivity");
    const double coupling = config.physics.number("coupling");
    const int maxIterations = config.solution.integer("coupling.maxIterations");
    const double tolerance = config.solution.number("convergence.coupling");
    auto& T = problem.load.scalarField("T");
    auto& C = problem.load.scalarField("C");
    auto& total = problem.create.scalarField("total");
    problem.output.select(total);
    auto temperature = problem.equation("temperature", T);
    auto concentration = problem.equation("concentration", C);
    auto clock = problem.timeStepper();
    auto& oldT = clock.history(T);
    auto& oldC = clock.history(C);
    clock.histories().trackForRollback(total);
    const monitor::Reporter reporter("coupledScalar");
    problem.finalizeInitialization();
    while (!clock.finished()) {
        auto step = clock.beginStep();
        bool settled = false;
        for (int iteration = 0; iteration < maxIterations; ++iteration) {
            const auto previousT = T.snapshot();
            const auto previousC = C.snapshot();
            temperature.reset();
            temperature.ddt(1.0, oldT);
            temperature.diffusion(diffusivity);
            temperature.reaction(coupling);
            temperature.source(C, coupling);
            const auto solveT = temperature.solve();
            if (!solveT.converged()) return SolverResult{solveT.status};
            concentration.reset();
            concentration.ddt(1.0, oldC);
            concentration.diffusion(diffusivity);
            concentration.reaction(coupling);
            concentration.source(T, coupling);
            const auto solveC = concentration.solve();
            if (!solveC.converged()) return SolverResult{solveC.status};
            const double change = std::max(diagnostics::relativeChange(T, previousT),
                                           diagnostics::relativeChange(C, previousC));
            if (change <= tolerance) {
                settled = true;
                break;
            }
        }
        reporter.record({{"time", clock.value()}, {"settled", settled ? 1.0 : 0.0}});
        if (!settled) return SolverResult::notConverged();
        total.assign(T + C);
        step.accept();
        problem.output.writeIfDue(clock);
    }
    return SolverResult::completed();
}
const babelsim::SolverRegistration registration(description(), runCoupled);
} // namespace
