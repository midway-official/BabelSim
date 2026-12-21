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
struct CoupledConfig { double diffusivity, coupling, tolerance; int iterations; };
const babelsim::ConfigurationDescription<CoupledConfig>& description() {
    using namespace babelsim;
    static const auto spec = [] {
        ConfigurationDescription<CoupledConfig> result;
        result.name = "coupledScalar";
        result.explanation = "Two scalar diffusion equations with conservative exchange.";
        result.fields = {
            {"T", DescribedFieldType::Scalar, DescribedFieldLocation::Cell, FieldRole::Input, "1", "First scalar.", "1"},
            {"C", DescribedFieldType::Scalar, DescribedFieldLocation::Cell, FieldRole::Input, "1", "Second scalar.", "0"},
            {"total", DescribedFieldType::Scalar, DescribedFieldLocation::Cell, FieldRole::Output, "1", "Conserved sum.", "0", FieldInitialization::Computed, {}}};
        result.physics("diffusivity", &CoupledConfig::diffusivity)
            .unit("m^2/s").min(0).example(0.1).description("Common diffusion coefficient.");
        result.physics("coupling", &CoupledConfig::coupling)
            .unit("1/s").min(0).example(0.2).description("Exchange coefficient.");
        result.solution("coupling.maxIterations", &CoupledConfig::iterations)
            .defaultValue(100).min(1).max(10000).description("Maximum iterations per time step.");
        result.solution("convergence.coupling", &CoupledConfig::tolerance)
            .defaultValue(1e-10).positive().description("Relative change tolerance.");
        result.supports_case_template = true;
        result.equations = {{"temperature", "T", {"diffusion"}, "First exchange equation."},
            {"concentration", "C", {"diffusion"}, "Second exchange equation."}};
        result.time_methods = {TimeMethod::Euler};
        result.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry"};
        return result;
    }();
    return spec;
}

babelsim::SolverResult runCoupled(babelsim::Case& problem) {
    using namespace babelsim;
    const auto& spec = description();
    const auto config = problem.read.config(spec);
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
        for (int iteration = 0; iteration < config.iterations; ++iteration) {
            const auto previousT = T.snapshot();
            const auto previousC = C.snapshot();
            temperature.reset();
            temperature.ddt(1.0, oldT);
            temperature.diffusion(config.diffusivity);
            temperature.reaction(config.coupling);
            temperature.source(C, config.coupling);
            const auto solveT = temperature.solve();
            if (!solveT.converged()) return SolverResult{solveT.status};
            concentration.reset();
            concentration.ddt(1.0, oldC);
            concentration.diffusion(config.diffusivity);
            concentration.reaction(config.coupling);
            concentration.source(T, config.coupling);
            const auto solveC = concentration.solve();
            if (!solveC.converged()) return SolverResult{solveC.status};
            const double change = std::max(diagnostics::relativeChange(T, previousT),
                                           diagnostics::relativeChange(C, previousC));
            if (change <= config.tolerance) {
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
const babelsim::SolverRegistration registration("coupledScalar", runCoupled, &description());
} // namespace
