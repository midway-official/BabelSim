#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"
#include "description.h"
#include "babelsim/time_discretization.h"
#include "babelsim/solver.h"
#include "babelsim/monitor.h"

namespace babelsim {
SolverResult runHeat(Case& problem) {
    const monitor::Reporter reporter("heat");
    const auto& spec = physics::heat::description();
    const auto config = problem.read.config(spec);
    const auto method = problem.read.methods().time;
    const auto& physics = config.physics;
    const double capacity = physics.number("density") * physics.number("heatCapacity");
    const double conductivity = physics.number("conductivity");
    const double source = physics.number("source");

    auto& T = problem.load.scalarField("T");
    auto temperature = problem.equation("temperature", T);
    auto time = problem.timeStepper();
    auto& T_old = time.history(T);
    problem.output.metric("T",0);
    problem.finalizeInitialization();

    while (!time.finished()) {
        time.advance();
        if (method == TimeMethod::BDF2 && T_old.levels() >= 2)
            time::predict(T, T_old, method);
        temperature.reset();
        temperature.ddt(capacity, T_old);
        temperature.diffusion(conductivity);
        temperature.source(source);
        const auto result = temperature.solve();

        problem.output.metric("T",result.relative_residual);
        reporter.record({{"time", time.value()}, {"residual", result.relative_residual}});
        if (!result.converged()) return SolverResult{result.status};
        problem.output.writeIfDue(time);
    }
    return SolverResult::completed();
}
const SolverRegistration heat(physics::heat::description(), runHeat);
}
