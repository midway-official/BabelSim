#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"
#include "babelsim/model_description.h"
#include "babelsim/time_discretization.h"
#include "babelsim/time_step.h"
#include "babelsim/monitor.h"

namespace {
const babelsim::ModuleDescription& description() {
    static const babelsim::ModuleDescription spec = [] {
        using namespace babelsim;
        ModuleDescription result;
        result.solver("customHeat", "External heat solver using public time/history tools.",
                      {TimeMethod::Euler, TimeMethod::BDF2});
        result.addScalarField("T", "K", "Temperature.");
        result.physicsNumber("density", "kg/m^3", "Constant material density.")
            .positive().example(1.0);
        result.physicsNumber("heatCapacity", "J/(kg*K)", "Specific heat capacity.")
            .positive().example(1.0);
        result.physicsNumber("conductivity", "W/(m*K)", "Thermal conductivity.")
            .min(0).example(0.1);
        result.physicsNumber("source", "W/m^3", "Volumetric heat source.")
            .defaultValue(0.0).example(1.0);
        result.addEquation("temperature", "T", {"diffusion"}, "Heat conduction equation.");
        return result;
    }();
    return spec;
}
babelsim::SolverResult runCustomHeat(babelsim::Case& problem) {
    using namespace babelsim;
    const auto& spec = description();
    const auto config = problem.read.config(spec);
    const auto method = problem.read.methods().time;
    const auto& physics = config.physics;
    const double capacity = physics.number("density") * physics.number("heatCapacity");
    const double conductivity = physics.number("conductivity");
    const double source = physics.number("source");
    auto& T = problem.load.scalarField("T");
    auto equation = problem.equation("temperature", T);
    auto clock = problem.timeStepper();
    auto& history = clock.history(T);
    const monitor::Reporter reporter("customHeat");
    problem.finalizeInitialization();

    while (!clock.finished()) {
        auto step = clock.beginStep();
        if (method == TimeMethod::BDF2 && history.levels() >= 2)
            time::predict(T, history, method);
        equation.reset();
        equation.ddt(capacity, history);
        equation.diffusion(conductivity);
        equation.source(source);
        const auto result = equation.solve();
        reporter.record({{"time", clock.value()}, {"residual", result.relative_residual}});
        if (!result.converged()) return SolverResult{result.status};
        step.accept();
        problem.output.writeIfDue(clock);
    }
    return SolverResult::completed();
}

const babelsim::SolverRegistration registration(description(), runCustomHeat);
} // namespace
