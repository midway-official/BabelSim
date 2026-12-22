#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"
#include "babelsim/model_description.h"
#include "babelsim/time_discretization.h"
#include "babelsim/time_step.h"
#include "babelsim/monitor.h"

namespace {
struct HeatConfig {
    double density, heatCapacity, conductivity, source;
};

const babelsim::ConfigurationDescription<HeatConfig>& description() {
    static const babelsim::ConfigurationDescription<HeatConfig> spec = [] {
        using namespace babelsim;
        ConfigurationDescription<HeatConfig> result;
        result.name = "customHeat";
        result.explanation = "External heat solver using public time/history tools.";
        result.addScalarField("T", "K", "Temperature.");
        result.physics("density", &HeatConfig::density)
            .unit("kg/m^3").positive().example(1).description("Constant material density.");
        result.physics("heatCapacity", &HeatConfig::heatCapacity)
            .unit("J/(kg*K)").positive().example(1).description("Specific heat capacity.");
        result.physics("conductivity", &HeatConfig::conductivity)
            .unit("W/(m*K)").min(0).example(0.1).description("Thermal conductivity.");
        result.physics("source", &HeatConfig::source)
            .unit("W/m^3").defaultValue(0).example(1).description("Volumetric heat source.");
        result.addEquation("temperature", "T", {"diffusion"}, "Heat conduction equation.");
        result.time_methods = {TimeMethod::Euler, TimeMethod::BDF2};
        result.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry"};
        result.supports_case_template = true;
        return result;
    }();
    return spec;
}
babelsim::SolverResult runCustomHeat(babelsim::Case& problem) {
    using namespace babelsim;
    const auto& spec = description();
    const auto config = problem.read.config(spec);
    const auto method = problem.read.methods().time;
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
        equation.ddt(config.density * config.heatCapacity, history);
        equation.diffusion(config.conductivity);
        equation.source(config.source);
        const auto result = equation.solve();
        reporter.record({{"time", clock.value()}, {"residual", result.relative_residual}});
        if (!result.converged()) return SolverResult{result.status};
        step.accept();
        problem.output.writeIfDue(clock);
    }
    return SolverResult::completed();
}

const babelsim::SolverRegistration registration("customHeat", runCustomHeat, &description());
} // namespace
