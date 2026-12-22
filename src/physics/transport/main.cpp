#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"
#include "description.h"
#include "babelsim/time_discretization.h"
#include "babelsim/solver.h"
#include "babelsim/monitor.h"

namespace babelsim {
SolverResult runTransport(Case& problem) {
    const monitor::Reporter reporter("transport");
    const auto& spec = physics::transport::description();
    const auto config = problem.read.config(spec);
    const auto& physics = config.physics;
    const double storage = physics.number("storage");
    const double diffusivity = physics.number("diffusivity");
    const double source = physics.number("source");
    const auto method = problem.read.methods().time;

    auto& C = problem.load.scalarField("C");
    auto& U = problem.load.vectorField("U");
    auto& phi = problem.create.faceScalarField("phi");
    auto transport = problem.equation("transport", C);
    phi = math::flux(U, transport.options());
    C.setBoundaryFlux(phi);
    auto time = problem.timeStepper();
    auto& C_old = time.history(C);
    problem.output.metric("C",0);
    problem.finalizeInitialization();

    while (!time.finished()) {
        time.advance();
        if (U.hasBoundarySources()) phi = math::flux(U, transport.options());
        if (method == TimeMethod::BDF2 && C_old.levels() >= 2)
            time::predict(C, C_old, method);
        transport.reset();
        transport.ddt(storage, C_old);
        transport.convection(phi);
        transport.diffusion(diffusivity);
        transport.source(source);
        const auto result = transport.solve();

        problem.output.metric("C",result.relative_residual);
        reporter.record({{"time", time.value()}, {"residual", result.relative_residual}});
        if (!result.converged()) return SolverResult{result.status};
        problem.output.writeIfDue(time);
    }
    return SolverResult::completed();
}
const SolverRegistration transport(physics::transport::description(), runTransport);
}
