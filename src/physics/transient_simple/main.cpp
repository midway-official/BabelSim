#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"
#include "babelsim/geometry.h"
#include "babelsim/solver.h"
#include "../RANS/api.h"
#include "babelsim/monitor.h"

namespace babelsim {
SolverResult runTransientSimple(Case& problem) {
    const monitor::Reporter reporter("Transient SIMPLE");
    problem.read.timeMethod({TimeMethod::Euler, TimeMethod::BDF2});
    const auto fluid = rans::FluidConfig::read(problem.read.physics());
    const auto coupling = problem.read.solution("coupling");
    const auto convergence = problem.read.solution("convergence");
    const int maxIterations = coupling.integer("maxIterations");
    const double velocityRelaxation = coupling.number("velocityRelaxation");
    const double pressureRelaxation = coupling.number("pressureRelaxation");
    const double continuityTolerance = convergence.number("continuity");
    const double velocityTolerance = convergence.number("velocity");
    const double momentumTolerance = convergence.number("momentum");
    const double pressureTolerance = convergence.number("pressureCorrection");

    auto& U = problem.load.vectorField("U");
    auto& p = problem.load.scalarField("p");
    auto& phi = problem.create.faceScalarField("phi");
    auto& pPrime = problem.create.correctionField(p, "pPrime");
    auto momentumEquation = problem.equation("momentum", U, {"convection", "diffusion"});
    auto pressureCorrectionEquation = problem.equation("pressureCorrection", pPrime, {"diffusion"});
    const auto pressureOptions = pressureCorrectionEquation.options("diffusion");
    const int pressureSolves = pressureOptions.diffusion == DiffusionMethod::Orthogonal
        ? 1 : coupling.integer("nonOrthogonalCorrections") + 1;

    phi = math::flux(U, momentumEquation.options());
    auto turbulence = rans::create(problem, U, phi, fluid, momentumEquation.options());
    const auto& muEff = turbulence.effectiveViscosity();
    const auto V = geometry::cellVolumes(problem.mesh());
    const auto Sf = geometry::faceAreaVectors(problem.mesh());
    const auto Af = geometry::faceAreas(problem.mesh());
    auto time = problem.timeStepper();
    auto& U_old = time.history(U);
    time.histories().trackForRollback(p, phi);
    turbulence.registerTimeState(time.histories());
    problem.output.metric("U",0);
    problem.output.metric("p",0);
    problem.finalizeInitialization();

    while (time.value() < time.end()) {
        time.advance();
        turbulence.beginStep();
        bool converged = false;
        for (int iter = 0; iter < maxIterations; ++iter) {
            const VectorField U_previous = U; // previous SIMPLE iterate, not physical time history

            // Assemble the momentum equation.
            momentumEquation.reset();
            equ::ddt(momentumEquation, fluid.density, U_old);
            momentumEquation.convection(phi, fluid.density);
            momentumEquation.diffusion(muEff);
            equ::source(momentumEquation, -math::grad(p, pressureOptions));
            if (turbulence)
            equ::source(momentumEquation, math::div(
                turbulence.deviatoricStressRemainder(U), momentumEquation.options()));

            // Measure the current outer iterate before relaxation or prediction.
            const double rU = diagnostics::relativeResidual(momentumEquation, U);
            if (!diagnostics::all(std::isfinite(rU))) return SolverResult::numericalFailure();
            equ::relax(momentumEquation, U_previous, velocityRelaxation);
            // Preserve SIMPLE row normalization; V/aP below uses these scaled rows.
            equ::scale(momentumEquation, velocityRelaxation);
            const auto aP = momentumEquation.diagonal();
            const auto rAU = V / aP;
            const auto velocitySolve = equ::solve(momentumEquation);
            if (!diagnostics::all(velocitySolve.healthy())) return SolverResult::numericalFailure();

            // Rhie-Chow interpolation; physical boundary fluxes remain unchanged.
            const auto gradP = math::grad(p, pressureOptions);
            auto phiH = math::flux(U, momentumEquation.options());
            const auto interpolatedGradientFlux =
                math::dot(math::interpolate(rAU * gradP, pressureOptions), Sf);
            const auto normalGradientFlux =
                math::interpolate(rAU, pressureOptions.coefficientOptions()) * math::normalGradient(p, gradP, pressureOptions) * Af;
            math::add(interpolatedGradientFlux, phiH, math::FaceRegion::Interior);
            math::subtract(normalGradientFlux, phiH, math::FaceRegion::Interior);
            const auto divPhiH = math::div(phiH);

            pPrime.fill(0.0);
            bool pressureConverged = true;
            double pressureLinearResidual = 0.0;
            for (int correction = 0; correction < pressureSolves; ++correction) {
                pressureCorrectionEquation.reset();
                pressureCorrectionEquation.diffusion(rAU);
                equ::source(pressureCorrectionEquation, -divPhiH);
                pressureCorrectionEquation.anchorIfNeeded(0.0);
                const auto pressureSolve = equ::solve(pressureCorrectionEquation);
                if (!diagnostics::all(pressureSolve.healthy())) return SolverResult::numericalFailure();
                pressureConverged = pressureConverged && pressureSolve.converged();
                pressureLinearResidual = pressureSolve.relative_residual;
            }

            p += pressureRelaxation * pPrime;
            auto pressureFlux = equ::faceFlux(pressureCorrectionEquation, pPrime);
            // Preserve this transient algorithm's coupled pressure/velocity relaxation.
            pPrime *= pressureRelaxation;
            pressureFlux *= pressureRelaxation;
            U -= rAU * math::grad(pPrime, pressureOptions);
            phi = phiH + pressureFlux;

            bool turbulenceConverged = true;
            double dTurbulence = 0.0, rTurbulence = 0.0;
            if (turbulence) {
                const auto result = turbulence.solveTransport();
                dTurbulence = result.relativeChange();
                rTurbulence = result.initialResidual();
                if (!diagnostics::all(result.healthy() && std::isfinite(dTurbulence) && std::isfinite(rTurbulence))) return SolverResult::numericalFailure();
                turbulenceConverged = result.linearConverged()
                    && dTurbulence <= turbulence.tolerance()
                    && rTurbulence <= turbulence.tolerance();
            }

            const double dU = diagnostics::relativeChange(U, U_previous);
            const double dP = diagnostics::relativeMagnitude(pPrime, p);
            const auto mass = diagnostics::fluxBalance(phi);
            if (!diagnostics::all(std::isfinite(rU) && std::isfinite(dU)
                && std::isfinite(dP) && std::isfinite(mass.relative))) return SolverResult::numericalFailure();
            const bool linearConverged = velocitySolve.converged() && pressureConverged;
            converged = diagnostics::all(linearConverged && turbulenceConverged
                && rU <= momentumTolerance && dU <= velocityTolerance
                && dP <= pressureTolerance && mass.relative <= continuityTolerance);

            problem.output.metric("U",velocitySolve.relative_residual);
            problem.output.metric("p",pressureLinearResidual);
            reporter.iteration(iter + 1, maxIterations, converged, {
                {"mass", mass.relative}, {"dU", dU}, {"rU", rU}, {"dP", dP},
                {"linP", pressureLinearResidual}, {"dTurb", dTurbulence}, {"rTurb", rTurbulence},
                {"linear", linearConverged ? "ok" : "inexact"}, {"converged", converged}});
            if (converged) break;
        }
        if (!converged) return SolverResult::notConverged();
        problem.output.writeIfDue(time);
    }
    return SolverResult::completed();
}
const SolverRegistration transient_simple("transientSimple", runTransientSimple, "Transient incompressible SIMPLE coupling.");
}
