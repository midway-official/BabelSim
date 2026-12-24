#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"
#include "babelsim/geometry.h"
#include "babelsim/solver.h"
#include "../RANS/api.h"
#include "babelsim/monitor.h"

namespace babelsim {
SolverResult runSimple(Case& problem) {
    const monitor::Reporter reporter("SIMPLE");
    problem.read.timeMethod({TimeMethod::Steady});
    const auto fluid = rans::FluidConfig::read(problem.read.physics());
    const auto coupling = problem.read.solution("coupling");
    const auto convergence = problem.read.solution("convergence");
    const int maxIterations = coupling.integer("maxIterations");
    const int nCorrectors = coupling.contains("nCorrectors")
        ? coupling.integer("nCorrectors") : 1;
    const int maxCorrectors = coupling.contains("maxCorrectors")
        ? coupling.integer("maxCorrectors") : nCorrectors;
    const double velocityRelaxation = coupling.number("velocityRelaxation");
    const double pressureRelaxation = coupling.number("pressureRelaxation");
    const double continuityTolerance = convergence.number("continuity");
    const double velocityTolerance = convergence.number("velocity");
    const double momentumTolerance = convergence.number("momentum");
    const double pressureTolerance = convergence.number("pressureCorrection");
    if (maxIterations < 1 || nCorrectors < 1 || maxCorrectors < nCorrectors)
        throw std::invalid_argument(
            "SIMPLE requires positive iteration counts and nCorrectors <= maxCorrectors");

    auto& U = problem.load.vectorField("U");
    auto& p = problem.load.scalarField("p");
    auto& phi = problem.create.faceScalarField("phi");
    auto& pPrime = problem.create.correctionField(p, "pPrime");
    auto momentumEquation = problem.equation("momentum", U, {"convection", "diffusion"});
    const auto pressureControl = readEquationControl(problem, "pressureCorrection", pPrime, {"diffusion"});
    equ::ScalarDiffusion pressureCorrectionEquation(pPrime, pressureControl, "diffusion");
    const auto pressureOptions = pressureControl.options("diffusion");
    const int pressureSolves = pressureOptions.diffusion == DiffusionMethod::Orthogonal
        ? 1 : coupling.integer("nonOrthogonalCorrections") + 1;

    phi = math::flux(U, momentumEquation.options());
    auto turbulence = rans::create(problem, U, phi, fluid, momentumEquation.options());
    const auto& muEff = turbulence.effectiveViscosity();
    const auto V = geometry::cellVolumes(problem.mesh());
    const auto Sf = geometry::faceAreaVectors(problem.mesh());
    problem.output.metric("U",0);
    problem.output.metric("p",0);
    problem.finalizeInitialization();

    bool converged = false;
    for (int iter = 0; iter < maxIterations; ++iter) {
        const VectorField U_previous = U; // previous SIMPLE iterate, not physical time history

        // Assemble the momentum equation.
        momentumEquation.reset();
        momentumEquation.convection(phi, fluid.density);
        momentumEquation.diffusion(muEff);
        // The predictor only changes U. Reuse this gradient in Rhie-Chow.
        const auto gradP = math::grad(p, pressureOptions);
        equ::source(momentumEquation, gradP, -1.0);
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
        auto phiH = math::flux(U, momentumEquation.options());
        const auto interpolatedGradientFlux =
            math::dot(math::interpolate(rAU * gradP, pressureOptions), Sf);
        const auto rAUf = math::interpolate(rAU, pressureOptions.coefficientOptions());
        const auto normalGradientFlux = math::flux(rAUf, p, gradP, pressureOptions);
        math::add(interpolatedGradientFlux, phiH, math::FaceRegion::Interior);
        math::subtract(normalGradientFlux, phiH, math::FaceRegion::Interior);
        // rAUf is frozen for this momentum predictor. Reuse the assembled
        // pressure matrix for every adaptive correction in this outer pass.
        pressureCorrectionEquation.assemble(rAUf, 0.0);
        phi = phiH;
        bool pressureConverged = true;
        double pressureLinearResidual = 0.0;
        int correctionsUsed = 0;
        for (int corrector = 0; corrector < maxCorrectors; ++corrector) {
            // Each pass solves the remaining flux imbalance left by the
            // previous pressure correction. SIMPLE keeps the same momentum
            // predictor while the pressure/velocity/flux state is corrected.
            pPrime.fill(0.0);
            const auto pressureSource = -math::div(phi);
            for (int correction = 0; correction < pressureSolves; ++correction) {
                const auto pressureSolve = pressureCorrectionEquation.solve(
                    pressureSource, pressureControl.linear);
                if (!diagnostics::all(pressureSolve.healthy())) return SolverResult::numericalFailure();
                pressureConverged = pressureConverged && pressureSolve.converged();
                pressureLinearResidual = pressureSolve.relative_residual;
            }

            p.addScaled(pressureRelaxation, pPrime);
            auto pressureFlux = pressureCorrectionEquation.faceFlux();
            U.addProduct(-1.0, rAU, math::grad(pPrime, pressureOptions));
            phi += pressureFlux;
            correctionsUsed = corrector + 1;

            // Avoid an extra global reduction for fixed-count runs and at the
            // configured cap. The normal outer convergence check handles the
            // final flux balance in both cases.
            if (correctionsUsed >= nCorrectors && correctionsUsed < maxCorrectors) {
                const auto correctedMass = diagnostics::fluxBalance(phi);
                if (!diagnostics::all(std::isfinite(correctedMass.relative)))
                    return SolverResult::numericalFailure();
                if (correctedMass.relative <= continuityTolerance) break;
            }
        }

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
            {"correctors", correctionsUsed},
            {"linP", pressureLinearResidual}, {"dTurb", dTurbulence}, {"rTurb", rTurbulence},
            {"linear", linearConverged ? "ok" : "inexact"}, {"converged", converged}});
        if (converged) break;
    }
    if (!converged) return SolverResult::notConverged();
    problem.output.writeNow();
    return SolverResult::completed();
}
const SolverRegistration simple("simple", runSimple, "Steady incompressible SIMPLE coupling.");
}
