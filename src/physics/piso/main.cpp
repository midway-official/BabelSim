#include "babelsim/application.h"
#include "babelsim/case.h"
#include "babelsim/equ.h"
#include "description.h"
#include "babelsim/time_discretization.h"
#include "babelsim/geometry.h"
#include "babelsim/solver.h"
#include "../RANS/api.h"
#include "babelsim/monitor.h"
#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace babelsim {
namespace {

// Static mesh, volumetric phi. These are the same old-time RHS weights as
// equ::ddt, including Euler startup and a shortened/variable BDF2 step.
// See OpenFOAM-10 backwardDdtScheme::fvcDdtPhiCorr and ddtScheme::fvcDdtPhiCoeff.
ScalarField temporalFluxCorrection(
    const time::History<Vec3>& velocity,
    const time::History<double>& flux,
    TimeMethod method, const OperatorOptions& options)
{
    time::requireMatching(velocity, flux);
    if (method == TimeMethod::Steady)
        throw std::invalid_argument("PISO requires transient histories");
    const auto weights = time::weights(method, velocity);
    const double previousWeight = weights.previous, olderWeight = weights.older;
    const auto mismatch = flux.previous() - math::flux(velocity.previous(), options);
    auto correction = previousWeight * mismatch;
    if (olderWeight != 0.0)
        correction += olderWeight * (flux.older() - math::flux(velocity.older(), options));

    // Flux-normalised coupling: avoid amplifying a history discrepancy on a
    // stagnant/reversing face. No dimensional epsilon changes the flow scale.
    const auto coupling = fieldBinary(mismatch, flux.previous(), [](double e, double f) {
        if (e == 0.0) return 1.0;
        if (f == 0.0) return 0.0;
        return std::max(0.0, 1.0 - std::abs(e) / std::abs(f));
    });
    ScalarField result(flux.previous().mesh(), FieldLocation::Face, "piso.ddtFlux");
    result.fill(0.0);
    // Includes inter-partition faces; prescribed physical boundary fluxes are
    // handled by U/p constraints, never by old-time interpolation corrections.
    math::add(coupling * correction, result, math::FaceRegion::Interior);
    return result;
}

struct ConsistentResponse {
    ScalarField velocity;
    ScalarField faces;
    ScalarField velocityChange;
    ScalarField fluxWeights;
};

ConsistentResponse consistentResponse(const equ::Equation<Vec3>& momentum,
                                      const ScalarField& diagonal, const ScalarField& volumes,
                                      const ScalarField& originalVelocity,
                                      const ScalarField& originalFaces,
                                      const OperatorOptions& pressureOptions) {
    // Approximate the neighbour velocity corrections by the local
    // correction. Bound the resulting diagonal response away from zero.
    const auto rowSum = diagonal + equ::offDiagonalSum(momentum);
    auto velocity = volumes / fieldBinary(rowSum, diagonal, [](double row, double aP) {
                        return std::max(row, 0.1 * aP);
                    });
    auto faces = math::interpolate(velocity, pressureOptions.coefficientOptions());
    auto velocityChange = velocity - originalVelocity;
    auto fluxWeights = (faces - originalFaces) * geometry::faceAreas(volumes.mesh());
    return {std::move(velocity), std::move(faces), std::move(velocityChange),
            std::move(fluxWeights)};
}

} // namespace

// 瞬态 PISO。每遍预测--修正外迭代组装并求解一次动量预测方程，随后用 nCorrectors
// 次校正重新计算非对角动量作用 H(U)，再投影通量；不能重复投影已经守恒的 phi。
// 修正步不做压力欠松弛。瞬态 SIMPLE 则相反：
// 步内反复做带欠松弛的动量/压力迭代直到收敛，没有独立修正结构。
// maxIterations 把整个预测--修正流程重复为 Picard 外层迭代，只用于非线性项与
// 湍流模型的耦合，默认 1 即标准 PISO。
// 动量预测可以欠松弛：修正步始终施加完整修正，因此修正后通量的守恒性与
// velocityRelaxation 无关。默认 1 为不欠松弛的 PISO；若指定小于 1，使用实际
// 松弛后矩阵的对角响应，不再通过 SIMPLE 风格的额外缩放取消该响应。
SolverResult runPiso(Case& problem) {
    const monitor::Reporter reporter("PISO");
    const auto& spec = physics::piso::description();
    const auto config = problem.read.config(spec);
    const auto fluid = rans::FluidConfig::read(config);
    const auto& solution = config.solution;
    const auto nCorrectors = solution.integer("coupling.nCorrectors");
    const auto maxCorrectors = solution.integer("coupling.maxCorrectors");
    const auto maxIterations = solution.integer("coupling.maxIterations");
    const auto initialNonOrthogonalCorrections =
        solution.integer("coupling.initialNonOrthogonalCorrections");
    const auto nonOrthogonalCorrections = solution.integer("coupling.nonOrthogonalCorrections");
    const auto initializePotentialFlow = solution.integer("coupling.initializePotentialFlow");
    const auto consistentPressureCorrection = solution.integer("coupling.consistentPressureCorrection");
    const auto velocityRelaxation = solution.number("coupling.velocityRelaxation");
    const auto couplingTolerance = solution.number("convergence.coupling");
    const auto continuityTolerance = solution.number("convergence.continuity");
    const auto velocityTolerance = solution.number("convergence.velocity");
    const auto momentumTolerance = solution.number("convergence.momentum");
    const auto pressureCorrectionTolerance = solution.number("convergence.pressureCorrection");
    const auto turbulenceMode = solution.word("turbulence.coupling");
    const auto turbulenceMaxIterations = solution.integer("turbulence.maxIterations");
    std::optional<double> intermediatePressureRelativeTolerance;
    if (solution.contains("coupling.intermediatePressureRelativeTolerance"))
        intermediatePressureRelativeTolerance =
            solution.number("coupling.intermediatePressureRelativeTolerance");
    std::optional<int> configuredTurbulenceCorrectors;
    if (solution.contains("turbulence.correctors"))
        configuredTurbulenceCorrectors = solution.integer("turbulence.correctors");
    const auto& methods = problem.read.methods();

    auto& U = problem.load.vectorField("U");
    auto& p = problem.load.scalarField("p");
    auto& phi = problem.create.faceScalarField("phi");
    auto& pPrime = problem.create.correctionField(p, "pPrime");
    auto momentumEquation = problem.equation("momentum", U);
    const auto pressureControl = readEquationControl(problem, spec.equation("pressureCorrection"), p);
    equ::ScalarDiffusion pressureEquation(p, pressureControl, "diffusion");
    // The auxiliary initial projection reuses the pressure numerical profile.
    auto potentialEquation = equ::createEquation(pPrime, pressureControl);
    const auto pressureOptions = pressureControl.options("diffusion");
    auto intermediatePressure = pressureControl.linear;
    if (intermediatePressureRelativeTolerance) {
        intermediatePressure.relative_tolerance =
            *intermediatePressureRelativeTolerance;
        if (nCorrectors < 2 ||
            intermediatePressure.relative_tolerance <= pressureControl.linear.relative_tolerance ||
            intermediatePressure.relative_tolerance >= 1.0) {
            throw std::invalid_argument(
                "intermediatePressureRelativeTolerance requires nCorrectors >= 2 and a "
                "tolerance between the final pressure relative tolerance and 1");
        }
    }
    const int pressureSolves = pressureOptions.diffusion == DiffusionMethod::Orthogonal
        ? 1 : nonOrthogonalCorrections + 1;
    const int initialPressureSolves = pressureOptions.diffusion == DiffusionMethod::Orthogonal
        ? 1 : initialNonOrthogonalCorrections + 1;

    phi = math::flux(U, pressureOptions);
    if (initializePotentialFlow && !problem.checking() && !problem.restarting()) {
        // Establish a conservative initial face flux before it enters convection
        // and the first physical time history. The potential is not pressure.
        const auto initialImbalance = math::div(phi);
        for (int correction = 0; correction < initialPressureSolves; ++correction) {
            potentialEquation.reset();
            equ::laplacian(potentialEquation, 1.0, -1, "diffusion");
            equ::source(potentialEquation, -initialImbalance);
            potentialEquation.anchorIfNeeded(0.0);
            const auto initialSolve = equ::solve(potentialEquation);
            if (!diagnostics::all(initialSolve.converged())) return SolverResult::numericalFailure();
        }
        U -= math::grad(pPrime, pressureOptions);
        phi += equ::faceFlux(potentialEquation, pPrime);
        U.setBoundaryFlux(phi);
        pPrime.fill(0.0);
        reporter.record({{"initialMass", diagnostics::fluxBalance(phi).relative},
            {"initialUmax", math::max(math::mag(U))},
            {"initialPressureSolves", initialPressureSolves}});
    }
    // Model inputs and histories use the final projected initial state.
    auto turbulence = rans::create(problem, U, phi, fluid, momentumEquation.options());
    const auto& muEff = turbulence.effectiveViscosity();
    const bool segregatedTurbulence = turbulenceMode == "segregated";
    if (segregatedTurbulence && maxIterations != 1)
        throw std::invalid_argument("segregated turbulence requires one PISO momentum pass");
    if (segregatedTurbulence && turbulence
        && turbulence.relaxation() != 1.0)
        throw std::invalid_argument("single-pass transient turbulence requires turbulence.relaxation 1");
    // With one momentum pass, converge the model's relaxed transport equations
    // at the SAME time level. Otherwise relaxation changes physical time rates.
    // Group model Picard solves before rebuilding the flow equations. History
    // is still saved exactly once per physical step. The legacy multi-pass
    // default remains one model correction per flow pass.
    const int turbulenceCorrections = configuredTurbulenceCorrectors ? *configuredTurbulenceCorrectors
        : (turbulence && maxIterations == 1 && !segregatedTurbulence ? turbulenceMaxIterations : 1);
    if (problem.checking()) {
        problem.read.resolvedDefault("solution.turbulence.correctors",std::to_string(turbulenceCorrections));
        problem.read.resolvedDefault("solution.coupling.intermediatePressureRelativeTolerance","off");
    }
    if (segregatedTurbulence && turbulenceCorrections != 1)
        throw std::invalid_argument("segregated turbulence requires one transport correction");
    const auto V = geometry::cellVolumes(problem.mesh());
    auto time = problem.timeStepper();
    auto& U_old = time.history(U);
    auto& phi_old = time.history(phi);
    time.histories().trackForRollback(p);
    turbulence.registerTimeState(time.histories());
    problem.output.metric("U",0);
    problem.output.metric("p",0);
    problem.finalizeInitialization();

    while (time.value() < time.end()) {
        time.advance();
        turbulence.beginStep();
        const auto temporalFlux = fluid.density * temporalFluxCorrection(
            U_old, phi_old, methods.time, pressureOptions);
        // Only pressure solves update p during the step. The last corrector
        // supplies the gradient used by the next momentum predictor.
        auto pressureGradient = math::grad(p, pressureOptions);

        bool converged = false;
        for (int iter = 0; iter < maxIterations; ++iter) {
            const VectorField U_previous = U; // 上一个外层迭代值，不是物理时间历史

            // 动量预测：每个时间步求解一次，除非要求额外的外层迭代。
            momentumEquation.reset();
            equ::ddt(momentumEquation, fluid.density, U_old);
            equ::div(momentumEquation, phi, fluid.density, "convection");
            equ::laplacian(momentumEquation, muEff, -1, "diffusion");
            equ::source(momentumEquation, -pressureGradient);
            if (turbulence)
            equ::source(momentumEquation, math::div(
                turbulence.deviatoricStressRemainder(U), momentumEquation.options()));

            // 在松弛或预测之前测量当前外层迭代的方程残差。
            const double rU = diagnostics::relativeResidual(momentumEquation, U);
            if (!diagnostics::all(std::isfinite(rU))) return SolverResult::numericalFailure();
            equ::relax(momentumEquation, U_previous, velocityRelaxation);
            const auto aP = momentumEquation.diagonal();
            const auto rAU = V / aP;
            const auto inverseAP = 1.0 / aP;
            const auto rAUf = math::interpolate(rAU, pressureOptions.coefficientOptions());
            std::optional<ConsistentResponse> consistent;
            if (consistentPressureCorrection)
                consistent.emplace(
                    consistentResponse(momentumEquation, aP, V, rAU, rAUf, pressureOptions));
            const auto& pressureFaces = consistent ? consistent->faces : rAUf;
            // Integrated non-pressure RHS of the frozen momentum equation.
            // Relaxation changes aP and b; the pressure source remains -V grad(p).
            const auto nonPressureRhs = momentumEquation.rhs() + V * pressureGradient;
            const auto velocitySolve = equ::solve(momentumEquation);
            if (!diagnostics::all(velocitySolve.healthy())) return SolverResult::numericalFailure();

            pressureEquation.assemble(pressureFaces, 0.0);
            const auto temporalFaceFlux = rAUf * temporalFlux;
            auto action = equ::apply(momentumEquation, U);
            VectorField HbyA = U; // retain physical U boundary constraints
            bool pressureConverged = true;
            double pressureLinearResidual = 0.0;
            double dP = 0.0, firstCouplingResidual = 0.0, couplingResidual = 0.0;
            int correctionsUsed = 0;
            for (int corrector = 0; corrector < maxCorrectors; ++corrector) {
                // A = diag(aP) + N. HbyA = (b0 - N U)/aP must use the
                // current corrected U. The previous pass already evaluated
                // its matrix action while measuring the coupling residual.
                HbyA = nonPressureRhs;
                HbyA -= action;
                HbyA.addProduct(1.0, aP, U);
                HbyA.assignProduct(inverseAP, HbyA);
                HbyA.setBoundaryFlux(phi);
                const ScalarField previousPressure = p;
                auto phiH = math::flux(HbyA, pressureOptions);
                math::add(temporalFaceFlux, phiH, math::FaceRegion::Interior);
                if (consistent) {
                    // Compensate for the response change using the old pressure.
                    // When p stops changing this recovers the original flux
                    // and velocity, including the physical-time flux term.
                    const auto normalGradient =
                        math::normalGradient(p, pressureGradient, pressureOptions);
                    phiH += consistent->fluxWeights * normalGradient;
                    HbyA += consistent->velocityChange * pressureGradient;
                }
                const auto pressureSourceTerm = -math::div(phiH);
                const bool intermediate = intermediatePressureRelativeTolerance &&
                                          corrector + 1 < nCorrectors;
                const auto& linear = intermediate ? intermediatePressure : pressureControl.linear;
                // Solve for total pressure. A limited non-orthogonal flux is
                // nonlinear: L(p + dp) != L(p) + L(dp). Splitting those fluxes
                // leaves the corrected velocity and conservative phi inconsistent.
                for (int correction = 0; correction < pressureSolves; ++correction) {
                    const auto pressureSolve = pressureEquation.solve(
                        pressureSourceTerm, linear, correction == 0 ? &pressureGradient : nullptr);
                    if (!diagnostics::all(pressureSolve.healthy())) return SolverResult::numericalFailure();
                    pressureConverged = pressureConverged && pressureSolve.converged();
                    if (!intermediate)
                        pressureLinearResidual =
                            std::max(pressureLinearResidual, pressureSolve.relative_residual);
                }
                // Use the same frozen explicit correction as the assembled
                // pressure equation, never a separately reconstructed flux.
                phi = phiH + pressureEquation.faceFlux();
                math::evaluate(math::ScalarGradient{p, pressureOptions}, pressureGradient);
                U = HbyA;
                math::subtract(consistent ? consistent->velocity : rAU, pressureGradient, U);
                U.setBoundaryFlux(phi);
                dP = std::max(dP, diagnostics::relativeChange(p, previousPressure));
                action = equ::apply(momentumEquation, U);
                const auto pressureSource = V * pressureGradient;
                const auto defect = nonPressureRhs - action - pressureSource;
                const auto norms = math::normsL2({nonPressureRhs, action, pressureSource, defect});
                const double scale = norms[0] + norms[1] + norms[2];
                couplingResidual = scale > 0.0 ? norms[3] / scale : norms[3];
                if (corrector == 0) firstCouplingResidual = couplingResidual;
                correctionsUsed = corrector + 1;
                const bool correctionDone = correctionsUsed >= nCorrectors
                    && couplingResidual <= couplingTolerance;
                if (corrector == 0 || correctionDone || correctionsUsed == maxCorrectors)
                    reporter.record({{"corrector", corrector + 1},
                        {"Umax", math::max(math::mag(U))},
                        {"coupling", couplingResidual}});
                if (correctionDone) break;
            }

            bool turbulenceConverged = true;
            bool turbulenceLinearConverged = true;
            double dTurbulence = 0.0, rTurbulence = 0.0;
            if (turbulence) {
                const auto result = turbulence.solveTransport(turbulenceCorrections);
                dTurbulence = result.relativeChange();
                rTurbulence = result.initialResidual();
                if (!diagnostics::all(result.healthy()))
                    return SolverResult::numericalFailure();
                turbulenceLinearConverged = diagnostics::all(result.linearConverged());
                turbulenceConverged = diagnostics::all(turbulenceLinearConverged &&
                                                       dTurbulence <= turbulence.tolerance() &&
                                                       rTurbulence <= turbulence.tolerance());
            }

            const double dU = diagnostics::relativeChange(U, U_previous);
            const auto mass = diagnostics::fluxBalance(phi);
            const auto courant = diagnostics::courantNumber(phi, time.dt());
            if (!diagnostics::all(std::isfinite(rU) && std::isfinite(dU)
                && std::isfinite(dP) && std::isfinite(couplingResidual)
                && std::isfinite(mass.relative))) return SolverResult::numericalFailure();
            const bool linearConverged = velocitySolve.converged() && pressureConverged
                && turbulenceLinearConverged;
            // A conservative flux does not excuse a failed linear solve.
            // Physical changes between time levels are not steady convergence.
            const bool stepAccepted = diagnostics::all(linearConverged && mass.relative <= continuityTolerance
                && couplingResidual <= couplingTolerance);
            // 单次 PISO 不要求物理速度变化趋零；湍流的松弛输运仍须在本时间层收敛。
            const bool outerSettled = diagnostics::all(rU <= momentumTolerance
                && dU <= velocityTolerance && dP <= pressureCorrectionTolerance && turbulenceConverged);
            converged = stepAccepted && (maxIterations == 1
                ? (segregatedTurbulence || turbulenceConverged) : outerSettled);

            problem.output.metric("U",velocitySolve.relative_residual);
            problem.output.metric("p",pressureLinearResidual);
            reporter.iteration(iter + 1, maxIterations, converged, {
                {"time", time.value()}, {"correctors", correctionsUsed},
                {"CoMax", courant.maximum}, {"CoMean", courant.mean},
                {"accepted", stepAccepted}, {"mass", mass.relative}, {"dU", dU}, {"rU", rU}, {"dP", dP},
                {"rCouplingFirst", firstCouplingResidual}, {"rCoupling", couplingResidual},
                {"linU", velocitySolve.relative_residual}, {"linP", pressureLinearResidual},
                {"dTurb", dTurbulence}, {"rTurb", rTurbulence},
                {"turbulenceSettled", turbulenceConverged},
                {"linear", linearConverged ? "ok" : "inexact"}, {"converged", converged}});
            if (!stepAccepted) return SolverResult::notConverged();
            if (converged) break;
        }
        if (!converged) return SolverResult::notConverged();
        problem.output.writeIfDue(time);
    }
    return SolverResult::completed();
}
const SolverRegistration piso(physics::piso::description(), runPiso);
}
