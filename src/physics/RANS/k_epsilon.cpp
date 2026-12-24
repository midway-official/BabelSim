#include "api.h"
#include "babelsim/equ.h"
#include "babelsim/application.h"

#include <algorithm>
#include <cmath>

namespace babelsim::rans {
namespace {
const ModelRegistration registration("kEpsilon", "Standard k-epsilon transport.");

// 2 dev(symm(grad U)):dev(symm(grad U)); kept local to this model.
double strainSquared(const Tensor3& gradient) {
    const double divergence = trace(gradient);
    double sum = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            const double strain = 0.5 * (gradient[i][j] + gradient[j][i])
                - (i == j ? divergence / 3.0 : 0.0);
            sum += strain * strain;
        }
    }
    return 2.0 * sum;
}

// standard k-epsilon; constant-density incompressible transport.
class KEpsilon final : public Model {
public:
    KEpsilon(Case& problem, VectorField& velocity, const ScalarField& flux,
             ScalarField& effectiveViscosity, double density, double viscosity,
             const OperatorOptions& hostMomentumOptions)
        : U(velocity), phi(flux), muEff(effectiveViscosity), rho(density), mu(viscosity),
          k(problem.load.scalarField("k")), epsilon(problem.load.scalarField("epsilon")),
          mut(problem.create.scalarField("mut", 0.0)),
          relaxation(problem.read.solution("turbulence").number("relaxation")),
          residualTolerance(problem.read.solution("convergence").number("turbulence")),
          kMin(problem.read.physics().number("kMin")),
          epsilonMin(problem.read.physics().number("epsilonMin")),
          Cmu(problem.read.physics().number("kEpsilonCmu")),
          C1(problem.read.physics().number("kEpsilonC1")),
          C2(problem.read.physics().number("kEpsilonC2")),
          sigmaK(problem.read.physics().number("kEpsilonSigmaK")),
          sigmaEpsilon(problem.read.physics().number("kEpsilonSigmaEpsilon")),
          momentumOptions(hostMomentumOptions),
          kEquation(problem.equation("kTransport", k, {"convection", "diffusion"})),
          epsilonEquation(problem.equation("epsilonTransport", epsilon, {"convection", "diffusion"})),
          kHistory(time::history(k)), epsilonHistory(time::history(epsilon))
    {
        mut.useCalculatedBoundary();
        muEff.useCalculatedBoundary();
        boundTransportFields();
        updateViscosity();
        problem.output.select(mut);
    }

    const char* modelName() const override { return "standard k-epsilon"; }
    double tolerance() const override { return residualTolerance; }
    double relaxationFactor() const override { return relaxation; }

    void registerTimeState(time::HistoryGroup& histories) override {
        histories.add(k, kHistory);
        histories.add(epsilon, epsilonHistory);
        histories.trackForRollback(mut);
    }

    ScalarField transportKinematics() override {
        U.setBoundaryFlux(phi);
        return math::map(math::grad(U, momentumOptions), strainSquared);
    }

    TransportResult solveTransport(const ScalarField& strain) override {
        const ScalarField previousK = k;
        const ScalarField previousEpsilon = epsilon;

        // Freeze closure coefficients at the current nonlinear iterate.
        updateViscosity();
        const auto production = mut * strain;
        const auto kDiffusivity = mu + mut / sigmaK;
        const auto epsilonDiffusivity = mu + mut / sigmaEpsilon;
        const auto epsilonOverK = epsilon / math::max(k, kMin);
        const auto kDestructionRate = rho * epsilonOverK;
        const auto epsilonDestructionRate = C2 * rho * epsilonOverK;
        const auto epsilonProduction = C1 * production * epsilonOverK;

        // k: production on RHS; destruction linearized as rate * k on LHS.
        kEquation.reset();
        equ::ddt(kEquation, rho, kHistory);
        kEquation.convection(phi, rho);
        kEquation.diffusion(kDiffusivity);
        equ::reaction(kEquation, kDestructionRate);
        equ::source(kEquation, production);
        const double kResidual = diagnostics::relativeResidual(kEquation, k);
        equ::relax(kEquation, previousK, relaxation);
        const auto kSolve = equ::solve(kEquation);
        if (!diagnostics::all(kSolve.healthy()))
            return {{{"k", kSolve, kResidual, 0.0}}};

        // epsilon: use the same frozen closure state as the k equation.
        epsilonEquation.reset();
        equ::ddt(epsilonEquation, rho, epsilonHistory);
        epsilonEquation.convection(phi, rho);
        epsilonEquation.diffusion(epsilonDiffusivity);
        equ::reaction(epsilonEquation, epsilonDestructionRate);
        equ::source(epsilonEquation, epsilonProduction);
        const double epsilonResidual = diagnostics::relativeResidual(epsilonEquation, epsilon);
        equ::relax(epsilonEquation, previousEpsilon, relaxation);
        const auto epsilonSolve = equ::solve(epsilonEquation);
        if (!diagnostics::all(epsilonSolve.healthy()))
            return {{{"k", kSolve, kResidual, 0.0}, {"epsilon", epsilonSolve, epsilonResidual, 0.0}}};

        // Bound unknowns, then publish the viscosity for the next momentum solve.
        boundTransportFields();
        updateViscosity();
        return {{
            {"k", kSolve, kResidual, diagnostics::relativeChange(k, previousK)},
            {"epsilon", epsilonSolve, epsilonResidual,
                diagnostics::relativeChange(epsilon, previousEpsilon)}
        }};
    }

private:
    void boundTransportFields() {
        k.setBoundaryFlux(phi);
        epsilon.setBoundaryFlux(phi);
        k = math::max(k, kMin);
        epsilon = math::max(epsilon, epsilonMin);
    }

    void updateViscosity() {
        mut = Cmu * rho * k * k / math::max(epsilon, epsilonMin);
        muEff = mu + mut;
    }

    VectorField& U;
    const ScalarField& phi;
    ScalarField& muEff;
    const double rho, mu;
    ScalarField& k;
    ScalarField& epsilon;
    ScalarField& mut;
    const double relaxation, residualTolerance, kMin, epsilonMin;
    const double Cmu, C1, C2, sigmaK, sigmaEpsilon;
    const OperatorOptions momentumOptions;
    equ::Equation<double> kEquation, epsilonEquation;
    time::History<double> kHistory, epsilonHistory;
};

} // namespace

Model* makeKEpsilon(Case& problem, VectorField& velocity, const ScalarField& flux,
                   ScalarField& effectiveViscosity, double density, double viscosity,
             const OperatorOptions& hostMomentumOptions) {
    return new KEpsilon(problem, velocity, flux, effectiveViscosity, density, viscosity, hostMomentumOptions);
}

} // namespace babelsim::rans
