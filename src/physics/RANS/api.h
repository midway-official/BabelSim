#pragma once

#include "babelsim/case.h"
#include "babelsim/solver.h"
#include "babelsim/history.h"
#include "babelsim/model_description.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace babelsim::rans {

// Fluid data is described by the host solver's .bs keys and passed to each
// turbulence closure through this small model-facing value object.
struct FluidConfig {
    double density, dynamicViscosity;
    std::string turbulenceModel;

    static FluidConfig read(const ModuleParameters& values) {
        const auto& physics = values.physics;
        return {physics.number("density"), physics.number("dynamicViscosity"),
                physics.word("turbulenceModel")};
    }
};

inline void describeFluidProperties(ModuleDescription& module) {
    module.physicsNumber("density", "kg/m^3", "Constant fluid density.")
        .positive().example(1.0);
    module.physicsNumber("dynamicViscosity", "Pa*s", "Molecular dynamic viscosity.")
        .positive().example(0.01);
    module.physicsWord("turbulenceModel", "Optional RANS closure.")
        .defaultValue(std::string("none")).oneOf({"none", "SA", "kOmega", "kEpsilon"});
}

// Per-equation diagnostics retain names and units. Never combine absolute
// residuals of different transported quantities such as k and omega.
struct TransportEquationResult {
    std::string field;
    SolveResult linearSolve;
    double initialResidual; // normalized, before relaxation and solve
    double relativeChange; // after solving and bounding, vs previous outer iterate
};

struct TransportResult {
    std::vector<TransportEquationResult> equations;

    bool healthy() const {
        for (const auto& equation : equations)
            if (!equation.linearSolve.healthy() || !std::isfinite(equation.initialResidual)
                || !std::isfinite(equation.relativeChange)) return false;
        return true;
    }
    bool linearConverged() const {
        for (const auto& equation : equations)
            if (!equation.linearSolve.converged()) return false;
        return true;
    }
    double initialResidual() const {
        double result = 0.0;
        for (const auto& equation : equations) {
            if (!std::isfinite(equation.initialResidual))
                return std::numeric_limits<double>::infinity();
            result = std::max(result, equation.initialResidual);
        }
        return result;
    }
    double relativeChange() const {
        double result = 0.0;
        for (const auto& equation : equations) {
            if (!std::isfinite(equation.relativeChange))
                return std::numeric_limits<double>::infinity();
            result = std::max(result, equation.relativeChange);
        }
        return result;
    }
};

// Interface only: every concrete model owns its fields, closure and transport.
class Model {
public:
    virtual ~Model() = default;
    virtual void registerTimeState(time::HistoryGroup&) = 0;
    virtual void beginStep() {}
    virtual const char* modelName() const = 0;
    TransportResult solveTransport() {
        return solveTransport(transportKinematics());
    }
    TransportResult solveTransport(int maxCorrections);
    virtual double tolerance() const = 0;
    virtual double relaxationFactor() const = 0;

protected:
    virtual ScalarField transportKinematics() = 0;
    virtual TransportResult solveTransport(const ScalarField& kinematics) = 0;
};

Model* createModel(Case&, VectorField&, const ScalarField&, ScalarField&,
    const FluidConfig&, const OperatorOptions&);
void destroy(Model*) noexcept;
using Handle = std::unique_ptr<Model, void(*)(Model*)>;

// SIMPLE-facing coupling: configuration and field ownership, no numerical model.
class Turbulence {
public:
    Turbulence(Case& problem, VectorField& velocity, const ScalarField& phi,
        const FluidConfig& fluid, const OperatorOptions& momentumOptions);
    explicit operator bool() const { return bool(model_); }
    const ScalarField& effectiveViscosity() const { return *viscosity_; }
    // Explicit remainder of the eddy-viscosity deviatoric stress after the
    // implicit div(muEff*grad(U)) term. Do not add the full stress a second time.
    TensorField deviatoricStressRemainder(const VectorField& velocity) const;
    void registerTimeState(time::HistoryGroup& histories) {
        histories.trackForRollback(*viscosity_);
        if (model_) model_->registerTimeState(histories);
    }
    void beginStep() { if (model_) model_->beginStep(); }
    TransportResult solveTransport() {
        return model_ ? model_->solveTransport() : TransportResult{};
    }
    // U and phi stay fixed for one group of transport corrections.
    TransportResult solveTransport(int maxCorrections) {
        return model_ ? model_->solveTransport(maxCorrections) : TransportResult{};
    }
    double relaxation() const { return model_ ? model_->relaxationFactor() : 1.0; }
    double tolerance() const { return model_ ? model_->tolerance() : 0.0; }

private:
    ScalarField* viscosity_;
    OperatorOptions momentumOptions_;
    Handle model_;
};

inline Turbulence create(Case& problem, VectorField& velocity, const ScalarField& phi,
    const FluidConfig& fluid, const OperatorOptions& momentumOptions) {
    return Turbulence(problem, velocity, phi, fluid, momentumOptions);
}

} // namespace babelsim::rans
