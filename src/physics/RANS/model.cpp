#include "model.h"

#include <stdexcept>
#include <string>

namespace babelsim::rans {
Model* createModel(
    Case& problem,
    VectorField& velocity,
    const ScalarField& face_flux,
    ScalarField& effective_viscosity,
    const FluidConfig& fluid,
    const OperatorOptions& momentumOptions)
{
    const auto& model = fluid.turbulenceModel;
    if (model == "none") return nullptr;
    if (model == "SA") {
        return makeSpalartAllmaras(
            problem, velocity, face_flux, effective_viscosity,
            fluid.density, fluid.dynamicViscosity, momentumOptions);
    }
    if (model == "kOmega") {
        return makeKOmega(
            problem, velocity, face_flux, effective_viscosity,
            fluid.density, fluid.dynamicViscosity, momentumOptions);
    }
    if (model == "kEpsilon") {
        return makeKEpsilon(
            problem, velocity, face_flux, effective_viscosity,
            fluid.density, fluid.dynamicViscosity, momentumOptions);
    }
    throw std::invalid_argument(
        "unsupported turbulenceModel; expected none, SA, kOmega or kEpsilon");
}

Turbulence::Turbulence(Case& problem, VectorField& velocity, const ScalarField& phi,
    const FluidConfig& fluid, const OperatorOptions& momentumOptions)
    : viscosity_(nullptr), momentumOptions_(momentumOptions), model_(nullptr, destroy)
{
    if (&velocity.mesh() != &problem.mesh() || &phi.mesh() != &problem.mesh() ||
        velocity.location() != FieldLocation::Cell || phi.location() != FieldLocation::Face)
        throw std::invalid_argument("RANS requires Case cell velocity and initialized face flux");
    momentumOptions_.requireComplete("RANS momentum options");
    viscosity_ = &problem.create.scalarField("muEffective", fluid.dynamicViscosity);
    model_.reset(createModel(problem, velocity, phi, *viscosity_, fluid, momentumOptions));
}

void destroy(Model* model) noexcept { delete model; }

TransportResult Model::solveTransport(int maxCorrections) {
    const auto kinematics = transportKinematics();
    for (int correction = 1;; ++correction) {
        auto result = solveTransport(kinematics);
        if (correction >= maxCorrections ||
            !diagnostics::all(result.healthy() && result.linearConverged()) ||
            diagnostics::all(result.relativeChange() <= tolerance() &&
                             result.initialResidual() <= tolerance())) {
            return result;
        }
    }
}

TensorField Turbulence::deviatoricStressRemainder(const VectorField& velocity) const {
    const auto gradU = math::grad(velocity, momentumOptions_);
    // Evaluate muEff * (grad(U)^T - 2/3 div(U) I) in one pass, including traces.
    return fieldBinary(effectiveViscosity(), gradU, [](double viscosity, const Tensor3& g) {
        auto stress = transpose(g);
        const double isotropic = (2.0 / 3.0) * trace(g);
        for (int i = 0; i < 3; ++i) stress[i][i] -= isotropic;
        return viscosity * stress;
    });
}

}  // babelsim::rans 命名空间
