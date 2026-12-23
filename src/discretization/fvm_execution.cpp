#include "babelsim/math.h"
#include "internal/fvm_execution.h"
#include "operator_support.h"

#include <stdexcept>
#include <utility>

namespace babelsim::detail {

FvmExecution::FvmExecution(const Mesh& mesh, std::unique_ptr<ComputeBackend> backend)
    : m_mesh(mesh), m_backend(std::move(backend)),
      gradient_workspace(mesh, FieldLocation::Cell, "grad"),
      face_coefficient_workspace(mesh, FieldLocation::Face, "faceCoefficient"),
      face_flux_workspace(mesh, FieldLocation::Face, "faceFlux") {
    detail::requireFinalizedMesh(mesh);
    const auto layers = meshData(mesh).ghost_layers;
    if (layers != 0 && layers < 3)
        throw std::invalid_argument("FVM composite operators require ghostLayers >= 3");
    if (!m_backend)
        throw std::invalid_argument("FVM execution requires a compute backend");
}

} // namespace babelsim::detail

namespace babelsim::math {
using detail::FieldAccess;
using detail::fieldData;
using detail::operators::requireField;
namespace {

void requireDistinct(const void* input, const void* result) {
    if (input == result)
        throw std::invalid_argument("explicit operator input and result must not alias");
}

// Reconstruct only the normal derivative; preserve the tangential gradient.
// For a fixed value: phi_b - phi_P = grad_t(phi) . d_t + snGrad(phi) * d_n.
double boundaryNormalDerivative(BoundaryType type, double prescribed, double owner_value,
                                const Vec3& cell_gradient, const Vec3& displacement,
                                const Vec3& normal) {
    if (type == BoundaryType::FixedValue) {
        return (prescribed - owner_value -
                dot(cell_gradient, displacement - dot(displacement, normal) * normal)) /
               dot(displacement, normal);
    }
    if (type == BoundaryType::FixedGradient)
        return prescribed;
    return 0.0;
}

void addFaceIncrement(const ScalarField& increment, ScalarField& target, double factor,
                      FaceRegion region) {
    auto& state = detail::execution();
    const Mesh& mesh = state.mesh();
    requireField(increment, mesh, FieldLocation::Face, "flux increment");
    requireField(target, mesh, FieldLocation::Face, "flux increment target");
    if (region != FaceRegion::All && region != FaceRegion::Interior)
        throw std::invalid_argument("invalid face region");
    const auto* values = fieldData(increment);
    auto* result = fieldData(target);
    for (Index face : detail::meshData(mesh).owned_faces) {
        if (region == FaceRegion::Interior && mesh.boundaryFace(face))
            continue;
        result[face] += factor * values[face];
    }
    state.backend().synchronizeUpdated(target);
}

} // namespace

void add(const ScalarField& increment, ScalarField& target, FaceRegion region) {
    detail::execution().backend().synchronize(increment);
    addFaceIncrement(increment, target, 1.0, region);
}

void subtract(const ScalarField& increment, ScalarField& target, FaceRegion region) {
    detail::execution().backend().synchronize(increment);
    addFaceIncrement(increment, target, -1.0, region);
}

void evaluate(ScalarGradient operation, VectorField& result) {
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "gradient input");
    requireField(result, state.mesh(), FieldLocation::Cell, "gradient result");
    state.backend().synchronize(operation.field);
    detail::operators::gradientForExchange(operation.field, result,
                                           operation.options.gradient.value());
    state.backend().synchronizeUpdated(result);
    if (result.calculatedBoundary()) {
        for (Index patch = 0; patch < state.mesh().patchCount(); ++patch)
            for (Index face : state.mesh().patchFaces(patch)) {
                const Index owner = state.mesh().owner(face);
                const Vec3 normal = state.mesh().faceNormal(face);
                const Vec3 displacement =
                    state.mesh().faceCentre(face) - state.mesh().cellCentre(owner);
                Vec3 boundary_gradient = fieldData(static_cast<const VectorField&>(result))[owner];
                const auto boundary = FieldAccess::condition(operation.field, face);
                const double normal_derivative = boundaryNormalDerivative(
                    boundary.type, boundary.value, fieldData(operation.field)[owner],
                    boundary_gradient, displacement, normal);
                boundary_gradient += (normal_derivative - dot(boundary_gradient, normal)) * normal;
                FieldAccess::setTrace(result, face, boundary_gradient);
            }
    }
}

void evaluate(VectorGradient operation, TensorField& result) {
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "gradient input");
    requireField(result, state.mesh(), FieldLocation::Cell, "gradient result");
    state.backend().synchronize(operation.field);
    detail::operators::gradientForExchange(operation.field, result,
                                           operation.options.gradient.value());
    state.backend().synchronizeUpdated(result);
    if (result.calculatedBoundary()) {
        for (Index patch = 0; patch < state.mesh().patchCount(); ++patch)
            for (Index face : state.mesh().patchFaces(patch)) {
                const Index owner = state.mesh().owner(face);
                const Vec3 normal = state.mesh().faceNormal(face);
                const Vec3 displacement =
                    state.mesh().faceCentre(face) - state.mesh().cellCentre(owner);
                Tensor3 boundary_gradient =
                    fieldData(static_cast<const TensorField&>(result))[owner];
                const auto boundary = FieldAccess::condition(operation.field, face);
                if (boundary.type == BoundaryType::Symmetry)
                    boundary_gradient = symmetricBoundaryValue(boundary_gradient, normal);
                else
                    for (int component = 0; component < 3; ++component) {
                        const double normal_derivative = boundaryNormalDerivative(
                            boundary.type, boundary.value[component],
                            fieldData(operation.field)[owner][component],
                            boundary_gradient[component], displacement, normal);
                        boundary_gradient[component] +=
                            (normal_derivative - dot(boundary_gradient[component], normal)) *
                            normal;
                    }
                FieldAccess::setTrace(result, face, boundary_gradient);
            }
    }
}

void evaluate(FaceFlux operation, ScalarField& result) {
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(result, state.mesh(), FieldLocation::Face, "flux result");
    state.backend().synchronize(operation.velocity);
    babelsim::flux(operation.velocity, result, operation.options.interpolation.value(),
                   operation.options.gradient.value());
    state.backend().synchronizeUpdated(result);
    if (operation.velocity.location() == FieldLocation::Cell)
        detail::FieldAccess::cacheBoundaryFlux(operation.velocity, result);
}

void evaluate(FaceDivergence operation, ScalarField& result) {
    auto& state = detail::execution();
    requireField(operation.flux, state.mesh(), FieldLocation::Face, "divergence input");
    requireField(result, state.mesh(), FieldLocation::Cell, "divergence result");
    state.backend().synchronize(operation.flux);
    babelsim::divergence(operation.flux, result);
    state.backend().synchronizeUpdated(result);
    FieldAccess::extrapolateTrace(result);
}

void evaluate(VectorDivergence operation, ScalarField& result) {
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "divergence input");
    requireField(result, state.mesh(), FieldLocation::Cell, "divergence result");
    state.backend().synchronize(operation.field);
    babelsim::divergence(operation.field, result, operation.options.interpolation.value(),
                         operation.options.gradient.value());
    state.backend().synchronizeUpdated(result);
    FieldAccess::extrapolateTrace(result);
}

void evaluate(TensorDivergence operation, VectorField& result) {
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "tensor divergence input");
    requireField(result, state.mesh(), FieldLocation::Cell, "tensor divergence result");
    state.backend().synchronize(operation.field);
    babelsim::divergence(operation.field, result, operation.options.interpolation.value(),
                         operation.options.gradient.value());
    state.backend().synchronizeUpdated(result);
    FieldAccess::extrapolateTrace(result);
}

void evaluate(ScalarConvection operation, ScalarField& result) {
    requireDistinct(&operation.field, &result);
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(operation.flux, state.mesh(), FieldLocation::Face, "convection flux");
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "convection field");
    requireField(result, state.mesh(), FieldLocation::Cell, "convection result");
    state.backend().synchronize(operation.flux);
    detail::FieldAccess::cacheBoundaryFlux(operation.field, operation.flux);
    state.backend().synchronize(operation.field);
    babelsim::convection(
        operation.flux, operation.field, result, operation.options.convection.value(),
        operation.options.interpolation.value(), operation.options.gradient.value());
    state.backend().synchronizeUpdated(result);
    FieldAccess::extrapolateTrace(result);
}

void evaluate(VectorConvection operation, VectorField& result) {
    requireDistinct(&operation.field, &result);
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(operation.flux, state.mesh(), FieldLocation::Face, "convection flux");
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "convection field");
    requireField(result, state.mesh(), FieldLocation::Cell, "convection result");
    state.backend().synchronize(operation.flux);
    detail::FieldAccess::cacheBoundaryFlux(operation.field, operation.flux);
    state.backend().synchronize(operation.field);
    babelsim::convection(
        operation.flux, operation.field, result, operation.options.convection.value(),
        operation.options.interpolation.value(), operation.options.gradient.value());
    state.backend().synchronizeUpdated(result);
    FieldAccess::extrapolateTrace(result);
}

void evaluate(ScalarInterpolation operation, ScalarField& result) {
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "interpolation input");
    requireField(result, state.mesh(), FieldLocation::Face, "interpolation result");
    state.backend().synchronize(operation.field);
    babelsim::interpolate(operation.field, result, operation.options.interpolation.value(),
                          operation.options.gradient.value());
    state.backend().synchronizeUpdated(result);
}

void evaluate(VectorInterpolation operation, VectorField& result) {
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "interpolation input");
    requireField(result, state.mesh(), FieldLocation::Face, "interpolation result");
    state.backend().synchronize(operation.field);
    babelsim::interpolate(operation.field, result, operation.options.interpolation.value(),
                          operation.options.gradient.value());
    state.backend().synchronizeUpdated(result);
}

void evaluate(ScalarReconstruction operation, ScalarField& result) {
    auto& state = detail::execution();
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "reconstruction input");
    requireField(operation.gradient, state.mesh(), FieldLocation::Cell, "reconstruction gradient");
    requireField(result, state.mesh(), FieldLocation::Face, "reconstruction result");
    state.backend().synchronize(operation.field);
    state.backend().synchronize(operation.gradient);
    babelsim::reconstruct(operation.field, operation.gradient, result);
    state.backend().synchronizeUpdated(result);
}

void evaluate(VectorReconstruction operation, VectorField& result) {
    auto& state = detail::execution();
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "reconstruction input");
    requireField(operation.gradient, state.mesh(), FieldLocation::Cell, "reconstruction gradient");
    requireField(result, state.mesh(), FieldLocation::Face, "reconstruction result");
    state.backend().synchronize(operation.field);
    state.backend().synchronize(operation.gradient);
    babelsim::reconstruct(operation.field, operation.gradient, result);
    state.backend().synchronizeUpdated(result);
}

void evaluate(ScalarLaplacian operation, ScalarField& result) {
    requireDistinct(&operation.field, &result);
    requireDistinct(operation.coefficient_field, &result);
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "laplacian input");
    requireField(result, state.mesh(), FieldLocation::Cell, "laplacian result");
    state.backend().synchronize(operation.field);
    if (operation.coefficient_field == nullptr) {
        babelsim::laplacian(operation.coefficient, operation.field, result,
                            operation.options.gradient.value(),
                            operation.options.diffusion.value());
    } else {
        const ScalarField& coefficient = *operation.coefficient_field;
        if (&coefficient.mesh() != &state.mesh() ||
            (coefficient.location() != FieldLocation::Cell &&
             coefficient.location() != FieldLocation::Face)) {
            throw std::invalid_argument("laplacian diffusivity must be a cell or face field");
        }
        state.backend().synchronize(coefficient);
        if (coefficient.location() == FieldLocation::Cell) {
            babelsim::interpolate(
                coefficient, state.face_coefficient_workspace,
                operation.options.coefficientInterpolation.value_or(
                    operation.options.interpolation.value()),
                operation.options.coefficientGradient.value_or(operation.options.gradient.value()));
            state.backend().synchronizeUpdated(state.face_coefficient_workspace);
            babelsim::laplacian(state.face_coefficient_workspace, operation.field, result,
                                operation.options.gradient.value(),
                                operation.options.diffusion.value());
        } else {
            babelsim::laplacian(coefficient, operation.field, result,
                                operation.options.gradient.value(),
                                operation.options.diffusion.value());
        }
    }
    state.backend().synchronizeUpdated(result);
    FieldAccess::extrapolateTrace(result);
}

void subtract(const ScalarField& coefficient, ScalarGradient operation, VectorField& target) {
    auto& state = detail::execution();
    requireField(coefficient, state.mesh(), FieldLocation::Cell, "gradient multiplier");
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "gradient input");
    requireField(target, state.mesh(), FieldLocation::Cell, "gradient correction target");
    state.backend().synchronize(coefficient);
    state.gradient_workspace.useCalculatedBoundary();
    evaluate(operation, state.gradient_workspace);
    target.addProduct(-1.0, coefficient, state.gradient_workspace);
    state.backend().synchronize(target);
}

void evaluate(ScalarDiffusionFlux operation, ScalarField& target) {
    requireDistinct(&operation.coefficient, &target);
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "diffusion-flux field");
    requireField(target, state.mesh(), FieldLocation::Face, "diffusion-flux target");
    if (&operation.coefficient.mesh() != &state.mesh() ||
        (operation.coefficient.location() != FieldLocation::Cell &&
         operation.coefficient.location() != FieldLocation::Face)) {
        throw std::invalid_argument(
            "diffusion-flux coefficient must be a cell or face field on the run mesh");
    }
    if (operation.gradient != nullptr)
        requireField(*operation.gradient, state.mesh(), FieldLocation::Cell,
                     "diffusion-flux gradient");
    state.backend().synchronize(operation.field);
    state.backend().synchronize(operation.coefficient);
    const VectorField* reconstructed_gradient = operation.gradient;
    if (operation.options.diffusion == DiffusionMethod::Orthogonal) {
        // The local kernel ignores the gradient for a two-point flux.
        reconstructed_gradient = &state.gradient_workspace;
    } else if (reconstructed_gradient == nullptr) {
        detail::operators::gradientForExchange(operation.field, state.gradient_workspace,
                                               operation.options.gradient.value());
        state.backend().synchronizeUpdated(state.gradient_workspace);
        reconstructed_gradient = &state.gradient_workspace;
    } else {
        state.backend().synchronize(*reconstructed_gradient);
    }

    const ScalarField* face_coefficient = &operation.coefficient;
    if (operation.coefficient.location() == FieldLocation::Cell) {
        babelsim::interpolate(
            operation.coefficient, state.face_coefficient_workspace,
            operation.options.coefficientInterpolation.value_or(
                operation.options.interpolation.value()),
            operation.options.coefficientGradient.value_or(operation.options.gradient.value()));
        state.backend().synchronizeUpdated(state.face_coefficient_workspace);
        face_coefficient = &state.face_coefficient_workspace;
    }
    babelsim::diffusionFlux(*face_coefficient, operation.field, *reconstructed_gradient, target,
                            operation.options.diffusion.value());
    state.backend().synchronizeUpdated(target);
}

void add(FaceFlux operation, ScalarField& target, FaceRegion region) {
    auto& state = detail::execution();
    requireField(target, state.mesh(), FieldLocation::Face, "flux increment target");
    evaluate(operation, state.face_flux_workspace);
    addFaceIncrement(state.face_flux_workspace, target, 1.0, region);
}

void subtract(ScalarDiffusionFlux operation, ScalarField& target, FaceRegion region) {
    auto& state = detail::execution();
    requireField(target, state.mesh(), FieldLocation::Face, "flux increment target");
    requireDistinct(&operation.coefficient, &target);
    evaluate(operation, state.face_flux_workspace);
    addFaceIncrement(state.face_flux_workspace, target, -1.0, region);
}

void evaluate(NormalGradient operation, ScalarField& result) {
    auto& state = detail::execution();
    operation.options = operation.options.resolved();
    requireField(operation.field, state.mesh(), FieldLocation::Cell, "normal-gradient input");
    requireField(result, state.mesh(), FieldLocation::Face, "normal-gradient result");
    state.backend().synchronize(operation.field);
    const VectorField* scalar_gradient = operation.gradient;
    if (scalar_gradient) {
        requireField(*scalar_gradient, state.mesh(), FieldLocation::Cell,
                     "normal-gradient supplied gradient");
        if (operation.options.diffusion != DiffusionMethod::Orthogonal)
            state.backend().synchronize(*scalar_gradient);
    } else if (operation.options.diffusion != DiffusionMethod::Orthogonal) {
        detail::operators::gradientForExchange(operation.field, state.gradient_workspace,
                                               operation.options.gradient.value());
        state.backend().synchronizeUpdated(state.gradient_workspace);
        scalar_gradient = &state.gradient_workspace;
    }
    for (Index face : detail::meshData(state.mesh()).owned_faces) {
        detail::fieldData(result)[face] =
            detail::operators::scalarNormalFlux(operation.field, scalar_gradient, face,
                                                operation.options.diffusion.value()) /
            state.mesh().faceArea(face);
    }
    state.backend().synchronizeUpdated(result);
}

} // namespace babelsim::math
