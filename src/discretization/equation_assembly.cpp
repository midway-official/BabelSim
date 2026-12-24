#include "discretization/operators.h"
#include "internal/mesh_access.h"
#include "internal/field_access.h"
#include "operator_support.h"

#include "babelsim/time_discretization.h"

#include <cmath>
#include <type_traits>
#include <optional>
#include <stdexcept>

namespace babelsim {
using namespace detail::operators;
namespace {

template <typename T>
void requireEquation(const DiscreteEquation<T>& equation, const Mesh& mesh) {
    if (equation.mesh != &mesh) {
        throw std::invalid_argument("equation and field use different meshes");
    }
    equation.validateStorage();
}

template <typename T>
void addConvectionImpl(DiscreteEquation<T>& equation, const ScalarField& face_flux,
                       const Field<T>& transported, ConvectionMethod method,
                       InterpolationMethod interpolation_method, GradientMethod gradient_method,
                       double flux_scale) {
    const Mesh& mesh = transported.mesh();
    requireEquation(equation, mesh);
    requireField(face_flux, mesh, FieldLocation::Face, "face flux");
    requireField(transported, mesh, FieldLocation::Cell, "transported");
    detail::FieldAccess::cacheBoundaryFlux(transported, face_flux);

    if (interpolation_method != InterpolationMethod::Linear &&
        interpolation_method != InterpolationMethod::Corrected) {
        throw std::invalid_argument("unsupported convection interpolation method");
    }
    if (!std::isfinite(flux_scale)) {
        throw std::invalid_argument("convection flux scale must be finite");
    }
    using GradientField = typename GradientFieldType<T>::Type;
    std::optional<GradientField> transported_gradient;
    if (method == ConvectionMethod::LinearUpwind ||
        (method == ConvectionMethod::Central &&
         interpolation_method == InterpolationMethod::Corrected)) {
        transported_gradient.emplace(mesh, FieldLocation::Cell, "grad(" + transported.name() + ')');
        gradient(transported, *transported_gradient, gradient_method);
    }

    for (Index face : detail::meshData(mesh).owned_faces) {
        const auto f = static_cast<std::size_t>(face);
        const Index owner = detail::meshData(mesh).face_owner[f];
        const Index neighbour = detail::meshData(mesh).face_neighbour[f];
        const double integrated_flux = flux_scale * detail::fieldData(face_flux)[face];
        if (neighbour != invalid_index) {
            if (method == ConvectionMethod::Upwind || method == ConvectionMethod::LinearUpwind) {
                equation.diagonal[static_cast<std::size_t>(owner)] +=
                    std::max(integrated_flux, 0.0);
                equation.upper[f] += std::min(integrated_flux, 0.0);
                equation.diagonal[static_cast<std::size_t>(neighbour)] +=
                    std::max(-integrated_flux, 0.0);
                equation.lower[f] += std::min(-integrated_flux, 0.0);
                if (method == ConvectionMethod::LinearUpwind) {
                    const Index upwind = integrated_flux >= 0.0 ? owner : neighbour;
                    const T correction =
                        linearUpwindCorrection(transported, *transported_gradient, upwind, face);
                    equation.source[static_cast<std::size_t>(owner)] -=
                        integrated_flux * correction;
                    equation.source[static_cast<std::size_t>(neighbour)] +=
                        integrated_flux * correction;
                }
            } else if (method == ConvectionMethod::Central) {
                const double weight = ownerWeight(mesh, face);
                equation.diagonal[static_cast<std::size_t>(owner)] += integrated_flux * weight;
                equation.upper[f] += integrated_flux * (1.0 - weight);
                equation.lower[f] -= integrated_flux * weight;
                equation.diagonal[static_cast<std::size_t>(neighbour)] -=
                    integrated_flux * (1.0 - weight);
                if (transported_gradient) {
                    const T correction =
                        correctedInternalFaceValue(transported, *transported_gradient, face) -
                        internalFaceValue(transported, face);
                    equation.source[static_cast<std::size_t>(owner)] -=
                        integrated_flux * correction;
                    equation.source[static_cast<std::size_t>(neighbour)] +=
                        integrated_flux * correction;
                }
            } else {
                throw std::invalid_argument("unsupported convection method");
            }
            continue;
        }

        const auto& condition = detail::FieldAccess::condition(transported, face, integrated_flux);
        if (method == ConvectionMethod::Upwind || method == ConvectionMethod::LinearUpwind) {
            if (integrated_flux >= 0.0) {
                equation.diagonal[static_cast<std::size_t>(owner)] += integrated_flux;
                if (method == ConvectionMethod::LinearUpwind) {
                    equation.source[static_cast<std::size_t>(owner)] -=
                        integrated_flux *
                        linearUpwindCorrection(transported, *transported_gradient, owner, face);
                }
            } else {
                equation.source[static_cast<std::size_t>(owner)] -=
                    integrated_flux * boundaryFaceValue(transported, face, integrated_flux);
            }
            continue;
        }
        if (method != ConvectionMethod::Central) {
            throw std::invalid_argument("unsupported convection method");
        }
        switch (condition.type) {
        case BoundaryType::FixedValue:
            equation.source[static_cast<std::size_t>(owner)] -= integrated_flux * condition.value;
            break;
        case BoundaryType::FixedGradient: {
            const double distance = boundaryNormalDistance(mesh, face);
            equation.diagonal[static_cast<std::size_t>(owner)] += integrated_flux;
            equation.source[static_cast<std::size_t>(owner)] -=
                integrated_flux * distance * condition.value;
            break;
        }
        case BoundaryType::ZeroGradient:
        case BoundaryType::Symmetry:
            equation.diagonal[static_cast<std::size_t>(owner)] += integrated_flux;
            break;
        case BoundaryType::InletOutlet:
            if (integrated_flux >= 0.0) {
                equation.diagonal[static_cast<std::size_t>(owner)] += integrated_flux;
            } else {
                equation.source[static_cast<std::size_t>(owner)] -=
                    integrated_flux * condition.value;
            }
            break;
        }
        if (transported_gradient) {
            const T correction = reconstructedBoundaryValue(transported, *transported_gradient,
                                                            face, integrated_flux) -
                                 boundaryFaceValue(transported, face, integrated_flux);
            equation.source[static_cast<std::size_t>(owner)] -= integrated_flux * correction;
        }
    }
}

} // namespace

void addConvection(ScalarDiscreteEquation& equation, const ScalarField& face_flux,
                   const ScalarField& transported, ConvectionMethod method,
                   InterpolationMethod interpolation_method, GradientMethod gradient_method,
                   double flux_scale) {
    addConvectionImpl(equation, face_flux, transported, method, interpolation_method,
                      gradient_method, flux_scale);
}

void addConvection(VectorDiscreteEquation& equation, const ScalarField& face_flux,
                   const VectorField& transported, ConvectionMethod method,
                   InterpolationMethod interpolation_method, GradientMethod gradient_method,
                   double flux_scale) {
    addConvectionImpl(equation, face_flux, transported, method, interpolation_method,
                      gradient_method, flux_scale);
}

namespace {

struct FaceDiffusivity {
    double constant = 0.0;
    const ScalarField* field = nullptr;

    double operator[](Index face) const {
        return field == nullptr ? constant : detail::fieldData((*field))[face];
    }
};

void addScalarDiffusion(ScalarDiscreteEquation& equation, FaceDiffusivity diffusivity,
                        const ScalarField& scalar, GradientMethod gradient_method,
                        DiffusionMethod diffusion_method,
                        const VectorField* reconstructed_gradient = nullptr,
                        bool assemble_matrix = true, double* frozen_flux = nullptr) {
    const Mesh& mesh = scalar.mesh();
    requireEquation(equation, mesh);
    requireField(scalar, mesh, FieldLocation::Cell, "scalar");

    std::optional<VectorField> gradient_workspace;
    const VectorField* cell_gradient = reconstructed_gradient;
    if (cell_gradient)
        requireField(*cell_gradient, mesh, FieldLocation::Cell, "diffusion gradient");
    if (correctedDiffusion(diffusion_method)) {
        if (!cell_gradient) {
            gradient_workspace.emplace(mesh, FieldLocation::Cell, "grad(" + scalar.name() + ')');
            gradient(scalar, *gradient_workspace, gradient_method);
            cell_gradient = &*gradient_workspace;
        }
    } else if (diffusion_method != DiffusionMethod::Orthogonal) {
        throw std::invalid_argument("unsupported diffusion method");
    }

    for (Index face : detail::meshData(mesh).owned_faces) {
        const auto f = static_cast<std::size_t>(face);
        const Index owner = detail::meshData(mesh).face_owner[f];
        const Index neighbour = detail::meshData(mesh).face_neighbour[f];
        const double gamma = diffusivity[face];
        if (frozen_flux)
            frozen_flux[f] = 0.0;
        if (gamma < 0.0 || !std::isfinite(gamma)) {
            throw std::invalid_argument("face diffusivity must be non-negative and finite");
        }
        if (gamma == 0.0) {
            continue;
        }
        const double coefficient = gamma * detail::meshData(mesh).face_orthogonal_coefficients[f];
        if (neighbour != invalid_index) {
            if (assemble_matrix) {
                equation.diagonal[static_cast<std::size_t>(owner)] += coefficient;
                equation.diagonal[static_cast<std::size_t>(neighbour)] += coefficient;
                equation.upper[f] -= coefficient;
                equation.lower[f] -= coefficient;
            }
            if (correctedDiffusion(diffusion_method)) {
                const double orthogonal =
                    detail::meshData(mesh).face_orthogonal_coefficients[f] *
                    (detail::fieldData(scalar)[neighbour] - detail::fieldData(scalar)[owner]);
                const double total = scalarNormalFlux(scalar, cell_gradient, face, diffusion_method);
                const double correction = gamma * (total - orthogonal);
                if (frozen_flux)
                    frozen_flux[f] = gamma * total - gamma * orthogonal;
                equation.source[static_cast<std::size_t>(owner)] += correction;
                equation.source[static_cast<std::size_t>(neighbour)] -= correction;
            }
            continue;
        }

        const auto& condition = detail::FieldAccess::condition(scalar, face);
        if (condition.type == BoundaryType::FixedValue) {
            if (assemble_matrix)
                equation.diagonal[static_cast<std::size_t>(owner)] += coefficient;
            equation.source[static_cast<std::size_t>(owner)] += coefficient * condition.value;
            if (correctedDiffusion(diffusion_method)) {
                const double orthogonal = detail::meshData(mesh).face_orthogonal_coefficients[f] *
                                          (condition.value - detail::fieldData(scalar)[owner]);
                const double total = scalarNormalFlux(scalar, cell_gradient, face, diffusion_method);
                equation.source[owner] += gamma * (total - orthogonal);
                if (frozen_flux)
                    frozen_flux[f] = gamma * total - gamma * orthogonal;
            }
        } else if (condition.type == BoundaryType::FixedGradient) {
            equation.source[static_cast<std::size_t>(owner)] +=
                gamma * condition.value * detail::meshData(mesh).face_areas[f];
        }
    }
}

void addVectorDiffusion(VectorDiscreteEquation& equation, FaceDiffusivity diffusivity,
                        const VectorField& vector, GradientMethod gradient_method,
                        DiffusionMethod diffusion_method) {
    const Mesh& mesh = vector.mesh();
    requireEquation(equation, mesh);
    requireField(vector, mesh, FieldLocation::Cell, "vector");
    std::optional<TensorField> cell_gradient;
    if (correctedDiffusion(diffusion_method)) {
        cell_gradient.emplace(mesh, FieldLocation::Cell, "grad(" + vector.name() + ')');
        gradient(vector, *cell_gradient, gradient_method);
    } else if (diffusion_method != DiffusionMethod::Orthogonal) {
        throw std::invalid_argument("unsupported vector diffusion method");
    }

    for (Index face : detail::meshData(mesh).owned_faces) {
        const auto f = static_cast<std::size_t>(face);
        const Index owner = detail::meshData(mesh).face_owner[f];
        const Index neighbour = detail::meshData(mesh).face_neighbour[f];
        const double gamma = diffusivity[face];
        if (gamma < 0.0 || !std::isfinite(gamma)) {
            throw std::invalid_argument("face diffusivity must be non-negative and finite");
        }
        if (gamma == 0.0) {
            continue;
        }
        const double coefficient = gamma * detail::meshData(mesh).face_orthogonal_coefficients[f];
        if (neighbour != invalid_index) {
            equation.diagonal[static_cast<std::size_t>(owner)] += coefficient;
            equation.diagonal[static_cast<std::size_t>(neighbour)] += coefficient;
            equation.upper[f] -= coefficient;
            equation.lower[f] -= coefficient;
            if (correctedDiffusion(diffusion_method)) {
                const Vec3 orthogonal =
                    detail::meshData(mesh).face_orthogonal_coefficients[f] *
                    (detail::fieldData(vector)[neighbour] - detail::fieldData(vector)[owner]);
                const Vec3 correction = gamma *
                    (vectorNormalFlux(vector, *cell_gradient, face, diffusion_method) - orthogonal);
                equation.source[static_cast<std::size_t>(owner)] += correction;
                equation.source[static_cast<std::size_t>(neighbour)] -= correction;
            }
            continue;
        }

        const auto& condition = detail::FieldAccess::condition(vector, face);
        if (condition.type == BoundaryType::FixedValue ||
            condition.type == BoundaryType::Symmetry) {
            const Vec3 boundary_value = boundaryFaceValue(vector, face, -1.0);
            equation.diagonal[static_cast<std::size_t>(owner)] += coefficient;
            equation.source[static_cast<std::size_t>(owner)] += coefficient * boundary_value;
            if (correctedDiffusion(diffusion_method)) {
                const Vec3 orthogonal = detail::meshData(mesh).face_orthogonal_coefficients[f] *
                                        (boundary_value - detail::fieldData(vector)[owner]);
                const Vec3 correction = gamma *
                    (vectorNormalFlux(vector, *cell_gradient, face, diffusion_method) - orthogonal);
                equation.source[static_cast<std::size_t>(owner)] += correction;
            }
        } else if (condition.type == BoundaryType::FixedGradient) {
            equation.source[static_cast<std::size_t>(owner)] +=
                gamma * detail::meshData(mesh).face_areas[f] * condition.value;
        }
    }
}

} // 匿名命名空间

void refreshDiffusionRhs(ScalarDiscreteEquation& equation, const ScalarField& diffusivity,
                         const ScalarField& scalar, const VectorField* gradient,
                         DiffusionMethod method, ScalarField& frozen_flux) {
    requireField(diffusivity, scalar.mesh(), FieldLocation::Face, "face diffusivity");
    requireField(frozen_flux, scalar.mesh(), FieldLocation::Face, "frozen flux");
    std::fill(equation.source.begin(), equation.source.end(), 0.0);
    // Overwrite the previous iterate's correction on all active faces,
    // retaining the rounding of the two original fluxes.
    addScalarDiffusion(equation, {0.0, &diffusivity}, scalar, GradientMethod::GreenGauss, method,
                       gradient, false, detail::fieldData(frozen_flux));
}

void addDiffusion(ScalarDiscreteEquation& equation, double diffusivity, const ScalarField& scalar,
                  GradientMethod gradient_method, DiffusionMethod diffusion_method) {
    if (diffusivity < 0.0 || !std::isfinite(diffusivity)) {
        throw std::invalid_argument("diffusivity must be non-negative and finite");
    }
    if (diffusivity != 0.0) {
        addScalarDiffusion(equation, {diffusivity, nullptr}, scalar, gradient_method,
                           diffusion_method);
    }
}

void addDiffusion(ScalarDiscreteEquation& equation, const ScalarField& face_diffusivity,
                  const ScalarField& scalar, GradientMethod gradient_method,
                  DiffusionMethod diffusion_method) {
    requireField(face_diffusivity, scalar.mesh(), FieldLocation::Face, "face diffusivity");
    addScalarDiffusion(equation, {0.0, &face_diffusivity}, scalar, gradient_method,
                       diffusion_method);
}

void addDiffusion(VectorDiscreteEquation& equation, double diffusivity, const VectorField& vector,
                  GradientMethod gradient_method, DiffusionMethod diffusion_method) {
    if (diffusivity < 0.0 || !std::isfinite(diffusivity)) {
        throw std::invalid_argument("diffusivity must be non-negative and finite");
    }
    if (diffusivity != 0.0) {
        addVectorDiffusion(equation, {diffusivity, nullptr}, vector, gradient_method,
                           diffusion_method);
    }
}

void addDiffusion(ScalarDiscreteEquation& equation, double diffusivity, const ScalarField& scalar,
                  const VectorField& reconstructed_gradient, DiffusionMethod method) {
    if (diffusivity < 0.0 || !std::isfinite(diffusivity))
        throw std::invalid_argument("diffusivity must be non-negative and finite");
    addScalarDiffusion(equation, {diffusivity, nullptr}, scalar, GradientMethod::GreenGauss, method,
                       &reconstructed_gradient);
}

void addDiffusion(ScalarDiscreteEquation& equation, const ScalarField& face_diffusivity,
                  const ScalarField& scalar, const VectorField& reconstructed_gradient,
                  DiffusionMethod method) {
    requireField(face_diffusivity, scalar.mesh(), FieldLocation::Face, "face diffusivity");
    addScalarDiffusion(equation, {0.0, &face_diffusivity}, scalar, GradientMethod::GreenGauss,
                       method, &reconstructed_gradient);
}

void addDiffusion(VectorDiscreteEquation& equation, const ScalarField& face_diffusivity,
                  const VectorField& vector, GradientMethod gradient_method,
                  DiffusionMethod diffusion_method) {
    requireField(face_diffusivity, vector.mesh(), FieldLocation::Face, "face diffusivity");
    addVectorDiffusion(equation, {0.0, &face_diffusivity}, vector, gradient_method,
                       diffusion_method);
}

template <class T, class Capacity>
void assembleTime(DiscreteEquation<T>& equation, const Field<T>& previous, const Capacity& capacity,
                  time::Weights weights, const Field<T>* older) {
    const auto& mesh = previous.mesh();
    requireEquation(equation, mesh);
    requireField(previous, mesh, FieldLocation::Cell, "previous");
    if constexpr (!std::is_same_v<Capacity, double>)
        requireField(capacity, mesh, FieldLocation::Cell, "time capacity");
    if (weights.method == TimeMethod::Steady)
        return;
    if (weights.method == TimeMethod::BDF2) {
        if (!older)
            throw std::invalid_argument("BDF2 requires two previous fields");
        requireField(*older, mesh, FieldLocation::Cell, "older");
    }
    const auto* old = detail::fieldData(previous);
    for (Index cell : detail::meshData(mesh).owned_cells) {
        double c;
        if constexpr (std::is_same_v<Capacity, double>)
            c = capacity;
        else
            c = detail::fieldData(capacity)[cell];
        if (!(c > 0) || !std::isfinite(c))
            throw std::invalid_argument("time capacity must be positive and finite");
        const double volume_capacity = c * mesh.cellVolume(cell);
        equation.diagonal[cell] += volume_capacity * weights.current;
        equation.source[cell] += volume_capacity * weights.previous * old[cell];
        if (weights.older != 0)
            equation.source[cell] +=
                volume_capacity * weights.older * detail::fieldData(*older)[cell];
    }
}

template void assembleTime(ScalarDiscreteEquation&, const ScalarField&, const double&,
                           time::Weights, const ScalarField*);
template void assembleTime(ScalarDiscreteEquation&, const ScalarField&, const ScalarField&,
                           time::Weights, const ScalarField*);
template void assembleTime(VectorDiscreteEquation&, const VectorField&, const double&,
                           time::Weights, const VectorField*);
template void assembleTime(VectorDiscreteEquation&, const VectorField&, const ScalarField&,
                           time::Weights, const VectorField*);

template <class T, class Capacity>
void addTimeDerivative(DiscreteEquation<T>& equation, const Field<T>& previous, double dt,
                       const Capacity& capacity, TimeMethod method, const Field<T>* older,
                       double previous_dt) {
    // Explicit BDF2 requires both levels. Omitted previous_dt denotes a uniform step.
    const auto weights = time::weights(method, dt, previous_dt == 0 ? dt : previous_dt, 2);
    assembleTime(equation, previous, capacity, weights, older);
}
template void addTimeDerivative(ScalarDiscreteEquation&, const ScalarField&, double, const double&,
                                TimeMethod, const ScalarField*, double);
template void addTimeDerivative(ScalarDiscreteEquation&, const ScalarField&, double,
                                const ScalarField&, TimeMethod, const ScalarField*, double);
template void addTimeDerivative(VectorDiscreteEquation&, const VectorField&, double, const double&,
                                TimeMethod, const VectorField*, double);
template void addTimeDerivative(VectorDiscreteEquation&, const VectorField&, double,
                                const ScalarField&, TimeMethod, const VectorField*, double);

} // namespace babelsim
