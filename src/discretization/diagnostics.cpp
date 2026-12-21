#include "babelsim/solver.h"
#include "internal/fvm_execution.h"
#include "operator_support.h"

#include <algorithm>
#include <cmath>

namespace babelsim::diagnostics {
using detail::operators::requireField;
namespace {

double square(double value) {
    return value * value;
}
double square(const Vec3& value) {
    return squaredNorm(value);
}

// Combine numerator and denominator in one reduction for either field type.
template <class T, class Numerator>
double relativeNorm(const Field<T>& left, const Field<T>& right, Numerator numerator) {
    auto& state = detail::execution();
    requireField(left, state.mesh(), FieldLocation::Cell, "relative norm");
    requireField(right, state.mesh(), FieldLocation::Cell, "relative norm reference");
    const auto* a = detail::fieldData(left);
    const auto* b = detail::fieldData(right);
    double local[2]{};
    for (Index cell : detail::meshData(state.mesh()).owned_cells) {
        local[0] += square(numerator(a[cell], b[cell]));
        local[1] += square(b[cell]);
    }
    double global[2]{};
    state.backend().sum(local, global, 2);
    return std::sqrt(global[0]) / std::max(std::sqrt(global[1]), 1e-30);
}

} // namespace

double relativeChange(const VectorField& current, const VectorField& previous) {
    return relativeNorm(previous, current, [](Vec3 old, Vec3 now) { return now - old; });
}

double relativeChange(const ScalarField& current, const ScalarField& previous) {
    return relativeNorm(previous, current, [](double old, double now) { return now - old; });
}

double relativeMagnitude(const ScalarField& value, const ScalarField& reference) {
    return relativeNorm(value, reference, [](double v, double) { return v; });
}

FluxBalance fluxBalance(const ScalarField& face_flux) {
    auto& state = detail::execution();
    requireField(face_flux, state.mesh(), FieldLocation::Face, "face flux");
    FluxBalance result;
    double squared = 0.0;
    double scale = 0.0;
    for (Index cell : detail::meshData(state.mesh()).owned_cells) {
        double imbalance = 0.0;
        for (Index face : state.mesh().cellFaces(cell)) {
            const std::size_t index = static_cast<std::size_t>(face);
            const double outward = detail::meshData(state.mesh()).face_owner[index] == cell
                                       ? detail::fieldData(face_flux)[face]
                                       : -detail::fieldData(face_flux)[face];
            imbalance += outward;
            scale += std::abs(outward);
        }
        result.l1 += std::abs(imbalance);
        squared += imbalance * imbalance;
        result.maximum = std::max(result.maximum, std::abs(imbalance));
    }
    const double local[3] = {result.l1, squared, scale};
    double global[3]{};
    state.backend().sum(local, global, 3);
    const double local_maximum = result.maximum;
    state.backend().maximum(&local_maximum, &result.maximum, 1);
    result.l1 = global[0];
    result.l2 = std::sqrt(global[1]);
    result.relative = global[0] / std::max(global[2], 1e-30);
    return result;
}

CourantNumber courantNumber(const ScalarField& face_flux, double dt) {
    auto& state = detail::execution();
    requireField(face_flux, state.mesh(), FieldLocation::Face, "Courant flux");
    if (!(dt > 0.0) || !std::isfinite(dt))
        throw std::invalid_argument("Courant time step must be finite and positive");
    CourantNumber result;
    double weighted = 0.0, volume = 0.0;
    for (Index cell : detail::meshData(state.mesh()).owned_cells) {
        double sum = 0.0;
        for (Index face : state.mesh().cellFaces(cell))
            sum += std::abs(detail::fieldData(face_flux)[face]);
        const double v = state.mesh().cellVolume(cell);
        const double co = 0.5 * dt * sum / v;
        result.maximum = std::max(result.maximum, co);
        weighted += co * v;
        volume += v;
    }
    const double local[2] = {weighted, volume};
    double global[2]{};
    state.backend().sum(local, global, 2);
    const double local_max = result.maximum;
    state.backend().maximum(&local_max, &result.maximum, 1);
    result.mean = global[0] / global[1];
    return result;
}

bool all(bool local_condition) {
    return detail::execution().backend().all(local_condition);
}

} // namespace babelsim::diagnostics
