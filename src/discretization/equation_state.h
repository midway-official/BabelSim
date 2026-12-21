#pragma once

#include "babelsim/equ.h"
#include "discretization/operators.h"
#include "internal/fvm_execution.h"
#include "internal/compute_backend.h"
#include "internal/field_access.h"
#include "internal/mesh_access.h"
#include "operator_support.h"
#include <cmath>
#include <optional>
#include <stdexcept>
#include <type_traits>

namespace babelsim::equ {
namespace impl = babelsim::detail;
template <class T>
struct Equation<T>::Storage {
    explicit Storage(Field<T>& field) : unknown(&field), coefficients(field.mesh()) {}
    Field<T>* unknown;
    DiscreteEquation<T> coefficients;
    EquationControl control;
    // 本方程已绑定的唯一面通量上下文。不同通量会给出不同的边界迹，
    // 一个方程只能用一个；记录首个指针以便不一致时立即报错。
    const ScalarField* boundary_flux = nullptr;
    struct DiffusionSnapshot {
        ScalarField coefficient;
        ScalarField iterate;
        std::optional<VectorField> gradient;
        DiffusionMethod method;
        std::optional<ScalarField> tangential{};
    };
    struct DiffusionContribution {
        std::shared_ptr<const DiffusionSnapshot> snapshot;
        double factor;
    };
    std::vector<DiffusionContribution> diffusion;
};
namespace detail {
struct EquationAccess {
    template <class T>
    static auto& get(Equation<T>& equation) {
        return *equation.storage_;
    }
    template <class T>
    static const auto& get(const Equation<T>& equation) {
        return *equation.storage_;
    }
};
} // namespace detail
using detail::EquationAccess;
inline auto& backend() {
    return impl::execution().backend();
}
template <class T>
void requireCellField(const Field<T>& field, const Mesh& mesh) {
    impl::operators::requireField(field, mesh, FieldLocation::Cell, "equation");
}
template <class T>
auto& equationState(const Equation<T>& equation) {
    auto& equation_state = EquationAccess::get(equation);
    if (&equation_state.unknown->mesh() != &impl::execution().mesh())
        throw std::invalid_argument("equ matrix belongs to a different run mesh");
    return equation_state;
}
template <class T>
auto& equationState(Equation<T>& equation) {
    equationState(static_cast<const Equation<T>&>(equation));
    return EquationAccess::get(equation);
}
inline void requireFinite(double v) {
    if (!std::isfinite(v))
        throw std::invalid_argument("nonfinite equ coefficient");
}
template <class T>
void accumulate(DiscreteEquation<T>& equation, const DiscreteEquation<T>& b, double f) {
    requireFinite(f);
    for (std::size_t i = 0; i < equation.diagonal.size(); ++i) {
        equation.diagonal[i] += f * b.diagonal[i];
        equation.source[i] += f * b.source[i];
    }
    for (std::size_t i = 0; i < equation.upper.size(); ++i) {
        equation.upper[i] += f * b.upper[i];
        equation.lower[i] += f * b.lower[i];
    }
}

Index applyReference(ScalarDiscreteEquation&, Index global_cell, double value);
bool hasConstantNullMode(const ScalarDiscreteEquation&);

} // namespace babelsim::equ
