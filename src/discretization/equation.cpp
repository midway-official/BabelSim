#include "equation_state.h"

namespace babelsim::equ {

template <class T>
Equation<T>::Equation(Field<T>& field, const EquationControl& control)
    : storage_(std::make_unique<Storage>(field)) {
    requireCellField(field, impl::execution().mesh());
    if (field.calculatedBoundary())
        throw std::invalid_argument("equ unknown requires physical boundaries");
    control.linear.validate();
    control.requireSpatial(control.name);
    storage_->control = control;
    for (auto& entry : storage_->control.terms) {
        entry.second.requireComplete(control.name + ".term." + entry.first);
    }
    storage_->coefficients.numerical_identity = control.name;
}
template <class T>
OperatorOptions Equation<T>::options(const std::string& term) const {
    return storage_->control.options(term);
}
template <class T>
const std::string& Equation<T>::name() const {
    return storage_->control.name;
}
template <class T>
Equation<T>::~Equation() = default;
template <class T>
Equation<T>::Equation(Equation&&) noexcept = default;
template <class T>
Equation<T>& Equation<T>::operator=(Equation&&) noexcept = default;
template <class T>
void Equation<T>::reset() {
    auto& storage = equationState(*this);
    storage.coefficients.reset();
    storage.diffusion.clear();
    storage.boundary_flux = nullptr;
}
template <class T>
Equation<T> Equation<T>::copy() const {
    const auto& original = equationState(*this);
    Equation<T> result(*original.unknown, original.control);
    auto& copied = equationState(result);
    copied.coefficients = original.coefficients;
    copied.diffusion = original.diffusion;
    copied.boundary_flux = original.boundary_flux;
    return result;
}
template <class T>
ScalarField Equation<T>::diagonal() const {
    const auto& equation_state = equationState(*this);
    ScalarField d(equation_state.unknown->mesh(), FieldLocation::Cell, "equ.diagonal");
    for (Index i : impl::meshData(d.mesh()).owned_cells)
        impl::fieldData(d)[i] = equation_state.coefficients.diagonal[i];
    backend().synchronizeUpdated(d);
    return d;
}
template <class T>
Field<T> Equation<T>::rhs() const {
    Field<T> b(storage_->unknown->mesh(), FieldLocation::Cell, "equ.rhs");
    const auto& coefficients = equationState(*this).coefficients;
    for (Index i : impl::meshData(b.mesh()).owned_cells)
        impl::fieldData(b)[i] = coefficients.source[i];
    backend().synchronizeUpdated(b);
    return b;
}
template <class T>
void Equation<T>::reference(Index cellIndex, double value) {
    if constexpr (std::is_same_v<T, double>)
        applyReference(equationState(*this).coefficients, cellIndex, value);
    else
        throw std::invalid_argument("reference requires a scalar equation");
}
template <class T>
void Equation<T>::referenceIfUnanchored(double value) {
    if constexpr (std::is_same_v<T, double>) {
        requireFinite(value);
        auto& coefficients = equationState(*this).coefficients;
        if (hasConstantNullMode(coefficients))
            applyReference(coefficients, 0, value);
    } else
        throw std::invalid_argument("reference requires a scalar equation");
}

template <class T>
SolveResult solveConfigured(const Equation<T>& equation, Field<T>& field,
                            const LinearSolverConfig* config) {
    const auto& equation_state = equationState(equation);
    if (equation_state.unknown != &field)
        throw std::invalid_argument("solve target differs from matrix unknown");
    if constexpr (std::is_same_v<T, double>)
        return backend().solve(equation_state.coefficients, field,
                               config ? *config : equation_state.control.linear);
    else {
        const auto components = backend().solve(equation_state.coefficients, field,
                                                config ? *config : equation_state.control.linear);
        SolveResult result;
        result.status = SolveStatus::Converged;
        for (const auto& c : components) {
            if (!c.healthy())
                result.status = SolveStatus::NumericalFailure;
            else if (!c.converged() && result.status != SolveStatus::NumericalFailure)
                result.status = SolveStatus::MaxIterations;
            result.iterations += c.iterations;
            result.initial_residual = std::hypot(result.initial_residual, c.initial_residual);
            result.final_residual = std::hypot(result.final_residual, c.final_residual);
            result.relative_residual = std::max(result.relative_residual, c.relative_residual);
            result.performance += c.performance;
        }
        return result;
    }
}
template <class T>
SolveResult solve(const Equation<T>& equation, Field<T>& field) {
    return solveConfigured(equation, field, nullptr);
}
template <class T>
SolveResult solve(const Equation<T>& equation, Field<T>& field, const LinearSolverConfig& config) {
    config.validate();
    return solveConfigured(equation, field, &config);
}
template <class T>
SolveResult solve(const Equation<T>& equation) {
    return solveConfigured(equation, *EquationAccess::get(equation).unknown, nullptr);
}
template <class T>
SolveResult solve(const Equation<T>& equation, const LinearSolverConfig& config) {
    config.validate();
    return solveConfigured(equation, *EquationAccess::get(equation).unknown, &config);
}

template class Equation<double>;
template SolveResult solve(const Equation<double>&, Field<double>&);
template SolveResult solve(const Equation<double>&, Field<double>&, const LinearSolverConfig&);
template SolveResult solve(const Equation<double>&);
template SolveResult solve(const Equation<double>&, const LinearSolverConfig&);
template class Equation<Vec3>;
template SolveResult solve(const Equation<Vec3>&, Field<Vec3>&);
template SolveResult solve(const Equation<Vec3>&, Field<Vec3>&, const LinearSolverConfig&);
template SolveResult solve(const Equation<Vec3>&);
template SolveResult solve(const Equation<Vec3>&, const LinearSolverConfig&);

} // namespace babelsim::equ
