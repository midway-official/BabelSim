#include "equation_state.h"
#include "babelsim/solver.h"
#include "babelsim/time_discretization.h"

namespace babelsim::equ {

// Spatial terms: assemble immediately into the bound equation.
template <class T>
void div(Equation<T>& equation, const ScalarField& phi, double factor, const std::string& term,
         const OperatorOptions& overrides) {
    requireFinite(factor);
    auto& equation_state = equationState(equation);
    auto& field = *equation_state.unknown;
    if (&phi.mesh() != &field.mesh() || phi.location() != FieldLocation::Face)
        throw std::invalid_argument("equ::div requires a face flux");
    if (equation_state.boundary_flux != nullptr && equation_state.boundary_flux != &phi)
        throw std::invalid_argument("one equation requires one boundary flux context");
    equation_state.boundary_flux = &phi;
    backend().synchronize(phi);
    auto options = equation.options(term);
    options.overlay(overrides);
    // Upwind reads only the face flux and the local owner at physical boundaries.
    if (*options.convection != ConvectionMethod::Upwind)
        backend().synchronize(field);
    addConvection(equation_state.coefficients, phi, field, *options.convection,
                  *options.interpolation, *options.gradient, factor);
}
template <class T>
void reaction(Equation<T>& equation, double c) {
    requireFinite(c);
    auto& equation_state = equationState(equation);
    const auto& mesh = equation_state.unknown->mesh();
    for (Index i : impl::meshData(mesh).owned_cells)
        equation_state.coefficients.diagonal[i] += c * mesh.cellVolume(i);
}
template <class T>
void reaction(Equation<T>& equation, const ScalarField& c, double factor) {
    requireFinite(factor);
    auto& equation_state = equationState(equation);
    const auto& mesh = equation_state.unknown->mesh();
    requireCellField(c, mesh);
    for (Index i : impl::meshData(mesh).owned_cells) {
        requireFinite(impl::fieldData(c)[i]);
        equation_state.coefficients.diagonal[i] +=
            factor * impl::fieldData(c)[i] * mesh.cellVolume(i);
    }
}
template <class T>
void source(Equation<T>& equation, T value) {
    auto& equation_state = equationState(equation);
    const auto& mesh = equation_state.unknown->mesh();
    for (Index i : impl::meshData(mesh).owned_cells)
        equation_state.coefficients.source[i] += mesh.cellVolume(i) * value;
}
template <class T>
void source(Equation<T>& equation, const Field<T>& value, double factor) {
    requireFinite(factor);
    auto& equation_state = equationState(equation);
    const auto& mesh = equation_state.unknown->mesh();
    requireCellField(value, mesh);
    for (Index i : impl::meshData(mesh).owned_cells)
        equation_state.coefficients.source[i] +=
            factor * mesh.cellVolume(i) * impl::fieldData(value)[i];
}

template <class T>
void ddt(Equation<T>& equation, double capacity, const Field<T>& previous, double dt,
         TimeMethod method, const Field<T>* older, double previous_dt) {
    addTimeDerivative(equationState(equation).coefficients, previous, dt, capacity, method, older,
                      previous_dt);
}
template <class T>
void ddt(Equation<T>& equation, const ScalarField& capacity, const Field<T>& previous, double dt,
         TimeMethod method, const Field<T>* older, double previous_dt) {
    addTimeDerivative(equationState(equation).coefficients, previous, dt, capacity, method, older,
                      previous_dt);
}

template <class T, class Capacity>
void historyTime(Equation<T>& equation, const Capacity& capacity, const time::History<T>& history) {
    const auto method = numericalMethods().time;
    if (method == TimeMethod::Steady)
        return;
    auto& state = equationState(equation);
    history.requireBinding(*state.unknown);
    const auto weights = time::weights(method, history);
    assembleTime(state.coefficients, history.previous(), capacity, weights, &history.older());
}
template <class T>
void ddt(Equation<T>& equation, double c, const time::History<T>& h) {
    historyTime(equation, c, h);
}
template <class T>
void ddt(Equation<T>& equation, const ScalarField& c, const time::History<T>& h) {
    historyTime(equation, c, h);
}

template<class T>
void conservativeDdt(Equation<T>& equation,const ScalarField& rho,const time::History<double>& density,
                     const time::History<T>& history) {
    const auto method = numericalMethods().time;
    if (method == TimeMethod::Steady) return;
    auto& state = equationState(equation);
    const auto& mesh = state.unknown->mesh();
    requireCellField(rho,mesh);
    requireCellField(density.previous(),mesh);
    requireCellField(history.previous(),mesh);
    history.requireBinding(*state.unknown);
    density.requireBinding(rho);
    time::requireMatching(density,history);
    const auto w = time::weights(method,history);
    for (Index i:impl::meshData(mesh).owned_cells) {
        const auto volume=mesh.cellVolume(i);
        const auto current=impl::fieldData(rho)[i];
        const auto old=impl::fieldData(density.previous())[i];
        requireFinite(current);
        requireFinite(old);
        T rhs=(w.previous*old)*impl::fieldData(history.previous())[i];
        if (w.older!=0) {
            const auto older=impl::fieldData(density.older())[i];
            requireFinite(older);
            rhs+=(w.older*older)*impl::fieldData(history.older())[i];
        }
        state.coefficients.diagonal[i]+=volume*w.current*current;
        state.coefficients.source[i]+=volume*rhs;
    }
}
template void conservativeDdt(Equation<double>&,const ScalarField&,const time::History<double>&,const time::History<double>&);
template void conservativeDdt(Equation<Vec3>&,const ScalarField&,const time::History<double>&,const time::History<Vec3>&);

template void div(Equation<double>&, const ScalarField&, double, const std::string&,
                  const OperatorOptions&);
template void reaction(Equation<double>&, double);
template void reaction(Equation<double>&, const ScalarField&, double);
template void source(Equation<double>&, double);
template void source(Equation<double>&, const Field<double>&, double);
template void ddt(Equation<double>&, double, const Field<double>&, double, TimeMethod,
                  const Field<double>*, double);
template void ddt(Equation<double>&, const ScalarField&, const Field<double>&, double, TimeMethod,
                  const Field<double>*, double);
template void ddt(Equation<double>&, double, const time::History<double>&);
template void ddt(Equation<double>&, const ScalarField&, const time::History<double>&);
template void div(Equation<Vec3>&, const ScalarField&, double, const std::string&,
                  const OperatorOptions&);
template void reaction(Equation<Vec3>&, double);
template void reaction(Equation<Vec3>&, const ScalarField&, double);
template void source(Equation<Vec3>&, Vec3);
template void source(Equation<Vec3>&, const Field<Vec3>&, double);
template void ddt(Equation<Vec3>&, double, const Field<Vec3>&, double, TimeMethod,
                  const Field<Vec3>*, double);
template void ddt(Equation<Vec3>&, const ScalarField&, const Field<Vec3>&, double, TimeMethod,
                  const Field<Vec3>*, double);
template void ddt(Equation<Vec3>&, double, const time::History<Vec3>&);
template void ddt(Equation<Vec3>&, const ScalarField&, const time::History<Vec3>&);

} // namespace babelsim::equ
