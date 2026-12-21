#include "equation_state.h"
#include "babelsim/math.h"

namespace babelsim::equ {

// Algebra operates on integrated coefficients (no extra cell-volume factor).
template <class T>
void scale(Equation<T>& equation, double f) {
    requireFinite(f);
    auto& coefficients = equationState(equation).coefficients;
    for (auto& v : coefficients.diagonal)
        v *= f;
    for (auto& v : coefficients.upper)
        v *= f;
    for (auto& v : coefficients.lower)
        v *= f;
    for (auto& v : coefficients.source)
        v = f * v;
    for (auto& contribution : equationState(equation).diffusion)
        contribution.factor *= f;
}
template <class T>
void add(Equation<T>& equation, const Equation<T>& b, double f) {
    auto& target_state = equationState(equation);
    const auto& source_state = equationState(b);
    if (target_state.unknown != source_state.unknown)
        throw std::invalid_argument("matrix addition requires same unknown binding");
    if (source_state.boundary_flux != nullptr) {
        if (target_state.boundary_flux != nullptr &&
            target_state.boundary_flux != source_state.boundary_flux)
            throw std::invalid_argument("one equation requires one boundary flux context");
        target_state.boundary_flux = source_state.boundary_flux;
    }
    // Copy first so self-addition does not invalidate iterators.
    auto contributions = source_state.diffusion;
    accumulate(target_state.coefficients, source_state.coefficients, f);
    for (auto& contribution : contributions) {
        contribution.factor *= f;
        target_state.diffusion.push_back(std::move(contribution));
    }
}
template <class T>
void addDiagonal(Equation<T>& equation, const ScalarField& d) {
    auto& equation_state = equationState(equation);
    requireCellField(d, equation_state.unknown->mesh());
    for (Index i : impl::meshData(d.mesh()).owned_cells)
        equation_state.coefficients.diagonal[i] += impl::fieldData(d)[i];
}
template <class T>
void addRhs(Equation<T>& equation, const Field<T>& b) {
    auto& equation_state = equationState(equation);
    requireCellField(b, equation_state.unknown->mesh());
    for (Index i : impl::meshData(b.mesh()).owned_cells)
        equation_state.coefficients.source[i] += impl::fieldData(b)[i];
}
namespace {
template <class T>
Field<T> applyOwned(const DiscreteEquation<T>& coefficients, const Field<T>& field) {
    const auto& mesh = impl::execution().mesh();
    requireCellField(field, mesh);
    backend().synchronize(field);
    Field<T> y(mesh, FieldLocation::Cell, "equ.apply");
    auto* values = impl::fieldData(y);
    const auto* xv = impl::fieldData(field);
    const auto& geometry = impl::meshData(mesh);
    for (Index i : geometry.owned_cells)
        values[i] = coefficients.diagonal[i] * xv[i];
    // upper couples owner <- neighbour; lower couples neighbour <- owner.
    // Ghost values are readable, but only owned rows are written.
    for (Index f : geometry.owned_faces) {
        const Index o = geometry.face_owner[f], n = geometry.face_neighbour[f];
        if (n == invalid_index)
            continue;
        if (impl::isOwned(mesh, o))
            values[o] += coefficients.upper[f] * xv[n];
        if (impl::isOwned(mesh, n))
            values[n] += coefficients.lower[f] * xv[o];
    }
    return y;
}
} // namespace

template <class T>
Field<T> apply(const Equation<T>& equation, const Field<T>& field) {
    auto y = applyOwned(equationState(equation).coefficients, field);
    backend().synchronizeUpdated(y);
    return y;
}
template <class T>
Field<T> residual(const Equation<T>& equation, const Field<T>& field) {
    auto r = applyOwned(equationState(equation).coefficients, field);
    const auto& coefficients = equationState(equation).coefficients;
    auto* values = impl::fieldData(r);
    for (Index i : impl::meshData(field.mesh()).owned_cells)
        values[i] = coefficients.source[i] - values[i];
    backend().synchronizeUpdated(r);
    return r;
}

ScalarField offDiagonalSum(const Equation<Vec3>& equation) {
    const auto& state = equationState(equation);
    const auto& mesh = state.unknown->mesh();
    const auto& coefficients = state.coefficients;
    ScalarField result(mesh, FieldLocation::Cell, "equ.offDiagonalSum");
    auto* values = impl::fieldData(result);
    for (Index face = 0; face < mesh.faceCount(); ++face) {
        const Index owner = mesh.owner(face), neighbour = mesh.neighbour(face);
        if (neighbour == invalid_index)
            continue;
        if (impl::isOwned(mesh, owner))
            values[owner] += coefficients.upper[face];
        if (impl::isOwned(mesh, neighbour))
            values[neighbour] += coefficients.lower[face];
    }
    backend().synchronize(result);
    return result;
}

template <class T>
void relax(Equation<T>& equation, const Field<T>& previous, double alpha) {
    if (!(alpha > 0 && alpha <= 1))
        throw std::invalid_argument("relaxation must be in (0,1]");
    auto& equation_state = equationState(equation);
    requireCellField(previous, equation_state.unknown->mesh());
    auto& coefficients = equation_state.coefficients;
    for (Index i : impl::meshData(previous.mesh()).owned_cells) {
        const double extra = coefficients.diagonal[i] * (1 / alpha - 1);
        coefficients.diagonal[i] += extra;
        coefficients.source[i] += extra * impl::fieldData(previous)[i];
    }
}
// Reference constraints use global cell IDs; every rank participates.
Index applyReference(ScalarDiscreteEquation& coefficients, Index global_cell, double value) {
    requireFinite(value);
    const auto& mesh = *coefficients.mesh;
    Index localCell = invalid_index;
    for (Index i : impl::meshData(mesh).owned_cells) {
        if (impl::globalCellId(mesh, i) != global_cell)
            continue;
        if (!(coefficients.diagonal[i] > 0))
            throw std::invalid_argument("reference requires a positive diagonal");
        coefficients.source[i] += coefficients.diagonal[i] * value;
        coefficients.diagonal[i] *= 2;
        localCell = i;
    }
    if (backend().all(localCell == invalid_index))
        throw std::invalid_argument("reference global cell does not exist");
    return localCell;
}

bool hasConstantNullMode(const ScalarDiscreteEquation& coefficients) {
    const auto& mesh = *coefficients.mesh;
    auto rowSum = coefficients.diagonal;
    auto magnitude = coefficients.diagonal;
    for (auto& v : magnitude)
        v = std::abs(v);
    for (Index f = 0; f < mesh.faceCount(); ++f) {
        const Index o = mesh.owner(f), n = mesh.neighbour(f);
        if (n == invalid_index)
            continue;
        if (impl::isOwned(mesh, o)) {
            rowSum[o] += coefficients.upper[f];
            magnitude[o] += std::abs(coefficients.upper[f]);
        }
        if (impl::isOwned(mesh, n)) {
            rowSum[n] += coefficients.lower[f];
            magnitude[n] += std::abs(coefficients.lower[f]);
        }
    }
    bool constantMode = true;
    for (Index i : impl::meshData(mesh).owned_cells)
        constantMode =
            constantMode && std::isfinite(rowSum[i]) &&
            std::abs(rowSum[i]) <= 64 * std::numeric_limits<double>::epsilon() * magnitude[i];
    return backend().all(constantMode);
}

template void scale(Equation<double>&, double);
template void add(Equation<double>&, const Equation<double>&, double);
template void addDiagonal(Equation<double>&, const ScalarField&);
template void addRhs(Equation<double>&, const Field<double>&);
template Field<double> apply(const Equation<double>&, const Field<double>&);
template Field<double> residual(const Equation<double>&, const Field<double>&);
template void relax(Equation<double>&, const Field<double>&, double);
template void scale(Equation<Vec3>&, double);
template void add(Equation<Vec3>&, const Equation<Vec3>&, double);
template void addDiagonal(Equation<Vec3>&, const ScalarField&);
template void addRhs(Equation<Vec3>&, const Field<Vec3>&);
template Field<Vec3> apply(const Equation<Vec3>&, const Field<Vec3>&);
template Field<Vec3> residual(const Equation<Vec3>&, const Field<Vec3>&);
template void relax(Equation<Vec3>&, const Field<Vec3>&, double);

} // namespace babelsim::equ

namespace babelsim::diagnostics {
namespace {
double square(double value) {
    return value * value;
}
double square(Vec3 value) {
    return squaredNorm(value);
}
} // namespace

template <class T>
double relativeResidual(const equ::Equation<T>& equation, const Field<T>& field) {
    const auto ax = equ::applyOwned(equationState(equation).coefficients, field);
    const auto* values = detail::fieldData(ax);
    const auto& source = equ::equationState(equation).coefficients.source;
    double local[3]{}, global[3]{};
    for (Index cell : detail::meshData(field.mesh()).owned_cells) {
        local[0] += square(source[cell] - values[cell]);
        local[1] += square(values[cell]);
        local[2] += square(source[cell]);
    }
    equ::backend().sum(local, global, 3);
    return std::sqrt(global[0]) / std::max(std::sqrt(global[1]) + std::sqrt(global[2]), 1e-30);
}
template double relativeResidual(const equ::Equation<double>&, const ScalarField&);
template double relativeResidual(const equ::Equation<Vec3>&, const VectorField&);
} // namespace babelsim::diagnostics

namespace babelsim::math {
namespace {
template<class Coefficient>
VectorField vectorLaplacian(const Coefficient& k,const VectorField& u,const OperatorOptions& options) {
    const auto& mesh=detail::execution().mesh();
    equ::requireCellField(u,mesh);
    equ::backend().synchronize(u);
    VectorDiscreteEquation matrix(mesh);
    addDiffusion(matrix,k,u,*options.gradient,*options.diffusion);
    auto result=equ::applyOwned(matrix,u);
    auto* values=detail::fieldData(result);
    for (Index i:detail::meshData(mesh).owned_cells)
        values[i]=(1./mesh.cellVolume(i))*(matrix.source[i]-values[i]);
    equ::backend().synchronizeUpdated(result);
    result.useCalculatedBoundary();
    return result;
}
}
VectorField laplacian(double k,const VectorField& u,const OperatorOptions& opts) {
    return vectorLaplacian(k,u,opts.resolved());
}
VectorField laplacian(const ScalarField& k,const VectorField& u,const OperatorOptions& opts) {
    const auto options=opts.resolved();
    if (&k.mesh()!=&u.mesh() || &u.mesh()!=&detail::execution().mesh() || k.location()==FieldLocation::Vertex)
        throw std::invalid_argument("vector laplacian requires cell or face coefficients on the same mesh");
    if (k.location()==FieldLocation::Face) {
        equ::backend().synchronize(k);
        return vectorLaplacian(k,u,options);
    }
    auto interpolation=options;
    if (options.coefficientInterpolation) interpolation.interpolation=options.coefficientInterpolation;
    if (options.coefficientGradient) interpolation.gradient=options.coefficientGradient;
    return vectorLaplacian(math::interpolate(k,interpolation),u,options);
}
}
