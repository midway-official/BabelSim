#include "equation_state.h"

namespace babelsim::equ {

namespace {
// Freeze the actual explicit flux, including any limiter evaluated at assembly.
// A frozen gradient alone is insufficient when the limiter also depends on x.
ScalarField diffusionCorrection(const ScalarField& diffusivity, const ScalarField& field,
                                const VectorField* reconstructed_gradient,
                                DiffusionMethod diffusionMethod) {
    ScalarField correction(field.mesh(), FieldLocation::Face, "equ.frozenCorrection");
    if (diffusionMethod == DiffusionMethod::Orthogonal)
        return correction;
    if (!reconstructed_gradient)
        throw std::logic_error("corrected diffusion requires a reconstructed gradient");
    diffusionFlux(diffusivity, field, *reconstructed_gradient, correction, diffusionMethod);
    ScalarField orthogonal(field.mesh(), FieldLocation::Face, "equ.orthogonalFlux");
    diffusionFlux(diffusivity, field, *reconstructed_gradient, orthogonal,
                  DiffusionMethod::Orthogonal);
    correction -= orthogonal;
    return correction;
}
ScalarField frozenDiffusionFlux(const ScalarField& coefficient, const ScalarField& iterate,
                                const ScalarField& correction, const VectorField& unusedGradient) {
    ScalarField flux(iterate.mesh(), FieldLocation::Face, "equ.diffusionFluxTerm");
    diffusionFlux(coefficient, iterate, unusedGradient, flux, DiffusionMethod::Orthogonal);
    flux += correction;
    return flux;
}

// Constant and interpolated diffusivities use the same gradient, assembly
// sign and frozen snapshot. Vector equations only need their coefficients.
template <class T, class Coefficient>
void assembleDiffusion(Equation<T>& equation, const Coefficient& coefficient, double factor,
                       const OperatorOptions& options) {
    auto& state = equationState(equation);
    const auto& field = *state.unknown;
    DiscreteEquation<T> contribution(field.mesh());
    if constexpr (std::is_same_v<T, double>) {
        std::optional<VectorField> gradient;
        if (*options.diffusion != DiffusionMethod::Orthogonal) {
            if constexpr (std::is_same_v<Coefficient, ScalarField>) {
                // Flux recovery also reads ghost faces.
                for (double value : impl::fieldValues(coefficient))
                    if (value < 0.0 || !std::isfinite(value))
                        throw std::invalid_argument(
                            "face diffusivity must be non-negative and finite");
            }
            gradient.emplace(field.mesh(), FieldLocation::Cell, "equ.frozenGradient");
            impl::operators::gradientForExchange(field, *gradient, *options.gradient);
            backend().synchronizeUpdated(*gradient);
            addDiffusion(contribution, coefficient, field, *gradient, *options.diffusion);
        } else {
            addDiffusion(contribution, coefficient, field, *options.gradient, *options.diffusion);
        }
        using Snapshot = typename std::remove_reference_t<decltype(state)>::DiffusionSnapshot;
        auto freeze = [&]() -> ScalarField {
            if constexpr (std::is_same_v<Coefficient, double>)
                return ScalarField(field.mesh(), FieldLocation::Face, "equ.frozenDiffusivity",
                                   coefficient);
            else
                return coefficient;
        };
        state.diffusion.push_back({std::make_shared<Snapshot>(Snapshot{
                                       freeze(), field, std::move(gradient), *options.diffusion}),
                                   factor});
    } else {
        addDiffusion(contribution, coefficient, field, *options.gradient, *options.diffusion);
    }
    // addDiffusion assembles -div(k grad(x)), laplacian expresses +div(k grad(x)).
    accumulate(state.coefficients, contribution, -factor);
}
} // namespace

template <class T>
void laplacian(Equation<T>& equation, double diffusivity, double factor, const std::string& term,
               const OperatorOptions& overrides) {
    requireFinite(diffusivity);
    requireFinite(factor);
    auto& equation_state = equationState(equation);
    auto& field = *equation_state.unknown;
    backend().synchronize(field);
    auto options = equation.options(term);
    options.overlay(overrides);
    assembleDiffusion(equation, diffusivity, factor, options);
}

template <class T>
void laplacian(Equation<T>& equation, const ScalarField& diffusivity, double factor,
               const std::string& term, const OperatorOptions& overrides) {
    requireFinite(factor);
    auto& equation_state = equationState(equation);
    auto& field = *equation_state.unknown;
    if (&diffusivity.mesh() != &field.mesh() || (diffusivity.location() != FieldLocation::Cell &&
                                                 diffusivity.location() != FieldLocation::Face))
        throw std::invalid_argument("equ diffusivity must be a compatible cell or face field");
    backend().synchronize(diffusivity);
    backend().synchronize(field);
    std::optional<ScalarField> face_diffusivity;
    auto options = equation.options(term);
    options.overlay(overrides);
    const ScalarField* face = &diffusivity;
    if (diffusivity.location() == FieldLocation::Cell) {
        face_diffusivity.emplace(field.mesh(), FieldLocation::Face, "equ.diffusivity");
        interpolate(diffusivity, *face_diffusivity,
                    options.coefficientInterpolation.value_or(*options.interpolation),
                    options.coefficientGradient.value_or(*options.gradient));
        backend().synchronizeUpdated(*face_diffusivity);
        face = &*face_diffusivity;
    }
    assembleDiffusion(equation, *face, factor, options);
}

ScalarField faceFlux(const Equation<double>& equation, const ScalarField& solution) {
    const auto& equation_state = equationState(equation);
    requireCellField(solution, equation_state.unknown->mesh());
    ScalarField result(solution.mesh(), FieldLocation::Face, "equ.diffusionFlux");
    // Orthogonal flux ignores this gradient; the explicit part is already frozen.
    const VectorField unusedGradient(solution.mesh(), FieldLocation::Cell);
    for (const auto& contribution : equation_state.diffusion) {
        const auto& snapshot = *contribution.snapshot;
        auto value = snapshot.iterate;
        value = solution; // keep the assembled boundary constraints
        backend().synchronize(value);
        // Only consumers of a face flux need this second evaluation. The
        // gradient, limiter inputs and boundary conditions are assembly-time
        // snapshots, independent of subsequent solves or field changes.
        const auto correction =
            diffusionCorrection(snapshot.coefficient, snapshot.iterate,
                                snapshot.gradient ? &*snapshot.gradient : nullptr, snapshot.method);
        const auto increment =
            frozenDiffusionFlux(snapshot.coefficient, value, correction, unusedGradient);
        result.addScaled(contribution.factor, increment);
    }
    backend().synchronize(result);
    return result;
}

ScalarDiffusion::ScalarDiffusion(ScalarField& unknown, const EquationControl& control,
                                 const std::string& term)
    : equation_(unknown, control), options_(equation_.options(term)) {}

void ScalarDiffusion::assemble(const ScalarField& faceCoefficient,
                               std::optional<double> reference) {
    equation_.reset();
    correction_.reset();
    auto& state = equationState(equation_);
    auto& matrix = state.coefficients;
    if (&faceCoefficient.mesh() != matrix.mesh || faceCoefficient.location() != FieldLocation::Face)
        throw std::invalid_argument("scalar diffusion requires a compatible face coefficient");
    coefficient_.emplace(faceCoefficient);
    backend().synchronize(*coefficient_);
    iterate_.emplace(*state.unknown);
    referenceCell_ = invalid_index;
    addDiffusion(matrix, *coefficient_, *iterate_, *options_.gradient, DiffusionMethod::Orthogonal);
    if (reference) {
        requireFinite(*reference);
        if (hasConstantNullMode(matrix)) {
            referenceCell_ = applyReference(matrix, 0, *reference);
            if (referenceCell_ != invalid_index)
                referenceRhs_ = 0.5 * matrix.diagonal[referenceCell_] * *reference;
        }
    }
    matrix.immutable_matrix = std::make_shared<const impl::MatrixIdentity>();
}

SolveResult ScalarDiffusion::solve(const ScalarField& source, const LinearSolverConfig& config,
                                   const VectorField* reconstructedGradient) {
    auto& state = equationState(equation_);
    if (!state.coefficients.immutable_matrix)
        throw std::logic_error("assemble scalar diffusion before solving");
    correction_.reset();
    *iterate_ = *state.unknown; // preserve the assembled boundary constraints
    backend().synchronize(*iterate_);
    std::optional<VectorField> gradientWorkspace;
    const VectorField* correctionGradient = nullptr;
    if (*options_.diffusion != DiffusionMethod::Orthogonal) {
        if (reconstructedGradient) {
            requireCellField(*reconstructedGradient, iterate_->mesh());
            backend().synchronize(*reconstructedGradient);
            correctionGradient = reconstructedGradient;
        } else {
            gradientWorkspace.emplace(iterate_->mesh(), FieldLocation::Cell, "equ.frozenGradient");
            impl::operators::gradientForExchange(*iterate_, *gradientWorkspace, *options_.gradient);
            backend().synchronizeUpdated(*gradientWorkspace);
            correctionGradient = &*gradientWorkspace;
        }
    }
    refreshDiffusionRhs(state.coefficients, *coefficient_, *iterate_, correctionGradient,
                        *options_.diffusion);
    equ::source(equation_, source);
    if (referenceCell_ != invalid_index)
        state.coefficients.source[referenceCell_] += referenceRhs_;
    auto correction =
        diffusionCorrection(*coefficient_, *iterate_, correctionGradient, *options_.diffusion);
    const auto result = equ::solve(equation_, config);
    correction_.emplace(std::move(correction));
    return result;
}

ScalarField ScalarDiffusion::faceFlux() {
    if (!correction_)
        throw std::logic_error("solve scalar diffusion before recovering its face flux");
    *iterate_ = *equationState(equation_).unknown;
    backend().synchronize(*iterate_);
    ScalarField result(iterate_->mesh(), FieldLocation::Face, "equ.diffusionFlux");
    const VectorField unusedGradient(iterate_->mesh(), FieldLocation::Cell);
    result.addScaled(-1.0,
                     frozenDiffusionFlux(*coefficient_, *iterate_, *correction_, unusedGradient));
    backend().synchronizeUpdated(result);
    return result;
}

template void laplacian(Equation<double>&, double, double, const std::string&,
                        const OperatorOptions&);
template void laplacian(Equation<double>&, const ScalarField&, double, const std::string&,
                        const OperatorOptions&);
template void laplacian(Equation<Vec3>&, double, double, const std::string&,
                        const OperatorOptions&);
template void laplacian(Equation<Vec3>&, const ScalarField&, double, const std::string&,
                        const OperatorOptions&);

} // namespace babelsim::equ
