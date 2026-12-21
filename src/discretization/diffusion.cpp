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
                       const OperatorOptions& options, std::optional<ScalarField> tangential={},
                       std::optional<VectorField> gradient={}) {
    auto& state = equationState(equation);
    const auto& field = *state.unknown;
    DiscreteEquation<T> contribution(field.mesh());
    if constexpr (std::is_same_v<T, double>) {
        if (*options.diffusion != DiffusionMethod::Orthogonal) {
            if constexpr (std::is_same_v<Coefficient, ScalarField>) {
                // Flux recovery also reads ghost faces.
                for (double value : impl::fieldValues(coefficient))
                    if (value < 0.0 || !std::isfinite(value))
                        throw std::invalid_argument(
                            "face diffusivity must be non-negative and finite");
            }
            if (!gradient) {
                gradient.emplace(field.mesh(), FieldLocation::Cell, "equ.frozenGradient");
                impl::operators::gradientForExchange(field, *gradient, *options.gradient);
                backend().synchronizeUpdated(*gradient);
            }
            addDiffusion(contribution, coefficient, field, *gradient, *options.diffusion);
        } else {
            addDiffusion(contribution, coefficient, field, *options.gradient, *options.diffusion);
        }
        if (tangential) {
            const auto& mesh=field.mesh();
            const auto* flux=impl::fieldData(std::as_const(*tangential));
            for (Index f:impl::meshData(mesh).owned_faces) {
                contribution.source[mesh.owner(f)]+=flux[f];
                if (!mesh.boundaryFace(f)) contribution.source[mesh.neighbour(f)]-=flux[f];
            }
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
                                       freeze(), field, std::move(gradient), *options.diffusion, std::move(tangential)}),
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

namespace {
bool positiveDefinite(const Tensor3& k) {
    for (int i=0;i<3;++i)
        for (int j=0;j<3;++j)
            if (!std::isfinite(k[i][j]) || k[i][j]!=k[j][i]) return false;
    // Sylvester's criterion on the symmetric tensor.
    const double minor=k[0][0]*k[1][1]-k[0][1]*k[0][1];
    const double determinant=dot(k[0],cross(k[1],k[2]));
    return k[0][0]>0 && minor>0 && determinant>0 && std::isfinite(determinant);
}

// Split Sf.K.grad into an implicit normal part and a deferred tangential flux.
// Save precisely the latter, so faceFlux() and the assembled equation agree
// even if the solution or the tensor changes before flux recovery.
template<class Sample>
void tensorDiffusion(Equation<double>& equation, double factor, const OperatorOptions& options,
                     Sample sample) {
    requireFinite(factor);
    const auto& field=*equationState(equation).unknown;
    const auto& mesh=field.mesh();
    backend().synchronize(field);
    VectorField gradient(mesh,FieldLocation::Cell,"equ.tensorGradient");
    impl::operators::gradientForExchange(field,gradient,*options.gradient);
    backend().synchronizeUpdated(gradient);
    ScalarField normal(mesh,FieldLocation::Face,"equ.normalConductivity");
    ScalarField tangential(mesh,FieldLocation::Face,"equ.tangentialFlux");
    const auto* g=impl::fieldData(std::as_const(gradient));
    auto* coefficient=impl::fieldData(normal);
    auto* flux=impl::fieldData(tangential);
    bool valid=true;
    for (Index f:impl::meshData(mesh).owned_faces) {
        const auto k=sample(f);
        if (!positiveDefinite(k)) {valid=false; continue;}
        const auto n=mesh.faceNormal(f);
        const auto kn=dot(k,n);
        coefficient[f]=dot(n,kn);
        const auto grad=mesh.boundaryFace(f) ? g[mesh.owner(f)]
            : impl::operators::internalFaceValue(gradient,f);
        flux[f]=mesh.faceArea(f)*dot(kn-coefficient[f]*n,grad);
        if (!std::isfinite(flux[f]) || !(coefficient[f]>0)) valid=false;
    }
    if (!backend().all(valid))
        throw std::invalid_argument("diffusion requires finite symmetric positive definite conductivity");
    backend().synchronizeUpdated(normal);
    backend().synchronizeUpdated(tangential);
    if (*options.diffusion==DiffusionMethod::Orthogonal)
        assembleDiffusion(equation,normal,factor,options,std::move(tangential));
    else
        assembleDiffusion(equation,normal,factor,options,std::move(tangential),std::move(gradient));
}
} // namespace

void laplacian(Equation<double>& equation,const Tensor3& k,double factor,const std::string& term,
               const OperatorOptions& overrides) {
    auto options=equation.options(term);
    options.overlay(overrides);
    tensorDiffusion(equation,factor,options,[&](Index){return k;});
}

void laplacian(Equation<double>& equation,const TensorField& k,double factor,const std::string& term,
               const OperatorOptions& overrides) {
    auto options=equation.options(term);
    options.overlay(overrides);
    const auto& mesh=equationState(equation).unknown->mesh();
    if (&k.mesh()!=&mesh || (k.location()!=FieldLocation::Cell && k.location()!=FieldLocation::Face))
        throw std::invalid_argument("conductivity must be a cell or face tensor on the equation mesh");
    k.validateStorage();
    backend().synchronize(k);
    if (k.location()==FieldLocation::Face) {
        tensorDiffusion(equation,factor,options,[&](Index f){return impl::fieldData(k)[f];});
        return;
    }
    bool valid=true;
    for (Index i:impl::meshData(mesh).owned_cells)
        valid=valid && positiveDefinite(impl::fieldData(k)[i]);
    if (!backend().all(valid))
        throw std::invalid_argument("cell conductivity must be symmetric positive definite");
    // Interpolate each row using the coefficient scheme and its boundary traces.
    TensorField faces(mesh,FieldLocation::Face,"equ.faceConductivity");
    VectorField row(mesh,FieldLocation::Cell);
    VectorField values(mesh,FieldLocation::Face);
    row.useCalculatedBoundary();
    for (int i=0;i<3;++i) {
        row.evaluate(k,[i](Tensor3 value){return value[i];});
        interpolate(row,values,options.coefficientInterpolation.value_or(*options.interpolation),
                    options.coefficientGradient.value_or(*options.gradient));
        for (Index f:impl::meshData(mesh).owned_faces)
            impl::fieldData(faces)[f][i]=impl::fieldData(std::as_const(values))[f];
    }
    tensorDiffusion(equation,factor,options,[&](Index f){return impl::fieldData(std::as_const(faces))[f];});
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
        auto correction =
            diffusionCorrection(snapshot.coefficient, snapshot.iterate,
                                snapshot.gradient ? &*snapshot.gradient : nullptr, snapshot.method);
        if (snapshot.tangential) correction += *snapshot.tangential;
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
