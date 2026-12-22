#pragma once

#include "babelsim/field.h"
#include "babelsim/equation_control.h"
#include "babelsim/history.h"
#include "babelsim/methods.h"
#include "babelsim/solver_control.h"
#include <memory>
#include <optional>

namespace babelsim::equ {
namespace detail { struct EquationAccess; }

// An integrated cell system Ax=b. Assembly calls freeze their inputs immediately.
// The field binding supplies layout, boundary conditions and the current iterate
// for deferred corrections. reset() retains allocation and removes contributions.
template<class T> class Equation {
public:
    Equation(Field<T>& unknown, const EquationControl& control);
    OperatorOptions options(const std::string& term = {}) const;
    const std::string& name() const;
    ~Equation();
    Equation(Equation&&) noexcept;
    Equation& operator=(Equation&&) noexcept;
    Equation(const Equation&) = delete;
    Equation& operator=(const Equation&) = delete;
    void reset(); // retain allocation and unknown binding, remove all terms
    void ddt(double capacity, const time::History<T>&);
    void ddt(const ScalarField& capacity, const time::History<T>&);
    void conservativeDdt(const ScalarField& rho, const time::History<double>&, const time::History<T>&);
    void convection(const ScalarField& phi, double scale=1, const std::string& term="convection");
    // Add -div(k grad(x)) to the left hand side.
    void diffusion(double k, const std::string& term="diffusion");
    void diffusion(const ScalarField& k, const std::string& term="diffusion");
    // Symmetric positive definite conductivity for a scalar unknown.
    template<class K, std::enable_if_t<std::is_same_v<T,double> &&
             (std::is_same_v<K,Tensor3> || std::is_base_of_v<TensorField,K>),int> = 0>
    void diffusion(const K& k, const std::string& term="diffusion");
    void reaction(double coefficient);
    void reaction(const ScalarField& coefficient, double scale=1);
    void source(T value);
    void source(const Field<T>& value, double scale=1);
    void addIntegratedRhs(const Field<T>& value);
    void addIntegratedDiagonal(const ScalarField& coefficient);
    SolveResult solve() const;
    SolveResult solve(const LinearSolverConfig&) const;
    Equation copy() const; // independent assembled coefficients, same unknown
    ScalarField diagonal() const; // integrated aP
    Field<T> rhs() const; // integrated b
    void reference(Index globalCell, double value); // scalar gauge at an explicit cell
    // If a scalar matrix has a constant null mode, pin global cell 0 to value.
    void anchorIfNeeded(double value);
private:
    struct Storage;
    std::unique_ptr<Storage> storage_;
    friend struct detail::EquationAccess;
};
template<class T> Equation<T> createEquation(Field<T>& unknown, const EquationControl& control) {
    return Equation<T>(unknown, control);
}
template<class T> Equation<T> createEquation(const Case& problem, const std::string& name,
    Field<T>& unknown, std::initializer_list<std::string> terms = {}) {
    return Equation<T>(unknown, readEquationControl(problem, name, unknown, terms));
}
template<class T> Equation<T> createEquation(const Case& problem, const EquationDescription& description,
    Field<T>& unknown) {
    return Equation<T>(unknown, readEquationControl(problem, description, unknown));
}

// Operators add to the LHS, source adds to the RHS. For bound unknown x:
// div(eq, phi, c) adds c*div(phi*x); phi is an oriented, integrated face flux and
// becomes the boundary-flux context of the equation: a second, different phi is
// rejected instead of silently overwriting the unknown's boundary traces.
// laplacian adds multiplier*div(coefficient*grad(x)); -1 is usual LHS diffusion.
template<class T> void div(Equation<T>&, const ScalarField& flux, double scale = 1.0,
    const std::string& term = {}, const OperatorOptions& options = {});
template<class T> void laplacian(Equation<T>&, double coefficient, double multiplier,
    const std::string& term = {}, const OperatorOptions& options = {});
template<class T> void laplacian(Equation<T>&, const ScalarField& coefficient, double multiplier,
    const std::string& term = {}, const OperatorOptions& options = {});
void laplacian(Equation<double>&, const Tensor3&, double multiplier,
    const std::string& term = {}, const OperatorOptions& options = {});
void laplacian(Equation<double>&, const TensorField&, double multiplier,
    const std::string& term = {}, const OperatorOptions& options = {});
template<class T>
template<class K, std::enable_if_t<std::is_same_v<T,double> &&
    (std::is_same_v<K,Tensor3> || std::is_base_of_v<TensorField,K>),int>>
void Equation<T>::diffusion(const K& k, const std::string& term) {
    equ::laplacian(*this,k,-1,term);
}
template<class T> void reaction(Equation<T>&, double coefficient);
template<class T> void reaction(Equation<T>&, const ScalarField& coefficient, double scale = 1.0);
template<class T> void source(Equation<T>&, T value);
inline void source(Equation<double>& equation, double value) { source<double>(equation,value); }
template<class T> void source(Equation<T>&, const Field<T>& value, double scale = 1.0);

// Nonconservative capacity*d(x)/dt. BDF2 requires two explicit histories;
// variable step BDF2 uses previous_dt. No implicit history registration occurs.
template<class T> void ddt(Equation<T>&, double capacity, const Field<T>& previous,
    double dt, TimeMethod method = TimeMethod::Euler,
    const Field<T>* older = nullptr, double previous_dt = 0.0);
template<class T> void ddt(Equation<T>&, const ScalarField& capacity, const Field<T>& previous,
    double dt, TimeMethod method = TimeMethod::Euler,
    const Field<T>* older = nullptr, double previous_dt = 0.0);

// Configured Euler/BDF2 with explicit saved histories; first BDF2 step uses Euler.
template<class T> void ddt(Equation<T>&,double capacity,const time::History<T>&);
template<class T> void ddt(Equation<T>&,const ScalarField& capacity,const time::History<T>&);

// Algebra operates on already integrated coefficients. No volume factor here.
template<class T> void scale(Equation<T>&, double);
template<class T> void add(Equation<T>&, const Equation<T>&, double factor = 1.0);
template<class T> void addDiagonal(Equation<T>&, const ScalarField&);
template<class T> void addRhs(Equation<T>&, const Field<T>&);
template<class T> Field<T> apply(const Equation<T>&, const Field<T>&);
ScalarField offDiagonalSum(const Equation<Vec3>&); // integrated sum of neighbour coefficients
template<class T> Field<T> residual(const Equation<T>&, const Field<T>&); // b-Ax
// Canonical relaxation: diagonal/=alpha; b+=(new-old diagonal)*previous.
template<class T> void relax(Equation<T>&, const Field<T>& previous, double alpha);
// Sum of scalar diffusion LHS face fluxes, using the explicit corrections
// (including their limiters) and boundary data frozen during assembly.
ScalarField faceFlux(const Equation<double>&, const ScalarField& solution);
template<class T> SolveResult solve(const Equation<T>&, Field<T>&);
template<class T> SolveResult solve(const Equation<T>&, Field<T>&, const LinearSolverConfig&);
// The equation already owns the binding to its unknown.  These overloads
// prevent a second target argument from accidentally disagreeing with it.
template<class T> SolveResult solve(const Equation<T>&);
template<class T> SolveResult solve(const Equation<T>&, const LinearSolverConfig&);

// Conservative density transport uses rho at each corresponding time level.
template<class T> void conservativeDdt(Equation<T>&,const ScalarField&,const time::History<double>&,const time::History<T>&);
template<class T> void Equation<T>::ddt(double c,const time::History<T>& h) { equ::ddt(*this,c,h); }
template<class T> void Equation<T>::ddt(const ScalarField& c,const time::History<T>& h) { equ::ddt(*this,c,h); }
template<class T> void Equation<T>::conservativeDdt(const ScalarField& c,const time::History<double>& r,const time::History<T>& h) { equ::conservativeDdt(*this,c,r,h); }
template<class T> void Equation<T>::convection(const ScalarField& phi,double scale,const std::string& term) { equ::div(*this,phi,scale,term); }
template<class T> void Equation<T>::diffusion(double k,const std::string& term) { equ::laplacian(*this,k,-1,term); }
template<class T> void Equation<T>::diffusion(const ScalarField& k,const std::string& term) { equ::laplacian(*this,k,-1,term); }
template<class T> void Equation<T>::reaction(double c) { equ::reaction(*this,c); }
template<class T> void Equation<T>::reaction(const ScalarField& c,double scale) { equ::reaction(*this,c,scale); }
template<class T> void Equation<T>::source(T value) { equ::source(*this,value); }
template<class T> void Equation<T>::source(const Field<T>& f,double scale) { equ::source(*this,f,scale); }
template<class T> void Equation<T>::addIntegratedRhs(const Field<T>& f) { equ::addRhs(*this,f); }
template<class T> void Equation<T>::addIntegratedDiagonal(const ScalarField& f) { equ::addDiagonal(*this,f); }
template<class T> SolveResult Equation<T>::solve() const { return equ::solve(*this); }
template<class T> SolveResult Equation<T>::solve(const LinearSolverConfig& config) const { return equ::solve(*this,config); }

extern template class Equation<double>;
extern template class Equation<Vec3>;

// Repeated -div(k grad(x)) solves. assemble() freezes the face coefficient,
// boundary constraints and optional pressure gauge. Each solve refreshes
// the explicit correction and adds its own volumetric source.
class ScalarDiffusion {
public:
    ScalarDiffusion(ScalarField& unknown, const EquationControl&, const std::string& term = {});
    void assemble(const ScalarField& faceCoefficient, std::optional<double> reference = {});
    // An optional gradient must correspond to the current iterate, assembled
    // boundary constraints and this diffusion term's gradient method.
    SolveResult solve(const ScalarField& source, const LinearSolverConfig&,
                      const VectorField* reconstructedGradient = nullptr);
    ScalarField faceFlux(); // LHS flux from the most recently assembled RHS

private:
    Equation<double> equation_;
    OperatorOptions options_;
    std::optional<ScalarField> coefficient_, iterate_, correction_;
    Index referenceCell_ = invalid_index;
    double referenceRhs_ = 0.0;
};
} // namespace babelsim::equ

namespace babelsim::diagnostics {
// Observe the assembled system without reassembly or mutation: ||b-Ax|| /
// max(||Ax|| + ||b||, 1e-30). For nonlinear convergence call before relaxation.
template<class T> double relativeResidual(const equ::Equation<T>&, const Field<T>&);
}
