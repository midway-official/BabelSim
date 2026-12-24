#pragma once

#include "babelsim/solver_control.h"

namespace babelsim {
class Case;
using ApplicationErrorHandler = void (*)(const char* message);

// Physics reports a numerical outcome; only the application maps it to an exit
// code. The same statuses are used for linear solves and whole solver programs.
struct SolverResult {
    SolveStatus status = SolveStatus::Converged;
    static SolverResult completed() { return {SolveStatus::Converged}; }
    static SolverResult notConverged() { return {SolveStatus::MaxIterations}; }
    static SolverResult numericalFailure() { return {SolveStatus::NumericalFailure}; }
};

// Register once at namespace scope. The optional summary is used only by -describe.
// Names and summaries must outlive the registration (use string literals).
class ModuleRegistration {
protected:
    using Runner = SolverResult (*)(Case&);
    ModuleRegistration(const char* name, Runner run, const char* summary, bool solver) noexcept;
    ~ModuleRegistration() noexcept;

private:
    ModuleRegistration(const ModuleRegistration&) = delete;
    ModuleRegistration& operator=(const ModuleRegistration&) = delete;
    const char* m_name;
    Runner m_run;
    const char* m_summary;
    bool m_solver;
    mutable const ModuleRegistration* m_next;
    static const ModuleRegistration*& first() noexcept;
    friend int runApplication(int argc, char* argv[], ApplicationErrorHandler);
};

class SolverRegistration final : public ModuleRegistration {
public:
    SolverRegistration(const char* name, Runner run, const char* summary = "") noexcept
        : ModuleRegistration(name, run, summary, true) {}
};

// Optional discovery for models selected by a host solver.
class ModelRegistration final : public ModuleRegistration {
public:
    explicit ModelRegistration(const char* name, const char* summary = "") noexcept
        : ModuleRegistration(name, nullptr, summary, false) {}
};

// Dispatch and MPI lifetime. Numerical runs never write results implicitly;
// explicitly requested metadata/template commands delegate their output to IO.
// The application may supply its own error handler; default errors are silent.
int runApplication(int argc, char* argv[], ApplicationErrorHandler onError = nullptr);

}  // babelsim 命名空间
