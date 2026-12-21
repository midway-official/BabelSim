#include "equation_control_reader.h"

namespace babelsim::io {
static void numericalName(const std::string& name) {
    if (name.empty() || name.find_first_not_of(
                            "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-") !=
                            std::string::npos)
        throw std::invalid_argument("invalid numerical configuration name: " + name);
}
EquationControl readEquationOptions(const Methods& methods, const Parameters& parameters,
                                    const std::string& name,
                                    const std::vector<std::string>& terms) {
    numericalName(name);
    EquationControl result;
    result.name = name;
    result.spatial = methods.equationOptions(name);
    for (const auto& term : terms) {
        numericalName(term);
        auto options = result.spatial;
        options.overlay(methods.equationTermOptions(name, term));
        options.requireComplete(name + ".term." + term);
        if (!result.terms.emplace(term, options).second)
            throw std::invalid_argument("duplicate equation term " + name + "." + term);
    }
    const auto& p = parameters;
    auto& c = result.linear;
    const auto prefix = "equation." + name + ".";
    const auto solver = p.word(prefix + "kspType");
    if (solver == "cg")
        c.solver = LinearSolverType::ConjugateGradient;
    else if (solver == "bcgs")
        c.solver = LinearSolverType::BiCGSTAB;
    else if (solver == "gmres")
        c.solver = LinearSolverType::GMRES;
    else if (solver == "fgmres")
        c.solver = LinearSolverType::FGMRES;
    else
        throw std::invalid_argument(p.sourcePath().string() + ": unknown KSP type for " + name +
                                    ": " + solver);
    const auto preconditioner = p.word(prefix + "pcType");
    if (preconditioner == "none")
        c.preconditioner = PreconditionerType::None;
    else if (preconditioner == "icc")
        c.preconditioner = PreconditionerType::IncompleteCholesky;
    else if (preconditioner == "hypre")
        c.preconditioner = PreconditionerType::Hypre;
    else if (preconditioner == "gamg")
        c.preconditioner = PreconditionerType::GAMG;
    else if (preconditioner == "bjacobi")
        c.preconditioner = PreconditionerType::BlockJacobi;
    else if (preconditioner == "asm")
        c.preconditioner = PreconditionerType::ASM;
    else if (preconditioner == "jacobi")
        c.preconditioner = PreconditionerType::Jacobi;
    else
        throw std::invalid_argument(p.sourcePath().string() + ": unknown PC type for " + name +
                                    ": " + preconditioner);
    c.absolute_tolerance = p.number(prefix + "absoluteTolerance");
    c.relative_tolerance = p.number(prefix + "relativeTolerance");
    c.max_iterations = p.integer(prefix + "maxIterations");
    c.warm_start = p.boolean(prefix + "warmStart", c.warm_start);
    c.preconditioner_rebuild_interval =
        p.integer(prefix + "preconditionerRebuildInterval", c.preconditioner_rebuild_interval);
    c.preconditioner_reuse_iteration_growth = p.number(
        prefix + "preconditionerReuseIterationGrowth", c.preconditioner_reuse_iteration_growth);
    c.amg_max_levels = p.integer(prefix + "amgMaxLevels", c.amg_max_levels);
    c.amg_coarse_size = p.integer(prefix + "amgCoarseSize", c.amg_coarse_size);
    c.amg_smoothing_steps = p.integer(prefix + "amgSmoothingSteps", c.amg_smoothing_steps);
    c.validate();
    return result;
}
} // namespace babelsim::io
