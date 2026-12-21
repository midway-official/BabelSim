#include "case_report.h"
#include "module_description_support.h"
#include <iostream>
#include <iomanip>
#include <sstream>

namespace babelsim::io {
namespace {
using namespace detail::module_description;
using Path = std::filesystem::path;
std::string origin(const Path& path, size_t line) {
    return line ? path.string() + ":" + std::to_string(line) : "default";
}

const char* name(InterpolationMethod m) {
    return m == InterpolationMethod::Linear ? "linear" : "corrected";
}
const char* name(GradientMethod m) {
    return m == GradientMethod::GreenGauss ? "greenGauss" : "leastSquares";
}
const char* name(ConvectionMethod m) {
    return m == ConvectionMethod::Upwind ? "upwind" :
           m == ConvectionMethod::LinearUpwind ? "linearUpwind" : "central";
}
const char* name(DiffusionMethod m) {
    return m == DiffusionMethod::Orthogonal ? "orthogonal" :
           m == DiffusionMethod::Corrected ? "corrected" : "limitedCorrected";
}
const char* name(LinearSolverType type) {
    switch (type) {
    case LinearSolverType::ConjugateGradient: return "cg";
    case LinearSolverType::BiCGSTAB: return "bicgstab";
    case LinearSolverType::GMRES: return "gmres";
    case LinearSolverType::FGMRES: return "fgmres";
    }
    throw std::logic_error("invalid linear solver");
}
const char* name(PreconditionerType type) {
    switch (type) {
    case PreconditionerType::None: return "none";
    case PreconditionerType::IncompleteCholesky: return "icc";
    case PreconditionerType::Hypre: return "hypre";
    case PreconditionerType::GAMG: return "gamg";
    case PreconditionerType::BlockJacobi: return "blockJacobi";
    case PreconditionerType::ASM: return "asm";
    case PreconditionerType::Jacobi: return "jacobi";
    }
    throw std::logic_error("invalid preconditioner");
}

struct Report {
    const Case& problem;
    const CaseDefinition& def;
    std::ostringstream out;
    explicit Report(const Case& c) : problem(c), def(c.definition()) {
        out << std::setprecision(15) << std::boolalpha;
    }
    template<class T> void setting(const std::string& key, const T& value, const std::string& source) {
        out << "  " << key << " = " << value << "  [" << source << "]\n";
    }
    void paths() {
        Path path = def.root / "case.bs";
        std::map<std::string, size_t> lines;
        for (const auto& line : readConfigLines(path)) {
            auto key = line.tokens[0];
            lines[key] = line.number;
        }
        out << "\nCase\n";
        if (!def.restart.run.empty()) {
            setting("restart.run",def.restart.run,origin(path,lines["restart.run"]));
            setting("restart.mode",def.restart.checkpoint?"checkpoint":"snapshot",origin(path,lines["restart.mode"]));
            setting("restart.time",def.restart.time,origin(path,lines["restart.time"]));
            std::string fields;
            for (const auto& f:def.restart.fields) fields+=(fields.empty()?"":" ")+f;
            setting("restart.fields",fields.empty()?(def.restart.checkpoint?"all":"input"):fields,origin(path,lines["restart.fields"]));
        }
        setting("solver", def.solver, origin(path,lines["solver"]));
        setting("ghostLayers", def.ghost_layers, origin(path,lines["ghostLayers"]));
        for (const auto& pair : std::map<std::string,Path>{
            {"mesh",def.mesh_file},{"fields",def.fields_directory},{"physics",def.physics_file},
            {"control",def.control_file},{"output",def.output_file},{"methods",def.methods_file},
            {"solution",def.solution_file}})
            setting(pair.first, pair.second.string(), origin(path,lines[pair.first]));
    }
    void inputs(const Path& path) {
        for (const auto& line : readConfigLines(path)) {
            std::string value;
            for (std::size_t i=1; i<line.tokens.size(); ++i)
                value += (i == 1 ? "" : " ") + line.tokens[i];
            setting(line.tokens.front(),value,origin(path,line.number));
        }
    }
    void spatial(const std::string& base, const std::string& term, const OperatorOptions& options) {
        const auto& named = problem.read.methods().named;
        const auto key = term.empty() ? base : base + ".term." + term;
        const auto line = [&](const std::string& scope, const std::string& opt) -> size_t {
            const auto it = named.find(scope);
            if (it == named.end()) return 0;
            const auto found = it->second.lines.find(opt);
            return found == it->second.lines.end() ? 0 : found->second;
        };
        const auto emit = [&](std::string opt, auto value, std::string inherited = "") {
            std::string sourceName = inherited.empty() ? opt : inherited;
            size_t baseLine = line(base, sourceName);
            size_t overrideLine = term.empty() ? 0 : line(key,sourceName);
            std::string source = origin(def.methods_file,overrideLine ? overrideLine : baseLine);
            if (overrideLine) source += " overrides " + origin(def.methods_file,baseLine);
            if (!inherited.empty()) source += " via " + inherited;
            setting(key+"."+opt, name(value), source);
        };
        emit("interpolation",*options.interpolation);
        emit("gradient",*options.gradient);
        emit("convection",*options.convection);
        emit("diffusion",*options.diffusion);
        emit("coefficientInterpolation",options.coefficientInterpolation.value_or(*options.interpolation),
             options.coefficientInterpolation ? "" : "interpolation");
        emit("coefficientGradient",options.coefficientGradient.value_or(*options.gradient),
             options.coefficientGradient ? "" : "gradient");
    }
    void linear(const EquationControl& eq) {
        const auto& c = eq.linear;
        const auto& input = problem.read.solution();
        const auto emit = [&](std::string key, auto value) {
            const auto info = input.inspect("linearSolver." + eq.name + "." + key);
            setting("linearSolver." + eq.name + "." + key,value,origin(def.solution_file,info.line));
        };
        emit("method",name(c.solver));
        emit("preconditioner",name(c.preconditioner));
        emit("relativeTol",c.relative_tolerance);
        emit("absoluteTol",c.absolute_tolerance);
        emit("maxIterations",c.max_iterations);
        emit("warmStart",c.warm_start);
        emit("preconditionerRebuildInterval",c.preconditioner_rebuild_interval);
        emit("preconditionerReuseIterationGrowth",c.preconditioner_reuse_iteration_growth);
        emit("amgMaxLevels",c.amg_max_levels);
        emit("amgCoarseSize",c.amg_coarse_size);
        emit("amgSmoothingSteps",c.amg_smoothing_steps);
    }
    void parameters(const CaseReport& report) {
        for (const auto& [module, data] : report.modules) {
            out << "\nParameters " << module << '\n';
            for (const auto& spec : data.first.parameters) {
                const auto& input = spec.dictionary == ParameterDictionary::Physics ?
                    problem.read.physics() : problem.read.solution();
                const auto& parsed = valuesFor(data.second,spec.dictionary);
                auto source = origin(input.sourcePath(),input.inspect(spec.name).line);
                if (source == "default" && spec.default_factory)
                    source += " from " + spec.default_explanation;
                setting(std::string(dictionaryName(spec.dictionary))+"."+spec.name,
                        parsed.contains(spec.name) ? valueText(parsed.value(spec.name)) :
                        report.resolved.count(std::string(dictionaryName(spec.dictionary))+"."+spec.name)
                            ? report.resolved.at(std::string(dictionaryName(spec.dictionary))+"."+spec.name) : "unset",source);
            }
        }
        if (report.modules.empty()) {
            inputs(def.physics_file);
            inputs(def.solution_file);
        }
    }
};
} // namespace

void writeCaseReport(const Case& c, const CaseReport& report, const OutputPaths& paths, bool detailed) {
    Report r(c);
    const auto& clock = c.read.timeControl();
    const auto& methods = c.read.methods();
    r.out << "BabelSim Case Check\nSolver " << c.solver()
          << "\nMesh  cells=" << c.mesh().globalCellCount() << " faces=" << report.faces
          << " patches=" << c.mesh().patchCount() << "\nFields\n";
    for (const auto& field : report.fields)
        r.out << "  " << field.name << ' ' << field.type
              << (field.location == FieldLocation::Cell ? " cell" : " face") << " OK\n";
    r.out << "Time  " << detail::module_description::timeName(methods.time)
          << " start=" << clock.start_time << " end=" << clock.end_time << " dt=" << clock.delta_t << '\n';
    if (detailed) {
        r.paths();
        r.out<<"\nBoundary conditions\n";
        for (const auto& [key,type]:report.boundaries)
            r.setting(key,type,(r.def.fields_directory/(key.substr(0,key.find('.'))+".field")).string());
        r.out << "\nControl\n";
        r.inputs(r.def.control_file);
        if (c.restarting()) r.setting("startTime",clock.start_time,"restart overrides control.bs");
        r.parameters(report);
        for (const auto& [key,value]:report.resolved) r.setting(key,value,"solver-derived");
        r.out << "\nMethods\n";
        for (const auto& line : readConfigLines(r.def.methods_file))
            if (line.tokens[0] == "time" || line.tokens[0] == "strict")
                r.setting(line.tokens[0],line.tokens[1],origin(r.def.methods_file,line.number));
        for (const auto& [key, entry] : methods.named)
            if (key.rfind("operation.",0)==0) r.spatial(key,"",entry.options.resolved());
    }
    r.out << "Equations\n";
    for (const auto& [key, data] : report.equations) {
        r.out << "  " << key << " unknown=" << data.first << " OK\n";
        if (detailed) {
            r.spatial("equation."+key,"",data.second.spatial);
            for (const auto& [term,opts] : data.second.terms)
                if (methods.named.count("equation."+key+".term."+term))
                    r.spatial("equation."+key,term,opts);
            r.linear(data.second);
        }
    }
    r.out << "Output\n";
    if (detailed) {
        const auto& output=c.read.outputControl();
        r.inputs(r.def.output_file);
        std::map<std::string,size_t> lines;
        for(const auto& line:readConfigLines(r.def.output_file)) lines[line.tokens.front()]=line.number;
        if (report.run_override || !lines["run"])
            r.setting("run",output.run,report.run_override?"command line -run":"default");
        if (!lines["directory"]) r.setting("directory",output.directory.string(),"default");
        if (!lines["writeInterval"]) r.setting("writeInterval",output.write_interval,"default");
        if (!lines["checkpointInterval"]) r.setting("checkpointInterval","off","default");
        for(const auto& monitor:output.monitors) {
            const auto key="monitor."+monitor.name+".interval";
            if (!lines[key]) r.setting(key,monitor.interval,"default");
            if (!lines["monitor."+monitor.name+".patch"] && !monitor.patches.empty()) {
                std::string patches;
                for(const auto& patch:monitor.patches) patches+=(patches.empty()?"":" ")+patch;
                r.setting("monitor."+monitor.name+".patches",patches,"configured");
            }
        }
        for(const auto& patch:output.patches)
            for(const auto& field:output.boundary_fields)
                r.setting("boundaryOutput."+patch+"."+field,"enabled",origin(r.def.output_file,lines["boundaryFields"]));
    }
    r.out << "  series " << paths.series.string() << "\n  writeInterval " << c.read.outputControl().write_interval
          << "\n  selected";
    for (const auto& field : report.output) r.out << ' ' << field;
    r.out << "\nCase validation passed\n";
    std::cout << r.out.str();
}
} // namespace babelsim::io
