#pragma once

#include "babelsim/case.h"
#include "io/restart.h"
#include "io/case_output.h"
#include "io/case_report.h"
#include "runtime/runtime.h"

#include <map>
#include <variant>

namespace babelsim {

// Control transfer at the end of real solver initialization. This also
// covers registered external solvers without a second validation program.
struct InitializationChecked {};
struct Case::Implementation {
    bool checking = false;
    bool show_config = false;
    io::CaseReport report;
    enum class FieldSource { File, Program };
    // A record owns one stable field and the metadata of that declaration.
    struct FieldRecord {
        std::string name;
        std::variant<std::shared_ptr<ScalarField>, std::shared_ptr<VectorField>,
                     std::shared_ptr<TensorField>>
            value;
        FieldSource source;
        bool output;
        std::string correction_source;

        FieldLocation location() const {
            return std::visit([](const auto& f) { return f->location(); }, value);
        }
    };
    struct EquationBinding {
        const void* field;
        bool vector;
        std::vector<std::string> terms;
    };
    std::map<std::string, EquationBinding> equation_bindings;
    std::map<std::string, ModuleDescription> modules;

    const ModuleDescription* prepared_solver = nullptr;
    ModuleParameters prepared_parameters;

    Implementation(const std::filesystem::path&, const std::string& run_name);
    void requireInitialization() const {
        if (started)
            throw std::logic_error("declarations are closed by finalizeInitialization()");
    }
    void requireReady() const {
        if (!started)
            throw std::logic_error(
                "call finalizeInitialization() before advancing time or writing results");
    }

    static bool listed(const std::vector<std::string>& names, const std::string& value) {
        return std::find(names.begin(), names.end(), value) != names.end();
    }
    FieldRecord* find(const std::string& name);
    template <class T>
    Field<T>& field(const std::string&, FieldLocation, FieldSource = FieldSource::File,
                    T initial = {});
    template <class T>
    Field<T>& existing(const std::string&, FieldLocation);
    void validateEquationBindings(const ModuleDescription&, const std::string&, const void*) const;
    void validateModules();
    void validateOutputFields();
    io::OutputFields selectedFields();
    io::OutputFields allFields() const;
    std::map<std::string,double> metrics;
    int last_monitored_step=-1;
    std::set<std::string> initialized_monitors;
    void observe();
    void write(const std::filesystem::path&);
    void writeStep();

    CaseDefinition definition;
    OutputControl output;
    Parameters physics;
    Parameters solution;
    ParallelContext parallel;
    Mesh mesh;
    std::vector<FieldRecord> fields;
    io::OutputPaths paths;
    // 后构造先析构：执行对象/历史场先于源场，源场先于 Mesh 销毁。
    io::Restart restart;
    time::Clock* clock=nullptr;
    void restoreState();
    void checkpoint();
    int last_checkpoint=-1;
    RunTime run_time;
    int last_written_step = -1;
    bool started = false;
    bool finished = false;
};

} // namespace babelsim
