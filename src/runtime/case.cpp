#include "case_state.h"
#include "babelsim/numerics_io.h"
#include "io/distributed_mesh_reader.h"

#include <chrono>

namespace babelsim {
namespace {
RuntimeControl runtimeControl(const CaseDefinition& definition, const Methods& methods, const io::Restart& restart) {
    RuntimeControl result;
    result.methods = methods;
    result.time = readTimeControlFile(definition.control_file);
    if (restart.frame) result.time.start_time=restart.frame->time();
    if (restart.step && restart.method!=timeMethodName(methods.time))
        throw std::invalid_argument("checkpoint requires the original time method");
    result.validate();
    return result;
}

} // namespace

Case::Implementation::Implementation(const std::filesystem::path& directory,
                                     const std::string& run_name)
    : definition(readCase(directory)), output(readOutputControl(definition)),
      physics(definition.physics_file), solution(definition.solution_file),
      parallel(ParallelContext::active()),
      mesh(io::readDistributedMesh(definition.mesh_file, parallel, definition.ghost_layers)),
      paths(io::outputPaths(definition, output, run_name)),
      restart(definition,output,mesh),
      run_time(mesh, runtimeControl(definition, readMethodsFile(definition.methods_file),restart),
               parallel) {
    if (!run_name.empty()) { output.run=run_name; report.run_override=true; }
    if (restart.step) run_time.setTime(restart.frame->time(),restart.step,restart.dt);
}

void Case::Implementation::write(const std::filesystem::path& directory) {
    const auto start = std::chrono::steady_clock::now();
    const auto selected=selectedFields();
    if (!selected.scalars.empty() || !selected.vectors.empty() || !selected.tensors.empty())
        io::writeResult(directory, mesh, parallel, run_time.time(), selected);
    if (!output.boundary_fields.empty())
        io::writeBoundaries(directory,mesh,parallel,output,allFields());
    run_time.recordOutput(
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
}

void Case::Implementation::writeStep() {
    if (run_time.step() == last_written_step)
        return;
    write(paths.series / io::timeName(run_time.time()));
    last_written_step = run_time.step();
}

Case::Case(const std::filesystem::path& directory, const std::string& run_name)
    : load(*this), create(*this), fields(*this), read(*this), output(*this),
      m_implementation(std::make_unique<Implementation>(directory, run_name)) {}
Case::~Case() = default;

const std::string& Case::solver() const {
    return m_implementation->definition.solver;
}
const CaseDefinition& Case::definition() const {
    return m_implementation->definition;
}
const Mesh& Case::mesh() const {
    return m_implementation->mesh;
}
const Parameters& Case::Read::physics() const {
    return owner_.m_implementation->physics;
}
const Parameters& Case::Read::solution() const {
    return owner_.m_implementation->solution;
}
TimeMethod Case::Read::timeMethod(std::initializer_list<TimeMethod> supported) const {
    const auto selected = methods().time;
    if (std::find(supported.begin(), supported.end(), selected) == supported.end()) {
        std::string choices;
        for (auto method : supported)
            choices += std::string(" ") + timeMethodName(method);
        throw std::invalid_argument(owner_.definition().methods_file.string() + ": " +
            owner_.solver() + " does not support time " + timeMethodName(selected) +
            " (supported:" + choices + ")");
    }
    return selected;
}
const Methods& Case::Read::methods() const {
    return owner_.m_implementation->run_time.methods();
}
double Case::time() const {
    return m_implementation->run_time.time();
}
int Case::step() const {
    return m_implementation->run_time.step();
}

const TimeControl& Case::Read::timeControl() const {
    return owner_.m_implementation->run_time.timeControl();
}
const OutputControl& Case::Read::outputControl() const {
    return owner_.m_implementation->output;
}
void Case::setTime(double value, int step_value, double dt) {
    if (m_implementation->finished)
        throw std::logic_error("cannot change a finished case");
    m_implementation->requireReady();
    m_implementation->run_time.setTime(value, step_value, dt);
    for (const auto& field:m_implementation->fields)
        std::visit([&](const auto& f){ f->setBoundaryTime(value); },field.value);
}
void Case::Output::metric(const std::string& field,double value) {
    auto& state=*owner_.m_implementation;
    if (!state.output.monitors.empty()) state.metrics[field]=value;
}
void Case::Implementation::observe() {
    requireReady();
    if (output.monitors.empty() || last_monitored_step==run_time.step()) return;
    io::writeObservations(paths.series,mesh,parallel,output,allFields(),metrics,run_time.time(),run_time.step(),initialized_monitors);
    last_monitored_step=run_time.step();
}
namespace {
void requireCurrentStep(const Case& owner,const TimeStepper& clock) {
    if (&clock.owner()!=&owner || clock.pending() || clock.step()!=owner.step() || clock.value()!=owner.time())
        throw std::logic_error("output requires the current accepted time step");
}
}
void Case::Output::writeNow(const TimeStepper& clock) {
    requireCurrentStep(owner_,clock);
    writeNow();
}
void Case::Output::writeIfDue(const TimeStepper& clock) {
    requireCurrentStep(owner_,clock);
    auto& state=*owner_.m_implementation;
    if (clock.step() % state.output.write_interval == 0 || clock.finished()) writeNow();
    else {
        state.observe();
        state.checkpoint();
    }
}
void Case::Output::writeNow() {
    auto& state=*owner_.m_implementation;
    state.requireReady();
    if (state.clock && state.clock->pending()) throw std::logic_error("accept step before writing");
    state.observe();
    state.checkpoint();
    state.writeStep();
    state.write(state.paths.final);
}

void Case::finish() {
    Implementation& state = *m_implementation;
    if (state.finished)
        return;
    m_implementation->requireReady();
    if (state.clock && state.clock->pending()) throw std::logic_error("accept step before finishing");
    state.observe();
    state.checkpoint();
    state.writeStep();
    if (state.paths.final != state.paths.series / io::timeName(time()))
        state.write(state.paths.final);
    state.finished = true;
}

} // namespace babelsim
