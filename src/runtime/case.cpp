#include "case_state.h"
#include "babelsim/numerics_io.h"
#include "io/distributed_mesh_reader.h"

#include <chrono>

namespace babelsim {
namespace {
RuntimeControl runtimeControl(const CaseDefinition& definition, const Methods& methods) {
    RuntimeControl result;
    result.methods = methods;
    result.time = readTimeControlFile(definition.control_file);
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
      run_time(mesh, runtimeControl(definition, readMethodsFile(definition.methods_file)),
               parallel) {}

void Case::Implementation::write(const std::filesystem::path& directory) {
    const auto start = std::chrono::steady_clock::now();
    io::writeResult(directory, mesh, parallel, run_time.time(), selectedFields());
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
    : load(*this), create(*this), fields(*this), read(*this),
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
const Methods& Case::Read::methods() const {
    return owner_.m_implementation->run_time.methods();
}
double Case::time() const {
    return m_implementation->run_time.time();
}
int Case::step() const {
    return m_implementation->run_time.step();
}

int readWriteInterval(const Case& problem) {
    return problem.read.outputControl().write_interval;
}
void write(Case& problem, double value, int step) {
    problem.setTime(value, step, problem.read.timeControl().delta_t);
    problem.write();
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
}
void Case::write() {
    m_implementation->requireReady();
    m_implementation->writeStep();
    // Explicit writes update both the time series and the latest written snapshot.
    // This does not mark the physical calculation converged or complete.
    m_implementation->write(m_implementation->paths.final);
}

void Case::finish() {
    Implementation& state = *m_implementation;
    if (state.finished)
        return;
    m_implementation->requireReady();
    state.writeStep();
    if (state.paths.final != state.paths.series / io::timeName(time()))
        state.write(state.paths.final);
    state.finished = true;
}

} // namespace babelsim
