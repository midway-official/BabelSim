#include "recording_backend.h"
#include "internal/compute_backend.h"
#include "parallel/parallel.h"

#include <algorithm>
#include <memory>

using namespace babelsim;

namespace {

class RecordingBackend final : public detail::ComputeBackend, public RecordingStats {
  public:
    void synchronize(const ScalarField&) override { ++synchronizations; }
    void synchronize(const VectorField&) override { ++synchronizations; }
    void synchronize(const TensorField&) override { ++synchronizations; }

    void sum(const double* local, double* global, int count) const override {
        std::copy_n(local, count, global);
    }

    void maximum(const double* local, double* global, int count) const override {
        std::copy_n(local, count, global);
    }

    bool all(bool local_condition) const override { return local_condition; }

    SolveResult solve(const ScalarDiscreteEquation& equation, ScalarField&,
                      const LinearSolverConfig& config) override {
        equation.validateStorage();
        selected = config;
        ++configured_solves;
        ++scalar_solves;
        return {SolveStatus::Converged, 0, 0.0, 0.0, 0.0};
    }

    std::array<SolveResult, 3> solve(const VectorDiscreteEquation& equation, VectorField&,
                                     const LinearSolverConfig& config) override {
        equation.validateStorage();
        selected = config;
        ++configured_solves;
        ++vector_solves;
        const SolveResult result{SolveStatus::Converged, 0, 0.0, 0.0, 0.0};
        return {result, result, result};
    }
};

} // namespace

RecordingStats* recording = nullptr;

// 计算后端只有一个替换点：实现 makeComputeBackend() 即可整体换掉默认的 PETSc
// 装配与求解实现。本测试安装记录型后端，验证 equ:: 与 math:: 只通过 ComputeBackend
// 契约访问后端，而不依赖任何具体矩阵或通信实现。
namespace babelsim::detail {
std::unique_ptr<ComputeBackend> makeComputeBackend(const Mesh&, ParallelContext) {
    auto backend = std::make_unique<RecordingBackend>();
    recording = backend.get();
    return backend;
}
} // namespace babelsim::detail
