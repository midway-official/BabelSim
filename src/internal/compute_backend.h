#pragma once

#include "internal/discrete_equation.h"
#include "babelsim/field.h"
#include "babelsim/solver_control.h"

#include <array>
#include <memory>

namespace babelsim {
struct ParallelContext;

namespace detail {

// 数值前端与计算后端之间的唯一执行契约。调用粒度是一整个同步、归约或线性方程，
// 不进入 cell/face 热循环；因此可以替换 MPI/线性代数实现而不改变 FVM 数值代码。
class ComputeBackend {
public:
    virtual ~ComputeBackend() = default;

    // Collective on the backend communicator. All ranks call in the same
    // field order, even when only one rank modified owned values.
    virtual void synchronize(const ScalarField& field) = 0;
    virtual void synchronize(const VectorField& field) = 0;
    virtual void synchronize(const TensorField& field) = 0;

    // Every rank has just written owned values as part of the same operation.
    // The backend may exchange directly, without checking cache validity.
    virtual void synchronizeUpdated(ScalarField& field) { synchronize(field); }
    virtual void synchronizeUpdated(VectorField& field) { synchronize(field); }
    virtual void synchronizeUpdated(TensorField& field) { synchronize(field); }

    virtual void sum(const double* local, double* global, int count) const = 0;
    virtual void maximum(const double* local, double* global, int count) const = 0;
    virtual bool all(bool local_condition) const = 0;
    virtual SolveResult solve(const ScalarDiscreteEquation&, ScalarField&,
                              const LinearSolverConfig&) = 0;
    virtual std::array<SolveResult, 3> solve(const VectorDiscreteEquation&, VectorField&,
                                             const LinearSolverConfig&) = 0;
    // 可替换后端不实现观测时返回空快照，避免性能观测扩展破坏既有后端契约。
    virtual PerformanceCounters performance() const {
        return {};
    }
};

// 默认实现由一个独立翻译单元提供。构建时替换该实现即可更换计算后端，
// RunTime、FVM 和 Physics 均不需要修改。
std::unique_ptr<ComputeBackend> makeComputeBackend(const Mesh& mesh, ParallelContext parallel);

} // detail 命名空间
} // babelsim 命名空间
