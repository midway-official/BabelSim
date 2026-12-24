# 01 架构与维护边界

[开发指南](README.md) · 下一章：[公开 C++ 接口](public-api.md)

## 八层职责

```mermaid
flowchart TB
    Physics[Physics] --> Frontend[Frontend]
    Frontend --> Discretization[Discretization]
    Discretization --> Contract[ComputeBackend]
    Backend[Backend] -. implements .-> Contract
    Runtime[Runtime] --> Discretization
    Runtime --> Contract
    Runtime --> IO[IO]
    Runtime --> Backend
    IO --> Backend
    Frontend --> Core[Core]
    Backend --> Core
    IO --> Core
```

| 层 | 源码入口 | 职责 |
| --- | --- | --- |
| Physics | [src/physics](../../src/physics/) | 物理模型、计算顺序、耦合循环与物理收敛条件 |
| Frontend | [math.h](../../include/babelsim/math.h)、[equ.h](../../include/babelsim/equ.h)、[solver.h](../../include/babelsim/solver.h) | 数学运算和过程式方程表达、诊断值与求解状态 |
| Discretization | [src/discretization](../../src/discretization/) | 局部场计算、积分离散系数与冻结通量 |
| ComputeBackend | [compute_backend.h](../../src/internal/compute_backend.h)、[discrete_equation.h](../../src/internal/discrete_equation.h) | 整场同步、批量归约和标量/向量线性求解契约 |
| Backend | [src/backend](../../src/backend/)、[src/parallel](../../src/parallel/) | 通信、分区、halo、矩阵映射、线性求解与预条件器复用 |
| Runtime | [src/runtime](../../src/runtime/)、[case.h](../../include/babelsim/case.h)、[application.h](../../include/babelsim/application.h) | 对象生命周期、活动执行环境、时间状态、应用会话和性能聚合 |
| IO | [src/io](../../src/io/) | 输入解析、结果输出、算例报告/监控/性能报告渲染及后处理 |
| Core | [src/core](../../src/core/)、[src/geometry](../../src/geometry/)、[mesh.h](../../include/babelsim/mesh.h)、[field.h](../../include/babelsim/field.h)、[vector.h](../../include/babelsim/vector.h) | 网格、场、向量/张量及求解控制等基础数据结构和校验 |

Frontend 的声明安装在 `include/babelsim`，数学实现集中于 Discretization。ComputeBackend 是框架内部接口，后端替换通过构建选择实现。Backend 的通信和线性代数实现分别位于 `src/parallel` 与 `src/backend`。图中实线表示调用或对象管理关系，虚线表示接口实现。

## 公开接口的边界

Physics 和外部求解器使用 `include/babelsim`。它们不访问 `src/internal`、PETSc/MPI/Eigen 头、CSR 布局、Field 原始数组或另一求解器的私有实现。同步、分区及稀疏格式由内部执行层处理。外部源文件可用普通 g++ 只加 `-Iinclude` 编译，链接阶段使用匹配的 MPI 与 PETSc 库。

Runtime 协调初始化，IO 解析字典并返回类型化值，公开 math/equ 接收 `OperatorOptions` / `EquationControl`。求解器从 `problem.read` 读取实际使用的设置，`finalizeInitialization()` 统一检查字段、方程、边界和未消费配置。`-check` 与 `-show-config` 复用这条初始化路径，不需要单独的求解器描述文件。

`runtime.h`、`parallel.h`、`mpi_support.h`、`parallel_writer.h`、`operators.h` 与 `discrete_equation.h` 位于 `src` 内部目录。公开头的项目依赖全部位于安装的 include 目录。

ComputeBackend 的一次虚调用对应整场同步、批量归约或一个线性方程。单元和面循环留在 Discretization。`synchronize(const Field&)` 刷新 ghost 缓存，所有 rank 按相同场顺序参与 collective。`synchronizeUpdated` 用于所有 rank 均完成 owned 值更新的路径。Eigen 用于局部最小二乘梯度。

`COMPUTE_BACKEND_SOURCES` 选择提供 `makeComputeBackend` 的实现。`make test-backend` 使用 RecordingBackend 和不存在的 `PETSC_DIR` 构建并运行正式 `babelsim-solve`，验证替换契约。生产数值验收使用 PETSc 后端。替换线性求解实现时，应用会话、网格分区和分区写出共用 MPI 环境。

## Runtime、IO 与离散文件职责

| 文件 | 负责内容 |
| --- | --- |
| [solver_arguments.cpp](../../src/io/solver_arguments.cpp) | 解析求解程序的命令行参数，交给 Runtime 选择模块与管理会话 |
| [distributed_mesh_reader.h](../../src/io/distributed_mesh_reader.h)、[distributed_mesh.cpp](../../src/parallel/distributed_mesh.cpp) | IO 提供网格读取函数，Backend 在根进程上调用并分发分区和错误 |
| [runtime/case.cpp](../../src/runtime/case.cpp) | Case 构造、环境关联、时间与写出生命周期 |
| [case_fields.cpp](../../src/runtime/case_fields.cpp) | 场注册、加载/创建/查找、输出选择和修正源 |
| [case_equations.cpp](../../src/runtime/case_equations.cpp) | 方程名称、未知场身份和离散项绑定 |
| [case_validation.cpp](../../src/runtime/case_validation.cpp) | 初始化完整性、模块约束和配置消费校验 |
| [case_state.h](../../src/runtime/case_state.h) | Case 私有所有权记录和生命周期状态 |
| [equation_control_reader.cpp](../../src/io/equation_control_reader.cpp) | 将 Methods/Parameters 转为 EquationControl |
| [case_output.cpp](../../src/io/case_output.cpp) | 输出路径、时间名、分区数量预检和结果写出 |
| [runtime/performance.cpp](../../src/runtime/performance.cpp) | 一次批量 collective 聚合性能计数 |
| [performance_writer.cpp](../../src/io/performance_writer.cpp) | 将纯数据快照序列化为性能 JSON |
| [runtime/monitor.cpp](../../src/runtime/monitor.cpp)、[io/monitor.cpp](../../src/io/monitor.cpp) | 前者管理报告节奏、计时和主 rank 选择，后者渲染观测值 |
| [runtime/time_step.cpp](../../src/runtime/time_step.cpp) | 时间步接受、历史和显式回滚状态 |
| [equation.cpp](../../src/discretization/equation.cpp) | 方程状态、控制、重置、复制与求解 |
| [equation_terms.cpp](../../src/discretization/equation_terms.cpp) | 对流、反应、源项和时间项入口 |
| [equation_algebra.cpp](../../src/discretization/equation_algebra.cpp) | 积分系数代数、矩阵作用、残差、松弛与参考约束 |
| [diffusion.cpp](../../src/discretization/diffusion.cpp) | 扩散装配快照与冻结通量恢复 |
| [diagnostics.cpp](../../src/discretization/diagnostics.cpp) | 相对范数、通量平衡和 Courant 数 |

## 所有权与生命周期

Case 拥有 Mesh 和命名场。每个 FieldRecord 保存名称、类型明确的 owning pointer、初始化来源、输出选择和修正源，注册表扩容保持场地址稳定。`problem.load`、`problem.create`、`problem.fields` 分别负责加载、创建、查找，统一返回场引用。修正场通过 `problem.create.correctionField` 创建并归 Case 管理。同名 create 会报告重复初始化。配置访问集中在 `problem.read`。Equation 绑定确定的未知场并拥有独立装配状态。`HistoryGroup::addHistory` 创建的历史绑定登记时的原场，独立创建的 History 可保存布局兼容的快照。

初始化按依赖排列：读取求解器实际需要的参数 → 加载/创建场 → 绑定方程与离散项 → 计算物理初值并构造模型 → 用 `problem.timeStepper()` 登记时间历史和回滚状态 → `problem.finalizeInitialization()` → 主循环。该入口检查配置消费、字段及方程绑定、类型/位置、初始化来源和边界能力，成功后关闭资源声明。它不推进时间或求解，主循环显式调用 `advance()` 或使用 `beginStep()` 事务。

RunTime 在字段与 Mesh 之前析构，保证后端和工作区销毁时依赖仍有效。Equation、History 和临时 Field 应在其 Case/网格仍有效时销毁。同一求解线程支持一个活动 RunTime，多算例可采用顺序生命周期。应用协调 MPI 会话，PETSc 结束回调在 BabelSim 拥有其初始化时登记。

## 线性系统生命周期

每个长期存在的方程使用对应后端线性系统。第一次需要时建立稀疏模式，随后根据装配更新矩阵和 RHS，支持矩阵不变时仅更新 RHS。Equation 在循环外创建、在循环内 reset，便于保留布局与分配。

预条件器可以跨矩阵版本复用，矩阵 A 保持当前版本。求解后验证当前 A 的真实残差。周期、累积工作、迭代增长和失败重试控制复用预算。PETSc 的 Mat/Vec/KSP/PC 类型封装在 Backend 内部。

## 算法职责

SIMPLE、transientSimple、PISO 分别拥有自己的循环和接受判断。Rhie–Chow、压力校正与流动特有步骤留在对应 Physics 中。RANS 模型分别管理输运量、历史和闭合，通过模型接口向流动算法提供有效黏度等信息。

Runtime 不猜 PDE、不判断工程物理收敛、不打印具体算法进度。diagnostics 只观察，monitor 只报告；收敛布尔值与结构化 SolverResult 由 Physics 明确计算。字段选择与 write 只负责输出，不代表物理任务完成。

## 维护要求

修改公开接口时检查所有正式求解器、RANS 和外部示例；修改离散或后端时保持积分量、方向和冻结装配契约；修改并行时检查 owned/ghost、跨分区面和全局归约。`make test-architecture` 按实际 include 闭包检查这些边界，详细测试矩阵见[验证指南](verification.md)。

维护底层实现时，参见[框架源码阅读与修改](framework-maintenance.md)，其中给出了装配到 PETSc 的调用链、MPI 分发与 halo 的职责，以及积分系数和冻结通量的约定。
