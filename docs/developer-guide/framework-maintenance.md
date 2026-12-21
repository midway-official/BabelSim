# 框架源码阅读与修改

[开发指南](README.md) · [架构边界](architecture.md) · [验证入口](verification.md)

本文面向掌握 C++17、MPI 和基本数值方法、准备修改 `src/physics` 以外实现的开发者。
先沿一条真实调用链阅读，再进入具体算法。普通函数和数据结构应足以说明流程；
不要为了缩短代码增加运行时注册器、表达式解释器或多层策略类。

## 从一条方程走到结果

以标量扩散方程为例：

1. [application.cpp](../../src/runtime/application.cpp) 管理应用入口和 MPI 会话，选择已注册的求解器。
2. [case.cpp](../../src/runtime/case.cpp) 协调 IO 解析、网格与场的所有权，[case_validation.cpp](../../src/runtime/case_validation.cpp) 完成初始化检查。
3. [equation_terms.cpp](../../src/discretization/equation_terms.cpp) 将 `equ::ddt`、对流和源项立即加入 `DiscreteEquation`，[diffusion.cpp](../../src/discretization/diffusion.cpp) 负责扩散项及冻结通量。
4. [petsc_backend.cpp](../../src/backend/petsc_backend.cpp) 根据方程身份取得长期存在的线性系统，处理同步、装配和求解。
5. [petsc_assembly_plan.cpp](../../src/backend/petsc_assembly_plan.cpp) 把面系数映射到预先确定的 COO 位置；[petsc_index_map.cpp](../../src/backend/petsc_index_map.cpp) 负责局部网格编号到 PETSc 自由度编号的转换。
6. [petsc_linear_system.cpp](../../src/backend/petsc_linear_system.cpp) 更新矩阵与右端、控制预条件器复用、求解并检查真实残差。
7. 求解值回到原来绑定的场。显式场运算经 [fvm_execution.cpp](../../src/discretization/fvm_execution.cpp) 校验输入并同步；[operators.cpp](../../src/discretization/operators.cpp) 计算已知场的面值和通量，[gradients.cpp](../../src/discretization/gradients.cpp) 重建梯度，[equation_assembly.cpp](../../src/discretization/equation_assembly.cpp) 把隐式项加入矩阵系数和右端。

`Equation<T>` 的模板实现留在职责明确的 `.cpp` 中，分别为 `double` 和 `Vec3` 显式实例化。
`if constexpr` 在编译时选择标量或向量分支。私有 [equation_state.h](../../src/discretization/equation_state.h)
共享 `Storage` 与内部访问约定，公开接口仅依赖场、控制和求解状态。

## 修改应落在哪里

| 要修改的内容 | 首先阅读 | 需要保留的约定 |
| --- | --- | --- |
| 几何与连接 | [mesh.cpp](../../src/core/mesh.cpp)、[mesh_validation.cpp](../../src/core/mesh_validation.cpp)、[mesh_access.h](../../src/internal/mesh_access.h) | 面方向、owner/neighbour、体积及局部/全局编号；构造和校验各有独立入口 |
| 梯度、插值、显式对流/扩散 | [gradients.cpp](../../src/discretization/gradients.cpp)、[operators.cpp](../../src/discretization/operators.cpp) | 共享面的符号、边界贡献、显式修正 |
| 隐式对流/扩散/时间项 | [equation_assembly.cpp](../../src/discretization/equation_assembly.cpp) | 更新积分矩阵系数；保持单元和面的遍历顺序 |
| 方程状态与求解 | [equation.cpp](../../src/discretization/equation.cpp) | 未知场身份、控制、reset/copy 与后端求解 |
| 方程项、代数与冻结通量 | [equation_terms.cpp](../../src/discretization/equation_terms.cpp)、[equation_algebra.cpp](../../src/discretization/equation_algebra.cpp)、[diffusion.cpp](../../src/discretization/diffusion.cpp) | 体积分量、松弛/参考约束、冻结通量和时间历史 |
| `math` 执行及全局统计 | [fvm_execution.cpp](../../src/discretization/fvm_execution.cpp)、[field_math.cpp](../../src/discretization/field_math.cpp)、[diagnostics.cpp](../../src/discretization/diagnostics.cpp) | 输入输出位置、同步顺序、只归约 owned 数据 |
| 后端执行契约 | [compute_backend.h](../../src/internal/compute_backend.h) | 整场调用粒度、const 输入同步、批量归约、后端可替换 |
| MPI 基本归约 | [parallel_context.cpp](../../src/parallel/parallel_context.cpp) | communicator、所有 rank 的 collective 顺序 |
| 分区读取与分发 | [distributed_mesh_reader.h](../../src/io/distributed_mesh_reader.h)、[distributed_mesh.cpp](../../src/parallel/distributed_mesh.cpp) | IO 在 root 上读取全局网格，Backend 执行分区打包、分发和集体错误传播 |
| 图划分策略 | [mesh_partition.cpp](../../src/parallel/mesh_partition.cpp) | 图邻接与负载指标；不能改变几何定义 |
| 重复 halo 交换 | [halo_exchange.cpp](../../src/parallel/halo_exchange.cpp) | 已建计划、缓冲复用、begin/finish 对应关系 |
| 线性求解性能 | [petsc_linear_system.cpp](../../src/backend/petsc_linear_system.cpp) | 当前矩阵与复用 PC 分离；真实残差决定接受 |
| 数值配置解析 | [numerics_reader.cpp](../../src/io/numerics_reader.cpp)、[equation_control_reader.cpp](../../src/io/equation_control_reader.cpp)、[config.cpp](../../src/io/config.cpp) | 完整校验、清晰错误位置、命名选项优先级 |
| 模块声明与校验 | [model_description.cpp](../../src/io/model_description.cpp) | 注册、类型/范围/关系校验及参数读取 |
| 模块描述输出与教程生成 | [model_description_output.cpp](../../src/io/model_description_output.cpp)、[case_template.cpp](../../src/io/case_template.cpp) | Markdown/JSON 和配置模板使用同一声明；失败时只回收本次新建的教程目录 |
| 时钟与物理时间步接受/回滚 | [time_step.cpp](../../src/runtime/time_step.cpp) | 时间推进、历史快照和待决步状态一致，Case 接收明确的时间值 |
| 结果读写 | [case_output.cpp](../../src/io/case_output.cpp)、[result_reader.cpp](../../src/io/result_reader.cpp)、[parallel_writer.cpp](../../src/io/parallel_writer.cpp)、[postprocess.cpp](../../src/io/postprocess.cpp) | 全局 ID、分区元数据、owned 输出 |
| 性能聚合和报告 | [performance.cpp](../../src/runtime/performance.cpp)、[performance_writer.cpp](../../src/io/performance_writer.cpp)、[performance_fields.h](../../src/internal/performance_fields.h) | Runtime 聚合纯数据，IO 渲染，计数字段共用一份成员表 |

## 数学符号与存储

`DiscreteEquation` 保存的是积分方程 `A*x = b`。`diagonal`、`source` 按单元索引，
`upper`、`lower` 按面索引。内部面 `f` 的 owner 为 `o`、neighbour 为 `n` 时：

```text
(A*x)[o] += upper[f] * x[n]
(A*x)[n] += lower[f] * x[o]
```

一个 rank 可以读取 ghost 值，但只更新属于自己的矩阵行。`owner/neighbour` 表示几何方向，
`owned/ghost` 表示进程归属，两组概念不同。边界面的 neighbour 是 `invalid_index`。

底层 `addDiffusion` 装配 `-div(k grad(x))`；公开 `equ::laplacian` 表示
`+div(k grad(x))`，因此加入矩阵时乘 `-factor`。不能按函数名字猜符号。
`equ::source`、`reaction`、时间项会乘体积；`addRhs`、`addDiagonal` 接收已积分的量。

时间项采用 `V * capacity * (a0*x - a1*previous - a2*older)`：`a0` 进入对角，
已知时间层进入右端。BDF2 中 `a2` 为负；步长比和初始 Euler 步由既有时间契约决定。
装配函数只读历史，不能推进或覆盖历史场。

标量扩散装配冻结系数、边界、旧场及其非正交重构所用的梯度。`faceFlux` 用新解计算
正交部分，并从装配快照恢复受限制的显式修正。重复压力扩散求解保存与最近右端一致的显式修正。
方程复制共享不可变快照；方程相加先复制贡献列表，以支持自加而不使迭代器失效。

[operator_support.h](../../src/discretization/operator_support.h) 只保存显式计算和隐式装配真正共用的面采样规则及类型对应关系。
它不创建运行域，也不发起通信。标量和向量的最小二乘梯度共享网格权重和分解。
当固定值边界需要不同的镜像点时，[gradients.cpp](../../src/discretization/gradients.cpp) 按场的当前约束重建该单元的模板。
常系数和场系数时间项共用 `assembleTime`，装配时检查容量与存储，权重来自公开 `time::weights`。
显式 BDF2 要求提供旧两层场，`HistoryGroup::addHistory` 创建的历史检查方程未知场与登记原场的身份。

## 初始化和校验的阅读顺序

`Case::finalizeInitialization()` 先调用 `validateModules()`，随后检查配置是否全部消费，最后关闭声明阶段。
模块校验依次检查实际场的类型/位置及边界能力、初始化来源、方程未知量和离散项绑定。
这些步骤位于 [case_validation.cpp](../../src/runtime/case_validation.cpp)。
每个 `FieldRecord` 拥有一个类型明确的场指针，并保存字段名、`FieldSource::File/Program`、输出选择与修正源。
单个注册表维护所有权与元数据，扩容时场对象地址稳定。

应用的 `prepareSolver` 将预检解析结果保存在 Case 中，同一描述的首次 `read.parameters` 直接取得该结果。
独立参数读取保留解析和兼容性校验。配置消费校验、字段声明关闭与失败后重试由 Runtime 管理，
格式解析和字段文件预检由 IO 实现。

`Mesh::validate()` 按存储长度、单元连接、面连接、单元闭合、patch 分配、owned 映射的顺序检查。
前面的长度/编号检查通过后，后面的几何检查才能安全访问数组。每一步是普通函数，
错误信息和检查顺序均保留；修改校验时要说明其失败是否会在所有 MPI rank 上一致传播。

## MPI 数据流和缓存

`distributed_mesh.cpp` 中 `PackedPartition` 的计数槽有名称，打包和解包必须遵守相同顺序。
拓扑数组依次包含面顶点偏移、顶点 ID、owner/neighbour/patch、面 ID/rank、单元 ID/rank/depth。
修改协议时必须同时检查两端，以及 `collectiveMeshError` 的调用位置，避免单 rank 抛错后其余 rank 卡住。

`HaloExchange` 构造阶段发送需要的全局 ID，并将收到的请求转换为本地索引。
计划的 `receive_counts` 是本 rank 向邻居请求的实体数；`send_counts` 是邻居向本 rank 请求的实体数。
稳态交换阶段只做打包、非阻塞通信、等待和解包。分量布局与缓冲区可复用；
标量、向量、张量分别使用 1、3、9 个连续 double。
不要把全局 ID 查找、全局网格遍历或重复分配移回交换热循环。

`QuotaBalance::apply()` 按边界登记、候选队列、直接迁移、跨分区路径迁移阅读。
`Candidate` 的字段明确给出切边变化、全局 ID、本地单元、目标分区和候选版本；
比较顺序决定相同代价下的稳定选择，不能随意更改。`m_versions` 用于淘汰陈旧队列项，
`m_connectivity_revision` 与 `m_partition_revision` 用于使连通性判断缓存失效。
`canRemoveWithoutDisconnecting()` 的 64 次访问预算只用于证明一次删除安全；没有证明时返回 false，
这个预算不限制 stencil 或 halo 深度。

PETSc 稀疏模式、矩阵数值和预条件器是三个不同层次。
网格/编号/隐式 stencil 决定模式；当前系数决定矩阵；PC 可以在既有预算内复用，
但残差始终针对当前 `b-A*x`。结构拆分不能放宽容差、减少迭代工作或改变复用策略来补偿性能。

`PetscLinearSystem::solveRhs()` 先设置右端和初值，再建立原始残差尺度，最后决定是否需要 Krylov 求解或 PC 重建。
`initialResidualNorm()` 保留暖启动时两次范数的批量归约；`solveWithTrueResidual()` 负责一次 PC 尝试，
最多执行三次 Krylov 求解，并共享同一个最大迭代预算。若复用的 PC 失败，外层最多再尝试一次，
恢复原始初值和接受阈值。这两个循环分别解决真实残差不足和陈旧 PC 失败，不能混成一个重试计数。

## 代码写法

- 一条语句表达一个动作。校验、同步、局部计算、结果同步之间保留清晰边界。
- 用 `field`、`equation_state`、`face_diffusivity` 等名字说明角色；局部数学公式可用 `a0/a1/a2`，并解释公式。
- 同一数学规则的标量/向量分量可以共用小函数；不同同步需求不能用复杂通用回调掩盖。
- 注释解释符号、所有权、冻结状态和复用条件，避免逐行翻译 C++。
- 添加全局指标时更新 `performance_fields.h` 的成员表，聚合与 JSON 渲染共用它，仍执行一次批量 MPI 归约。
- `src/.clang-format` 固定四空格、100 列、不重排 include。使用 clang-format 14；只格式化本次修改范围。

对框架做一次完整格式检查时可使用：

```bash
find src -path src/physics -prune -o \( -name '*.cpp' -o -name '*.h' \) -print0 \
  | xargs -0 clang-format --dry-run --Werror
```

格式化只是阅读辅助。拆职责、去掉重复的数值规则、保留可定位的失败状态才是维护工作的核心。

## 验证修改

先执行 `make test-architecture`，再按[验证指南](verification.md)选择测试。
跨离散/MPI/后端的修改至少覆盖单元测试、`test-mpi`、`petsc-check` 和相关模型工作流。
`test-full` 包含 `test-backend`、`test-descriptions` 和 `test-piso-coupling`，并按组顺序执行完整矩阵。

性能对照保留修改前后程序，使用相同编译参数、输入、rank 绑定和数值设置，交替重复运行。
同时比对最终场、接受步数、线性迭代与真实残差。编译通过、数值测试通过、性能通过分别记录。
短算例只能反映对应路径，不能据此声称任意规模、任意机器都无性能损失。
