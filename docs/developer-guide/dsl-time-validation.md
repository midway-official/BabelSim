# 模块描述、时间工具与初始化接口验证记录（2026-10-12）

[开发指南](README.md) · [模块描述](module-descriptions.md) · [时间推进](time-integration.md)

本次实现统一模块描述、公共时间权重、关联历史、预测及可选接受/回滚。语义 DSL 便利接口未纳入本次改动。离散装配、PETSc 后端、MPI、网格及几何数值实现未修改。

以下先记录模块描述与时间工具的第一轮交付；末尾记录以 `b40fc38` 为基线的初始化接口续轮。当前代码量和本轮性能对照以续轮数据为准。

## 源码审查与精简

- 物性及数值控制的默认值、范围和说明集中到模块描述；算法只取得类型化值。
- 热传导与输运复用公共预测；PISO 时间通量算法保留在物理层，仅取得公共权重。
- 删除 RANS 的 `saveOld` 及模型各自保存历史的重复路径，统一 `registerTimeState` 登记和组保存。
- RANS 参数解析结果只在构造期间保留；删除初始化后的冗余参数存储。
- 历史组直接读取元数据，逐步检查不再通过 `std::function` 调用；异构保存只保留一次类型擦除回调。
- 删除湍流模型名称规范化和历史别名、边界条件历史别名、重复枚举判断与未用头文件；描述初始化不再构造多余的临时 vector。
- 修正跨翻译单元描述初始化、多行注释/Markdown 输出、数据文件名等于字段关键字的预检，以及求解器/模型注册同名歧义。
- `src` 的 41 个 `.cpp` 均纳入构建，未发现未收录的实现文件。没有为了减少行数删除仍有计算职责的代码。

## 代码量

口径：只统计 `src` 下的 `.cpp` 和 `.h`，排除 `src/physics`，不计 `include`、测试、文档、依赖和构建产物。代码行指去掉 C++ 注释后仍含非空内容的行，包含预处理和字符串字面量；含代码的行内注释仍归入代码行。

比较基线为 `622f6d9016c3ac52f025f59bb11a8397c0435918`。

| 指标 | 改动前 | 改动后 | 差值 |
| --- | ---: | ---: | ---: |
| 文件数 | 39 | 41 | +2 |
| 总行数 | 9,168 | 9,902 | +734 |
| 代码行 | 8,325 | 9,039 | +714 |
| 空行 | 664 | 678 | +14 |
| 纯注释行 | 179 | 185 | +6 |

该历史轮次新增的两个实现文件为 `src/io/model_description.cpp` 和 `src/io/time_step.cpp`。后者在八层架构整理后迁至 `src/runtime/time_step.cpp`。新增框架能力超过该轮精简的减少量，因此表中总体代码量增加。

| 目录 | 文件数 | 总行数 | 代码行 |
| --- | ---: | ---: | ---: |
| src/apps | 2 | 13 | 11 |
| src/backend | 6 | 1,198 | 1,033 |
| src/core | 1 | 789 | 729 |
| src/discretization | 4 | 2,670 | 2,506 |
| src/geometry | 1 | 54 | 43 |
| src/internal | 10 | 403 | 313 |
| src/io | 11 | 2,778 | 2,591 |
| src/parallel | 3 | 1,382 | 1,255 |
| src/runtime | 3 | 615 | 558 |

## 已完成的验证

- `make all test`：重建框架、程序与测试，27 个基础测试通过；架构检查覆盖 85 个源文件/头文件。
- `test-descriptions`：8 个内置描述、类型/范围/依赖默认值、前端检查、JSON/Markdown、模板生成与拒绝覆盖通过；历史别名拒绝、关键字数据文件名、多行描述回归通过。
- `test-workflow`：heat/transport/coupled、1/2/4 进程、物理时间与失败路径通过。
- `test-piso-coupling`：拒绝仅连续性收敛但动量未满足的结果、校正策略与 1/2/4 进程通过。
- `test-rans`：发布方程独立对照、SA/kOmega/kEpsilon 的 Euler/BDF2 时间阶、SIMPLE/PISO 并行与拒绝路径通过。
- `test-scalar-time`：生产标量 BDF2、末步截断与 1/2/4 进程通过，网格固定下时间误差比约 4。
- `test-external`：仓库外公开接口、私有 SIMPLE 重建、13 个负面 API 检查、7 个应用失败路径与无 MPI 字段读取通过。
- 文档示例完整运行：18 次教程主运行、复制出的独立 SDK、双标量事务、注册共存、Euler/BDF2 对照、重启和后处理检查通过。
- 额外通过公开接口构造同名 solver/model 注册，工具命令明确拒绝。
- `git diff --check` 通过；受保护数值目录及 `equ.h` 与基线无差异。

这些检查使用现有 PETSc/METIS 安装，未执行依赖源码的全新构建。时间阶、并行一致性和接口回归不等于新的空间精度或工程物理认证。

## 默认推进性能对照

保存修改前的程序，与最终程序使用同样的 32 单元 heat/transport 算例、单进程、100000 步、dt=1e-4。固定 CPU，预热后交替执行 7 次；比较扣除输出时间的 `solverComputeSeconds` 中位数。没有并行启动其他构建/测试。

| 算例 | 旧程序中位耗时 / s | 新程序中位耗时 / s | 变化 | 最终场最大绝对差 |
| --- | ---: | ---: | ---: | ---: |
| heat euler | 0.937833 | 0.942941 | +0.54% | 0.0 |
| heat bdf2 | 1.060711 | 1.061828 | +0.11% | 0.0 |
| transport euler | 0.569031 | 0.566864 | -0.38% | 0.0 |
| transport bdf2 | 0.572170 | 0.563042 | -1.60% | 0.0 |

四组输出完全一致，前后计时样本区间均有重叠，本次范围内未发现明显性能回退。该对照针对默认历史保存路径；显式事务会复制已登记的字段/历史/模型状态，其额外内存与时间属于选择回滚时的成本。本次没有给出大规模流动算例或不同机器上的性能保证。

## 本地完整证据

以下文件在本次工作区的 `build/validation/dsl-time-20261012/`，属于构建证据，不提交构建产物：

- `final-build-test.log`、`final-gates.log`
- `tutorials-final/validation.json` 及各教程日志
- `final-comparison/comparison.json`：程序 SHA256、7 次原始计时与字段差
- `source-count.json`、`source_stats.py`：逐文件计数和统计脚本
- `duplicate-registration.log`

## 能力范围

模板命令目前生成 heat/transport 及复用这些描述的标量模块教程；流动/RANS 提供描述，复杂边界与耦合仍由算例作者配置。没有新增 GUI、自动自适应控制器、误差估计或 `d(c*x)/dt` 的保守乘积时间项。回滚只覆盖显式登记的内存状态，输出发生在接受之后。

## 初始化接口续轮：实现与源码边界

续轮基线为 `b40fc3836105d0d88ee66bedf834374bd181e0e7`，保存其可执行程序用于结果和性能对照。

- 所有命名场统一由 Case 持有；`load/create/fields` 返回稳定引用，`read` 负责配置。删除平面场接口、`homogeneousLike`、隐式 start/validate 入口，没有兼容别名。
- `ConfigurationDescription<Config>::bind` 同时绑定参数描述和 C++ 成员，支持嵌套成员和 optional；普通配置成员不维护另一套默认值。字段角色与初始化来源分开描述。
- 方程直接绑定 `spec.equation(name)`；RANS 显式接收宿主的流体配置和动量数值选项，删除再次读取宿主配置的路径。
- 先完成通量初值和 PISO 可选初始投影，再创建依赖模型、捕获历史。`addHistory` 持有稳定地址的历史，`trackForRollback` 只登记回滚状态；默认推进不创建事务快照。
- `finalizeInitialization` 检查模块要求的场、类型/位置、初始化来源、修正源、方程绑定和离散项、支持的物理边界及配置消费，然后关闭声明。计算场的面边界迹不作为物理 patch 条件检查。
- Case 方程配置读取合并为一个模板实现；既有 Field 数值运算与底层装配未改动。`equ.h` 只增加从方程描述创建方程的重载，`field.h` 只删除旧局部修正场工厂。

与续轮基线比较，`src/core/backend/discretization/geometry/parallel/runtime/internal` 均无差异。PISO 的 `temporalFluxCorrection` 函数也无差异；其物理修正仍属于 PISO，只使用公共时间权重。

入口初始化行数包含注释和空行，从 `SolverResult run...` 到完成初始化调用前；PISO 同时包含可选初始投影，采用相同口径比较：

| 求解器 | 改动前 | 改动后 |
| --- | ---: | ---: |
| heat | 16 | 12 |
| transport | 18 | 15 |
| SIMPLE | 33 | 21 |
| 瞬态 SIMPLE | 41 | 27 |
| PISO | 91 | 68 |

## 续轮代码量与验证

仍只统计 `src` 的 `.cpp/.h`，排除 `src/physics`，不计公开头、测试与文档。新增行主要用于 IO 层的描述和初始化绑定检查；没有通过删除数值计算职责来减少行数。

| 指标 | b40fc38 基线 | 续轮完成后 | 差值 |
| --- | ---: | ---: | ---: |
| 文件数 | 41 | 41 | 0 |
| 总行数 | 9,902 | 10,042 | +140 |
| 代码行 | 9,039 | 9,177 | +138 |
| 空行 | 678 | 680 | +2 |
| 纯注释行 | 185 | 185 | 0 |

完整通过 `all test`，以及 descriptions、workflow、PISO coupling、RANS、scalar time、SIMPLE parallel、external 各组检查。覆盖强类型默认值/optional、描述键复用、错误的场与方程绑定、初始化阶段、引用生存期、历史同步和可选回滚。外部 SDK 使用公开头以 Werror 编译，并完成私有 SIMPLE 模块的仓库外重建、13 个负面 API 检查和 7 个应用失败路径。

文档示例检查完成 18 次教程主运行、独立 SDK、Euler/BDF2 对照、重启及后处理。固定基线与最终程序的 SIMPLE、瞬态 SIMPLE、PISO 各在 1/2/4 进程下比较 U/p 全部保存帧，九组最大绝对差均为 0。标量 BDF2 与末步截断检查的时间误差比约为 4。这些证据不代表新增的空间精度或工程物理认证。

性能对照采用单进程、32 单元、100000 步、dt=1e-4，固定 CPU 23，每组预热后交替执行 7 次；比较 `solverComputeSeconds` 中位数。该计数扣除结果输出，不含 MPI 启动及 Case 构造，但包含求解器入口准备，不能解释为纯单步计算时间。

| 算例 | 基线中位耗时 / s | 续轮中位耗时 / s | 变化 | 最终场最大绝对差 |
| --- | ---: | ---: | ---: | ---: |
| heat Euler | 1.141994 | 1.091424 | -4.43% | 0.0 |
| heat BDF2 | 1.074993 | 1.086546 | +1.07% | 0.0 |
| transport Euler | 0.676641 | 0.657120 | -2.89% | 0.0 |
| transport BDF2 | 0.630057 | 0.636993 | +1.10% | 0.0 |

四组前后计时样本范围均有重叠；机器上还有其他任务，本次范围内没有发现明显性能回退，不能将这些差值解释为确定的加速或大规模流动性能保证。默认时间循环没有新增配置键查找、整场回滚快照或动态解释。

续轮本地证据位于 `build/validation/field-api-20261012/`：`initialization-final-build.log`、`initialization-final-gates.log`、`initialization-tutorials/validation.json`、`flow-comparison/comparison.json`、`scalar-comparison/comparison.json` 和 `source-count.json`。这些属于构建证据，不提交生成结果。
