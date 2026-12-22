# 02 公开 C++ 接口

[开发指南](README.md) · 上一章：[架构](architecture.md) · 下一章：[新增与调用求解器](extending-solvers.md)

## 核心对象

`Case` 管理算例、网格、命名场、配置、时间和输出。`problem.read` 读设置，`problem.load` 从文件加载场，`problem.create` 创建场，`problem.fields` 查找已声明场。`math` 对已知场执行数学运算，`equ` 将物理项装配到 Equation。

```cpp
const auto config = problem.read.config(spec);
const double capacity = config.physics.number("capacity");
const double conductivity = config.physics.number("conductivity");
const double source = config.physics.number("source");
auto& T = problem.load.cellScalar("T");
auto equation = problem.equation("temperature", T);

auto time = problem.timeStepper();
auto& oldT = time.history(T);
problem.finalizeInitialization();

while (!time.finished()) {
    time.advance();
    equation.reset();
    equation.ddt(capacity, oldT);
    equation.diffusion(conductivity);
    equation.source(source);
    const auto result = equation.solve();
    if (!result.converged()) return SolverResult{result.status};
    problem.output.writeIfDue(time);
}
```

普通推进由一个 `timeStepper()` 管理时间和关联历史。每次 `advance()` 推进时间并保存已登记历史。需要拒绝并回滚试步时使用 `time.beginStep()`，然后调用 `accept()` 或 `reject()`。

## Field 与所有权

所有由 Case 加载或创建的命名场都由 Case 持有。返回的是稳定引用，应使用 `auto&` 接收；只读访问使用 `const auto&`。需要独立值副本时显式调用 `snapshot()`。

```cpp
auto& U = problem.load.cellVector("U");
auto& p = problem.load.cellScalar("p");
auto& phi = problem.create.faceScalar("phi");
auto& pPrime = problem.create.correctionField(p, "pPrime");

const auto previous = p.snapshot();
auto& sameP = problem.fields.cellScalar("p");
```

单元场与面场使用不同 C++ 类型。数学运算重载只接受合适的位置类型，像 `math::div(cellScalar)` 这样的误用可在编译期拒绝。

| 入口 | 语义 |
| --- | --- |
| `load.cellScalar/cellVector/cellTensor(name)` | 加载输入场与边界 |
| `create.cellScalar/cellVector/cellTensor(name)` | 创建单元场，数值默认初始化为零 |
| `create.faceScalar/faceVector/faceTensor(name)` | 创建面场 |
| `create.correctionField(field, name)` | 创建零初值修正场，并从原场生成修正边界 |
| `fields.cellScalar/faceScalar` 等 | 查找此前加载或创建的场 |

名称在同一 Case 内唯一。重复创建会报错，已声明字段用 `problem.fields` 查询。数学表达式返回独立临时场，不会自动加入 Case 的输出字段。

## 参数配置

参数说明直接使用算例文件中的键名，不再定义另一份配置结构并逐成员绑定：

```cpp
spec.physicsNumber("density", "kg/m^3", "Constant fluid density.")
    .positive().example(1.0);
spec.physicsNumber("conductivity", "W/(m K)", "Thermal conductivity.")
    .defaultValue(0.1).min(0.0);
spec.solutionInteger("coupling.maxIterations", "Maximum iterations.")
    .defaultValue(100).min(1);
```

随后用 `problem.read.config(spec)` 读取参数集合。使用 `config.physics.number("density")` 或 `config.solution.integer("coupling.maxIterations")` 取值。向量、张量、数值列表和 CSV 数值表也有直接的类型化声明及读取方法。配置检查会检查必需项、范围、选择值、依赖默认值及未使用设置。

建议在循环前把常用设置读取到局部变量中。算法循环保留方程步骤本身，参数键名也只需在读取位置出现一次。

低层程序也可访问 `problem.read.physics()` 和 `problem.read.solution()`。通过 `word`、`number`、`integer`、`boolean`、`vector`、`tensor`、`array` 或 `table` 逐项读取。读取成功后该项才被标记为已消费。

## Equation 与物理项

Equation 表示单元积分系统 `A*x=b`。标量 `double` 和向量 `Vec3` 未知量可求解。成员接口使用物理项名称：

```cpp
equation.reset();
equation.ddt(capacity, history);             // capacity * d(x)/dt
equation.convection(phi);                    // div(phi * x)
equation.diffusion(conductivity);            // -div(k * grad(x))
equation.reaction(coefficient);
equation.source(source);                     // 体积源，自动乘单元体积
equation.addIntegratedRhs(integratedSource); // 已积分右端，不再乘体积
const auto result = equation.solve();
```

`equation.conservativeDdt(rho, rhoHistory, valueHistory)` 装配 `d(rho*x)/dt`。低层过程式入口仍位于 `equ::`，可在单项装配、方程组合和代数修改场景中使用。`equation.options(term)` 返回该项生效的离散选项。

方程装配调用会冻结当时的系数和边界数据。改变系数字段后，必须重新装配方程。`equ::faceFlux(equation, field)` 使用方程实际装配的扩散通量，包括已冻结的非正交修正。

## math 数学运算

math 立即计算并返回独立场。常用调用采用公开默认方法：

```cpp
auto gradP = math::grad(p);
auto faceP = math::interpolate(p);
auto phi = math::flux(U);
auto divU = math::div(U);
auto speed = math::mag(U);
auto clipped = math::clamp(k, minimum, maximum);
```

需要使用特定方程的数值方法时，显式绑定选项：

```cpp
auto pressureMath = math::with(pressureEquation.options());
auto gradP = pressureMath.grad(p);
auto faceP = pressureMath.interpolate(p);
```

`math::flux(U)` 返回 `U_f · S_f`，已包含面面积。`math::fluxSum(phi)` 直接求和，不再重复乘面积。`math::integral(field)` 按场位置乘以体积或面积，计算面通量和时应使用 `fluxSum`。归约量还包括 `sum`、`average`、`volumeIntegral`、`volumeAverage`、`surfaceIntegral`、`surfaceAverage`、`min`、`max` 和 `normL2`。

其他常用场操作有 `curl`、`laplacian`、`abs`、`symm`、`dev`、`dot`、`cross`、`transpose`、`trace` 和 `math::map`。面场散度会得到单元量，单元标量场不能作为面通量传入。

## 初始化、输出与结果

配置、场、方程和历史都准备好后调用 `problem.finalizeInitialization()`。它检查模型要求的场、类型、位置、边界能力、方程绑定及未消费配置，然后关闭初始化阶段。

输出字段和输出时间分开控制：

```cpp
problem.output.select(phi);
problem.output.exclude(pPrime);
problem.output.writeIfDue(time);
problem.output.writeNow(time);
```

默认输出输入文件加载的场。`output.bs` 中明确设置的 `writeFields`、`cellFields` 或 `faceFields` 限定输出列表。`excludeFields` 优先级最高。也可以配置 `boundaryFields` 与 `patches` 输出指定边界值，并用 `monitor` 块记录探针、通量、面积平均、压力差和残差。

结果读取接口可访问全局编号布局的数据帧：

```cpp
auto results = io::openResults(problem, "baseline");
auto frame = results.latest();
const auto& savedT = frame.scalarField("T");
auto atTime = results.at(0.05);
```

Snapshot 重启只恢复选择的场值。Checkpoint 还保存已登记的时间历史和继续计算所需的时间状态。它们通过 `case.bs` 的 `restart` 块选择。

## 相关接口

- [模块描述](module-descriptions.md) 介绍配置、方程、边界能力和模板声明。
- [时间推进与关联历史](time-integration.md) 介绍 BDF2、时间历史和拒绝重试。
- [新增与调用求解器](extending-solvers.md) 介绍注册、独立工程和运行。
- [完整示例](../examples/external_heat.cpp) 展示一个可编译的热传导求解器。
