# 模块描述与参数配置

[开发指南](README.md) · [新增求解器](extending-solvers.md) · [时间推进](time-integration.md)

模块描述是求解器向框架说明输入、默认值、字段和方程的地方。它放在求解器自己的目录中。描述只登记框架需要检查、生成帮助和生成模板的信息，不创建一套与 `.bs` 键名相互映射的 C++ 配置结构。

## 查看描述与生成算例

```bash
build/babelsim-solve -list
build/babelsim-solve -describe heat
build/babelsim-solve -describe piso -format json
build/babelsim-solve -template heat -output work/heat
build/babelsim-solve -case work/heat -run first
```

`-describe` 不构造 Case 或推进时间。通用模板会生成字段、物理参数、数值设置、时间控制、输出设置、README 和配置 schema。必需参数的示范值只用于模板，不会令它变成可选项。模板适合验证 SDK 和时间推进，不代表空间精度或工程物理验证。

## 直接声明参数

参数在声明处写出它在 `.bs` 文件里的确切键名、类型和说明。无需先定义 `Config` 结构体，再重复绑定成员：

```cpp
ModuleDescription makeDescription() {
    ModuleDescription spec;
    spec.solver("myScalar", "Transient scalar diffusion.",
                {TimeMethod::Euler, TimeMethod::BDF2});
    spec.addScalarField("C", "1", "Concentration.");
    spec.physicsNumber("diffusivity", "m^2/s", "Scalar diffusion coefficient.")
        .min(0).example(0.01);
    spec.physicsNumber("source", "1/s", "Uniform source.")
        .defaultValue(0.0).example(0.1);
    spec.solutionInteger("coupling.maxIterations", "Maximum outer iterations.")
        .defaultValue(100).min(1);
    spec.addEquation("transport", "C", {"diffusion"}, "Scalar equation.");
    return spec;
}
```

数值参数的单位和说明紧跟在键名后面。`defaultValue` 表示运行时可省略，`example` 只给模板提供一个示范值。范围与允许选项用 `.min()`、`.max()`、`.positive()` 和 `.oneOf()` 表达。

支持的声明入口如下：

| 声明 | `.bs` 值类型 |
| --- | --- |
| `physicsNumber` / `solutionNumber` | 数值 |
| `physicsInteger` / `solutionInteger` | 整数 |
| `physicsBoolean` / `solutionBoolean` | 布尔值 |
| `physicsWord` / `solutionWord` | 字符串选项 |
| `physicsVector` / `solutionVector` | 三维向量 |
| `physicsTensor` / `solutionTensor` | 3×3 张量 |
| `physicsArray` / `solutionArray` | 数值列表 |
| `physicsTable` / `solutionTable` | CSV 数值表 |

通常，求解器需要的每个可配置参数声明一次即可。方程、字段和参数仍然由求解器目录中的 `description.cpp` 管理，物理计算过程仍然写在 `main.cpp`。

## 在求解器里读取

```cpp
const auto config = problem.read.config(description());
const double diffusivity = config.physics.number("diffusivity");
const double source = config.physics.number("source");
const int maxIterations = config.solution.integer("coupling.maxIterations");
```

`config.physics` 与 `config.solution` 使用和 `.bs` 文件相同的键名，并提供 `number`、`integer`、`boolean`、`word`、`vector`、`tensor`、`array` 和 `table` 读取方法。读取结果保存在轻量的参数集合中，不需要配置结构体或字段绑定。建议在时间循环之前读取并保存常用值，让循环直接呈现方程步骤。

```cpp
while (!time.finished()) {
    time.advance();
    equation.reset();
    equation.ddt(1.0, history);
    equation.diffusion(diffusivity);
    equation.source(source);
    const auto result = equation.solve();
    if (!result.converged()) return SolverResult{result.status};
    problem.output.writeIfDue(time);
}
```

参数缺失、类型错误、超出范围、字符串选项不支持以及未声明/未使用的设置会在配置检查中给出带文件位置的诊断。`-show-config` 可用于查看最终解析值和来源。

## 默认值与组合约束

| 配置项 | 含义 |
| --- | --- |
| `defaultValue(value)` | 缺少 `.bs` 项时使用该值，参数变为可选 |
| `example(value)` | 只作为模板示范值，参数仍可保持必需 |
| `optional()` | 允许未设置，不提供默认值 |
| `min` / `max` / `positive` | 检查数值范围 |
| `oneOf({...})` | 限制字符串选项 |
| `defaultFrom(function, explanation)` | 根据同一字典中其他值计算默认值 |
| `parameter_constraints` | 声明两个数值参数间的大小或相等关系 |

依赖默认值仅用于少数确实依赖其他设置的算法参数。普通参数直接使用 `defaultValue`。带条件的算法组合规则仍由对应求解器在初始化时检查。

## 字段与方程

`solver(name, help, timeMethods)` 设置求解器名称、说明和允许的时间方法。字段通过 `addScalarField`、`addVectorField`、`addFaceScalarField` 等入口声明，方程通过 `addEquation` 声明。修正场可以用 `.correctionOf("p")` 标出其来源。

| 字段元数据 | 语义 |
| --- | --- |
| Input | 从算例读取 |
| Output | 求解器或模型计算后可输出 |
| Work | 内部工作字段，例如压力修正 |
| File | 从场文件读取 |
| Computed | 由算法计算 |
| CorrectionField | 从指定物理场创建修正边界 |

场元数据用于配置检查和模板生成，不改变数学运算。RANS 模型的输入场、输出场和宿主提供的场都在模型自己的描述文件中声明。

前端的 `validateModuleConfiguration` 检查参数、时间方法、场文件头/边界和数值配置。实际求解中，`problem.read.config(spec)` 读取并登记参数；全部字段、方程和物理初值准备后，调用 `problem.finalizeInitialization()` 检查字段/方程绑定、边界能力和未消费配置，并结束声明阶段。该调用不推进时间、不保存历史，也不替代模型的物理初始化。

验收命令包括 `make test-descriptions`、`make test-external` 和开发示例验证脚本。
