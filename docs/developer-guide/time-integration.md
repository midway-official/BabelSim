# 时间推进与关联历史

[开发指南](README.md) · [公开接口](public-api.md) · [外部求解器示例](../examples/external_heat.cpp)

时间层、物理迭代与步骤接受由求解器明确控制。公共工具处理时间系数、同步历史、预测和可选回滚；`equ::ddt` 的装配公式及后端实现保持原有行为。

## 默认推进：保存关联历史

```cpp
#include "babelsim/time_discretization.h"

auto clock = problem.timeStepper();
auto& oldT = clock.history(T);
auto& oldC = clock.history(C);
problem.finalizeInitialization();
while (!clock.finished()) {
    clock.advance();
    // advance 同时保存所有关联历史。
    // 同一时间步的所有非线性/耦合迭代使用这些历史。
    equation.reset();
    equation.ddt(capacity, oldT);
    // 装配、求解及接受判断……
    problem.output.writeIfDue(clock);
}
```

`problem.timeStepper()` 是普通求解器的统一入口。`clock.history(field)` 创建 Case 管理的关联历史并返回稳定引用。应在初值修正、投影和模型初始化完成后登记历史，以捕获最终初始状态。一个字段只能登记一次，所有字段必须属于同一网格。开始推进后关闭登记。需要自行管理历史生存期的低层算法仍可使用 `HistoryGroup`。

`advance()` 检查历史组同步状态并保存关联历史。重复手工推进某个历史、跳过物理步或混用不同步长路径都会失败。错误状态会在推进前拒绝。

默认路径只执行原有历史复制和小规模元数据检查。`trackForRollback()` / `watch()` 登记的回滚状态在此路径不复制；只有显式创建事务或检查点才生成快照。

## 时间系数与显式预测

```cpp
const auto coefficients = time::weights(problem.read.methods().time, oldT);
// current*x_new = previous*x_old + older*x_older （时间项的 Ax=b 形式）
```

Euler：`current=previous=1/dt, older=0`。BDF2 第一次保存只有一层历史时使用 Euler；此后设 `r=dt/previousDt`：

```text
current  = (1+2*r)/((1+r)*dt)
previous = (1+r)/dt
older    = -r*r/((1+r)*dt)
```

这是固定控制体上现有非保守容量时间项的公共描述。测试将公共权重与原 `equ::ddt` 的积分对角和右端逐项比较，底层装配仍调用现有实现。

显式时间预测只在算法要求的位置调用：

```cpp
if (problem.read.methods().time == TimeMethod::BDF2 && oldT.levels() >= 2)
    time::predict(T, oldT, problem.read.methods().time);
```

BDF2 使用 `(1+r)*previous-r*older`，保留目标未知量的物理边界。Euler/启动分支直接恢复保存的 previous，稳态分支不改变目标。内置热传导和输运仅在 BDF2 两层就绪时预测，因此 Euler 没有新增全场遍历。流动求解器继续决定自己的预测/校正顺序，不自动外推全部未知量。

PISO 的时间通量修正保留在物理层，仅通过 `time::requireMatching(U_old, phi_old)` 和公共权重取得旧时间层系数。

## 可选的时间步事务

```cpp
#include "babelsim/time_step.h"

auto clock = problem.timeStepper();
auto& oldT = clock.history(T);
clock.histories().trackForRollback(pressure, derivedCoefficient); // 拒绝步骤时需恢复的无历史场
clock.histories().watch(modelState);                              // 可复制的模型状态
problem.finalizeInitialization();
while (!clock.finished()) {
    auto step = clock.beginStep();
    // beginStep 已推进时钟、保存所有关联历史。
    equation.reset();
    equation.ddt(capacity, oldT);
    const auto result = equation.solve();
    if (!result.converged()) {
        step.reject();
        // 调用者可以选择更小的 dt 再试；或返回失败。
        return SolverResult{result.status};
    }
    step.accept();
    problem.output.writeIfDue(clock);
}
```

`Step` 只能移动，不能复制。析构时未接受的步骤自动拒绝。拒绝恢复时钟 `value/step/dt`、完整字段值/边界模式/计算边界迹/边界通量上下文、两层历史与其元数据，以及登记的模型状态。`Field::restoreSnapshot()` 专门提供完整状态恢复，普通赋值仍保持原有仅更新值的语义。

`clock.beginStep(requestedDt)` 支持调用者指定步长，并将末步截断到 `endTime`。接受显式短步后，下一次默认步继续从当前时间推进配置的 `deltaT`；拒绝则恢复原推进模式。它提供重试基础设施，不包含误差估计或自动步长控制器。

所有需回滚的场都必须通过 `addHistory/add/trackForRollback` 登记，模型自己的可复制状态通过 `watch` 登记。Field/History 不能传入 `watch`，避免值赋值误代替完整恢复。自定义状态赋值应可靠且不抛异常；不透明外部资源、日志、文件输出和已执行的外部副作用不属于内存回滚。启动时声明阶段关闭不撤销，必须在开始时间步前完成参数读取和场声明。

待接受步骤期间不能再推进时钟或保存历史，也不能嵌套事务。与历史组无关的其他状态不会自动发现。SIMPLE/PISO/RANS 通过模型 `registerTimeState` 将输运量登记到同一组；`beginStep` 钩子只重置每步模型计数器，不能推进历史。模型原来的 `saveOld` 路径已删除，模型和宿主不再分别保存同一步历史。

## 容量项的适用范围

`equation.ddt(capacity, history)` 离散非保守的 `capacity*d(x)/dt`，容量场取本次装配值。`equation.conservativeDdt(rho, rhoHistory, fieldHistory)` 使用对应时间层的密度和场值，离散保守的 `d(rho*x)/dt`。使用时变密度时应登记密度历史，并通过守恒基准验证具体物理模型。

## 验证入口

```bash
make test
make test-scalar-time
make test-piso-coupling
make test-rans
make test-external
```

`time_tools_test` 覆盖独立时间公式、原装配一致性、预测、错误历史和完整回滚/重试；生产标量时间阶、PISO 耦合和 RANS 方程检查分别验证实际算法迁移。
