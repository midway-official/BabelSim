# 07 数值设置与收敛

[用户手册](README.md) · 上一章：[选择物理模型](models.md) · 下一章：[运行与并行计算](running-and-parallel.md)

## 三类设置

`control.bs` 管理物理时间，`numerics/methods.bs` 管理时间与空间离散，`numerics/solution.bs` 管理物理算法的耦合、收敛条件和线性求解器。线性迭代次数不会自动减小时间步，线性容差也不会增加 PISO 压力校正次数。

## 方程离散

只需填写求解器实际使用的空间项。Heat 只有扩散项，因此不需要填写对流格式：

```text
time euler

equation temperature {
    diffusion orthogonal
}
```

输运方程可以这样配置：

```text
time bdf2

equation transport {
    gradient leastSquares
    interpolation linear
    convection linearUpwind
    diffusion corrected
}
```

未填写的选项采用公开默认值。默认插值为 `linear`，梯度为 `greenGauss`，对流为 `upwind`，扩散为 `orthogonal`。需要对某个离散项单独覆盖时，可在方程块内写 `term`：

```text
equation momentum {
    gradient leastSquares
    convection linearUpwind
    diffusion corrected

    term diffusion {
        gradient greenGauss
    }
}
```

优先级由低到高为公开默认值、方程设置、term 设置、C++ 调用显式传入的选项。`strict true` 要求实际使用的算子配置显式声明所需选项。`-show-config` 显示解析后的最终值和来源。

格式选择不能替代精度验证。强对流、非正交网格和边界附近的重构都需要检查局部过冲及关注量误差。改变格式时使用新的运行名，并保持物理输入、网格和时刻一致。

| 设置 | 取值与使用 |
| --- | --- |
| 插值 | `linear`，`corrected` |
| 梯度 | `greenGauss`，`leastSquares` |
| 对流 | `upwind`，`linearUpwind`，`central` |
| 扩散 | `orthogonal`，`corrected`，`limitedCorrected` |
| 时间 | `steady`，`euler`，`bdf2` |

Heat 和 Transport 是瞬态求解器，只接受 Euler 或 BDF2。SIMPLE 可使用 steady。BDF2 第一步以 Euler 启动，最后一步可以截短到 `endTime` 并使用变步长权重。

## 时间步

```text
startTime 0
endTime 0.05
deltaT 0.01
```

`deltaT` 必须为正数，结束时间不得早于起始时间。PISO 日志提供 `CoMax` 和 `CoMean`。这些数值是诊断信息，当前求解器不会据此自动缩小时间步或按固定 CFL 上限拒绝时间步。至少比较两组较小时间步的关键结果，尤其是瞬态载荷、涡量和周期。

## 线性求解与物理算法

不同层次的 `maxIterations` 分组声明，避免耦合外循环和线性系统上限混在一起：

```text
coupling {
    maxIterations 1200
    velocityRelaxation 0.5
    pressureRelaxation 0.3
}

convergence {
    continuity 1e-7
    velocity 1e-6
    momentum 1e-6
    pressureCorrection 1e-6
}

linearSolver momentum {
    method bicgstab
    preconditioner blockJacobi
    relativeTol 1e-8
    absoluteTol 1e-14
    maxIterations 1200
}
```

`coupling` 和 `convergence` 控制物理算法。每个 `linearSolver <equation>` 块只控制同名方程的线性系统。允许的方法为 `cg`、`bicgstab`、`gmres` 和 `fgmres`。允许的预条件器为 `none`、`icc`、`hypre`、`gamg`、`blockJacobi`、`asm` 和 `jacobi`。

CG 适用于满足相应对称性与正定性要求的系统。不能因为它迭代少就用于任意对流矩阵。线性后端检查未预条件残差 `r = b - A*x`，停止阈值为 `max(atol, rtol * max(||r0||, ||b||))`。外层方程残差由物理算法另行定义。

可选的 warm start、预条件器复用和 AMG 参数默认值及范围见[数值配置参考](../reference/numerical-controls.md)。先得到稳定基准，再调整复用策略并比较迭代数与时间。

## 方程与数学 DSL

Equation 成员操作用物理项名称装配方程：

```cpp
auto equation = problem.equation("temperature", T);
equation.reset();
equation.ddt(rho * cp, oldTemperature);
equation.diffusion(conductivity);
equation.source(heatSource);
const auto result = equation.solve();
```

`diffusion(k)` 加入 `-div(k grad(T))`。`source(Q)` 将单位体积源乘以单元体积后加到右端。直接操作已积分代数项时使用 `addIntegratedRhs` 或 `addIntegratedDiagonal`。

已知场运算可以使用默认方法，也可以绑定明确的 `OperatorOptions`：

```cpp
auto gradP = math::grad(p);
auto pressureMath = math::with(pressureEquation.options());
auto faceP = pressureMath.interpolate(p);
```

`math::flux(U)` 返回已经乘以面面积的积分通量 `U_f · S_f`。对它做求和时使用 `math::fluxSum(phi)`，不要再次进行面积加权。具体函数、归约量及其单位见[DSL 配置参考](../reference/dictionaries.md)。

## 外层迭代与时间步接受

SIMPLE 系列会检查线性求解状态、速度变化、方程残差、质量误差和模型耦合。PISO 的一次时间推进需要区分线性成功、质量误差、压力速度耦合和湍流耦合。瞬态 PISO 中 `maxIterations 1` 表示每个时间步最多执行一次动量预测，不表示速度达到稳态。

稳态 SIMPLE 和瞬态 SIMPLE 可在 `coupling` 中设置 `nCorrectors` 与 `maxCorrectors`。每次压力校正后都会检查连续性误差，达到 `convergence.continuity` 且完成最低次数后就停止追加校正。`maxCorrectors` 不得小于 `nCorrectors`。未设置时最低次数为 1，最大次数等于最低次数，因此保持单次压力校正。

例如，下面的设置至少做一次压力校正，最多做五次：

```text
coupling {
    nCorrectors 1
    maxCorrectors 5
}
```

`nonOrthogonalCorrections` 控制每次压力校正内部的非正交修正，和这里的压力校正次数是两层循环。

PISO 的 `nCorrectors` 同样是最低压力校正次数，`maxCorrectors` 是允许的上限。PISO 只有在 `convergence.coupling` 存在时才按压力—速度耦合残差追加校正，并仍要求最终连续性误差满足 `convergence.continuity`。两种算法的停止量不同，SIMPLE 看连续性误差，PISO 看动量—压力耦合残差。接受时间步表示满足本次配置的接受条件，不代表所有物理量都已达到稳态。

## 调参顺序

先核对网格与边界，再用基础离散和合理时间步得到可运行基准。随后查看线性残差、外层变化和质量误差，判断限制所在层次。只在线性阶段受限时调整线性方法或预条件器。只在耦合阶段受限时调整相应校正次数、外层阈值或松弛。最后完成网格、时间步和格式敏感性比较，并保存每组输入。
