# 数值配置参考

## methods.bs

只填写实际方程使用的选项。未填写项采用公开默认值：

- interpolation 为 linear
- gradient 为 greenGauss
- convection 为 upwind
- diffusion 为 orthogonal

```text
time bdf2

equation transport {
    gradient leastSquares
    convection linearUpwind
    diffusion corrected
}
```

`equation <name>` 是方程基础设置。`term <name>` 可以对单项覆盖：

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

最终优先级为基础设置、`term` 覆盖、代码显式覆盖。`-show-config` 显示每项的最终值和来源。需要科研算例完全显式配置时，在文件中加入 `strict true`。`strict` 只要求方程实际使用的项填写相关选项。

time 支持 euler 和 bdf2 的瞬态求解器。Heat 和 Transport 不支持 steady。

## solution.bs

线性求解器按方程分组：

```text
coupling {
    maxIterations 1200
    velocityRelaxation 0.5
    pressureRelaxation 0.3
}

convergence {
    continuity 1e-8
    velocity 1e-7
    momentum 1e-6
}

linearSolver momentum {
    method bicgstab
    preconditioner blockJacobi
    relativeTol 1e-8
    absoluteTol 1e-14
    maxIterations 1200
}
```

顶层 coupling 和 convergence 控制物理算法。linearSolver 只控制对应线性系统。求解器名称使用 BabelSim 术语，PETSc 映射由执行层完成。

稳态 `simple` 和瞬态 `transientSimple` 可选读取 `coupling.nCorrectors` 与 `coupling.maxCorrectors`，默认分别为 1 和 `nCorrectors`。达到最低次数后，只要连续性误差已经满足 `convergence.continuity`，就停止追加压力校正。PISO 使用 `nCorrectors` 作为最低次数，并在配置 `convergence.coupling` 时最多校正到 `maxCorrectors`，以动量—压力耦合残差作为追加校正的停止条件；最终仍须满足连续性阈值。

支持 cg、bicgstab、gmres、fgmres，以及 none、icc、hypre、gamg、blockJacobi、asm、jacobi。

## 数学 DSL

math 操作可以直接使用公开默认离散格式：

```cpp
auto gradP = math::grad(p);
auto phi = math::flux(U);
auto divU = math::div(U);
```

要绑定一组方法：

```cpp
auto pressureMath = math::with(pressureEquation.options());
auto gradP = pressureMath.grad(p);
auto faceP = pressureMath.interpolate(p);
```

math::flux(U) 返回已经乘面面积的积分通量 U_f · S_f。math::fluxSum(phi) 不再重复乘面积。常用操作还包括 mag、curl、symm、dev、clamp、min、average、volumeIntegral、surfaceAverage 和 fluxSum。

## 方程 DSL

方程对象直接提供物理项：

```cpp
auto& T = problem.load.scalarField("T");
auto temperature = problem.equation("temperature", T);

temperature.reset();
temperature.ddt(rho * cp, T_history);
temperature.diffusion(k);
temperature.source(Q);
auto result = temperature.solve();
```

diffusion(k) 明确加入 -div(k grad(T))。source(Q) 将体积源转换为积分右端。需要直接操作已积分代数项时使用 addIntegratedRhs 和 addIntegratedDiagonal。
