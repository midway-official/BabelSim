# 03 新增与调用求解器

[开发指南](README.md) · [公开接口](public-api.md) · [验证与回归](verification.md)

BabelSim 的求解器开发采用单文件模式。新增算法时只需要一个 main.cpp，根 Makefile 会自动发现 src/physics/*/main.cpp，不需要集中式清单或额外描述注册表。

## 调用现有求解器

    python3 docs/examples/create_case.py --template heat --output work/heat
    build/babelsim-solve -case work/heat -run baseline

算例中的 solver 选择入口。修改 bs 参数不需要重新编译，增加数学方程、耦合步骤或边界处理才需要修改 C++。

## 新增一个求解器

建立目录并创建唯一的源文件。

    mkdir -p src/physics/scalar_decay
    $EDITOR src/physics/scalar_decay/main.cpp
    make -j4

入口结构如下。

    #include "babelsim/application.h"
    #include "babelsim/case.h"
    #include "babelsim/equ.h"

    namespace babelsim {

    SolverResult runScalarDecay(Case& problem) {
        problem.read.timeMethod({TimeMethod::Euler});
        const auto& physics = problem.read.physics();
        const double diffusivity = physics.number("diffusivity");
        const double decayRate = physics.number("decayRate");
        const double source = physics.number("source");

        auto& C = problem.load.cellScalar("C");
        auto equation = problem.equation("decay", C, {"diffusion"});
        auto time = problem.timeStepper();
        auto& oldC = time.history(C);
        problem.finalizeInitialization();

        while (!time.finished()) {
            time.advance();
            equation.reset();
            equation.ddt(1.0, oldC);
            equation.diffusion(diffusivity);
            equation.reaction(decayRate);
            equation.source(source);
            const auto result = equation.solve();
            if (!result.converged()) return SolverResult{result.status};
            problem.output.writeIfDue(time);
        }
        return SolverResult::completed();
    }

    const SolverRegistration scalarDecay("scalarDecay", runScalarDecay);

    } // namespace babelsim

框架从实际 C++ 调用收集场、参数和方程使用。没有重复的配置结构，也没有额外的 description.cpp。

## 让算例匹配代码

main.cpp 读取什么，算例就提供什么。下面是标量衰减的完整最小设置。

    solver scalarDecay

    diffusivity 0.01
    decayRate 2
    source 0.1

    time euler

    equation decay {
        diffusion orthogonal
    }

    linearSolver decay {
        method bicgstab
        preconditioner jacobi
        absoluteTol 1e-14
        relativeTol 1e-10
    }

方程需要哪些离散项，就在对应块中填写哪些项。热传导不需要填写 convection，纯扩散方程也不会强制读取对流格式。

## 外部程序

docs/examples/external_heat.cpp 和 docs/examples/coupled_scalar.cpp 是可直接编译的完整例子。它们只包含公开头文件，和内置求解器使用相同的 Case、Field、math、equ、time、output 接口。

    make -f docs/examples/Makefile -j4
    python3 docs/examples/create_case.py --template custom-heat --output work/customHeat
    build/examples/custom-heat -case work/customHeat -run external

若需要独立工程，可以执行 make -f docs/examples/Makefile sdk-example。开发时仍然只维护求解器源文件和算例文件。

## 验证新算法

至少检查以下路径。

- 正常运行和 -check。
- 缺失参数、未知参数和不支持的时间方法。
- 线性求解不收敛和外迭代耗尽。
- 结果写出和重新读取。
- 同一输入的串行与并行结果。

make test-architecture、make test-workflow 和 make test-external 覆盖框架接口与开发示例。小型教程只证明接口路径可运行，不代表工程物理精度。
