# 配置与单文件求解器

[开发指南](README.md) · [公开接口](public-api.md) · [新增求解器](extending-solvers.md)

BabelSim 不要求求解器编写额外的描述文件。main.cpp 是算法和配置需求的唯一来源。求解器在实际读取参数、加载场、创建方程和调用时间推进接口时，框架会记录这些使用，并由 finalizeInitialization() 完成统一检查。

## 最小开发结构

    src/physics/my_solver/
    └── main.cpp

main.cpp 只需要完成三件事。

1. 注册求解器名称和入口函数。
2. 从 problem.read 读取算例中需要的值。
3. 直接写出场初始化、方程装配、求解和输出循环。

    SolverResult runMySolver(Case& problem) {
        problem.read.timeMethod({TimeMethod::Euler});
        const auto& physics = problem.read.physics();
        const double diffusivity = physics.number("diffusivity");

        auto& C = problem.load.cellScalar("C");
        auto equation = problem.equation("transport", C, {"diffusion"});
        auto time = problem.timeStepper();
        auto& oldC = time.history(C);
        problem.finalizeInitialization();

        while (!time.finished()) {
            time.advance();
            equation.reset();
            equation.ddt(1.0, oldC);
            equation.diffusion(diffusivity);
            const auto result = equation.solve();
            if (!result.converged()) return SolverResult{result.status};
            problem.output.writeIfDue(time);
        }
        return SolverResult::completed();
    }

    const SolverRegistration registration("mySolver", runMySolver);

没有第二份结构体、字段绑定或静态 Lambda。bs 中的键名就是 C++ 读取时使用的键名。

## 算例文件

框架约定以下目录。case.bs 只需声明求解器，其他路径按约定查找。

    case/
    ├── case.bs
    ├── mesh/domain.mesh
    ├── fields/initial/C.field
    ├── physics/model.bs
    ├── numerics/methods.bs
    ├── numerics/solution.bs
    ├── control.bs
    └── output.bs

    solver mySolver

显式路径仍然可以放进 case.bs，适合非标准目录或多个同类文件。路径只承担文件定位，不承担求解器声明。

## 参数读取

参数缺失、类型不匹配、重复键、未知键和未使用键由框架给出带文件行号的错误。求解器不需要声明单位、范围或默认值，数值可行性属于算法初始化检查。

    const auto& physics = problem.read.physics();
    const double rho = physics.number("density");
    const Vec3 gravity = physics.vector("gravity");
    const auto solver = problem.read.solution("linearSolver");
    const int iterations = solver.integer("maxIterations");

可选设置只在算法确实支持省略时使用带回退值的读取函数。必须由用户明确提供的设置使用不带回退值的读取函数。

## 离散方法

方程只读取自己真正使用的配置。方法配置采用块式语法。

    time bdf2

    equation transport {
        convection linearUpwind
        diffusion corrected
        gradient leastSquares
    }

C++ 只需按方程名称创建方程。方程项会从同名块读取自己的离散选项。

    auto equation = problem.equation("transport", C, {"convection", "diffusion"});
    auto gradC = math::grad(C, equation.options("convection"));

独立数学操作可以直接从同一个 methods.bs 中读取命名块。

    operation pressureGradient {
        gradient leastSquares
    }

    const auto options = problem.read.methods().operationOptions("pressureGradient");
    auto gradP = math::grad(p, options);

## 查看与检查

    build/babelsim-solve -list
    build/babelsim-solve -describe heat
    build/babelsim-solve -template heat -output work/heat
    build/babelsim-solve -case work/heat -check
    build/babelsim-solve -case work/heat -show-config

-check 会执行同一套初始化路径，但在推进时间前结束。-show-config 显示实际读取的配置和来源。两者都不依赖求解器描述文件。
