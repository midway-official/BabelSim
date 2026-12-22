"""真正仓库外构建：只用公开头和预编译库，同时验收禁止访问的实现边界。"""
import argparse
import csv
import os
from pathlib import Path
import shutil
import shlex
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
ENV = dict(os.environ, TMPDIR="/tmp", OMPI_ALLOW_RUN_AS_ROOT="1",
           OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1")
parser = argparse.ArgumentParser()
parser.add_argument("--library", type=Path, required=True)
parser.add_argument("--petsc-dir", type=Path, required=True)
parser.add_argument("--partition-libs", default="", help="link flags for the static library's optional partitioner")
args = parser.parse_args()
LIBRARY = args.library.resolve()
PETSC_DIR = args.petsc_dir.resolve()
PETSC_ENV = dict(ENV, PKG_CONFIG_PATH=str(PETSC_DIR / "lib/pkgconfig"))
PETSC_LINK = shlex.split(subprocess.check_output(
    ["pkg-config", "--libs", "PETSc"], cwd=ROOT, env=PETSC_ENV, text=True))
PETSC_LINK.append(f"-Wl,-rpath,{PETSC_DIR / 'lib'}")
PETSC_LINK.extend(shlex.split(args.partition_libs))


def run(*args, cwd, success=True):
    result = subprocess.run([str(arg) for arg in args], cwd=cwd, env=ENV,
                            text=True, capture_output=True, timeout=120)
    assert (result.returncode == 0) == success, (args, result.stdout, result.stderr)
    return result


def rows(directory, name):
    values = {}
    for path in directory.glob(f"rank-*/{name}.csv"):
        with path.open() as stream:
            for row in csv.DictReader(stream):
                cell = int(row["global_id"])
                assert cell not in values
                values[cell] = row
    assert len(values) == 32, (directory, name, len(values))
    return values


with tempfile.TemporaryDirectory(prefix="babelsim-external-") as temporary:
    work = Path(temporary)
    # staged SDK 不含 src/、Eigen 或 MPI 头；Solver 编译阶段只需标准 C++ 编译器。
    shutil.copytree(ROOT / "include", work / "include")
    for private_header in ("runtime", "mpi_support", "parallel", "parallel_writer",
                           "operators", "discrete_equation"):
        assert not (work / "include/babelsim" / (private_header + ".h")).exists()
    shutil.copy(LIBRARY, work / "libbabelsim.a")
    # 两个新头文件分别可用；math 单独求值不需要包含方程 API。
    (work / "math_api.cpp").write_text(
        '#include "babelsim/math.h"\nusing namespace babelsim;\n'
        'void gradient(const ScalarField& p, VectorField& result){ OperatorOptions o; '
        'o.interpolation=InterpolationMethod::Corrected; o.gradient=GradientMethod::LeastSquares; '
        'o.convection=ConvectionMethod::Upwind; o.diffusion=DiffusionMethod::Corrected; '
        'math::evaluate(math::grad(p,o),result); }\n')
    (work / "equ_api.cpp").write_text(
        '#include "babelsim/equ.h"\n#include "babelsim/math.h"\nusing namespace babelsim;\n'
        'EquationControl profile(const char* name){ EquationControl c; c.name=name; '
        'c.spatial.interpolation=InterpolationMethod::Corrected; c.spatial.gradient=GradientMethod::LeastSquares; '
        'c.spatial.convection=ConvectionMethod::Upwind; c.spatial.diffusion=DiffusionMethod::Corrected; return c; }\n'
        'auto heat(ScalarField& T){ auto A=equ::createEquation(T,profile("temperature")); '
        'equ::laplacian(A,1.0, -1); equ::source(A,2.0); return A; }\n'
        'auto momentum(ScalarField& phi,VectorField& U,ScalarField& p){\n'
        ' auto A=equ::createEquation(U,profile("momentum")); auto P=profile("pressureCorrection"); '
        ' equ::div(A,phi); equ::source(A,-math::grad(p,P.spatial)); equ::laplacian(A,0.1, -1); return A; }\n')
    for name in ("math_api.cpp", "equ_api.cpp"):
        run("g++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-Iinclude",
            "-fsyntax-only", name, cwd=work)
    # 成员对象明确 read 配置；旧平面接口不再作为别名暴露。
    for method, success in (("read.physics", True), ("physics", False), ("properties", False)):
        (work / "case_api.cpp").write_text(
            '#include "babelsim/case.h"\n'
            f'double density(babelsim::Case& problem){{ return problem.{method}().positive("density"); }}\n')
        result = run("g++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-Iinclude",
                     "-fsyntax-only", "case_api.cpp", cwd=work, success=success)
        if not success:
            assert method in result.stderr
    # 已删除的方程层：表达式式 eqn::、更早的 fvm/fvc 都不能再从公开头到达。
    for name in ("fvm", "fvc", "eqn"):
        assert not (work / "include/babelsim" / (name + ".h")).exists()
        (work / "retired_api.cpp").write_text(
            '#include "babelsim/equ.h"\nusing namespace babelsim;\n'
            f'void retired(ScalarField& T){{ {name}::laplacian(1.0,T); }}\n')
        failure = run("g++", "-std=c++17", "-Iinclude", "-fsyntax-only",
                      "retired_api.cpp", cwd=work, success=False)
        assert name in failure.stderr
    shutil.copy(ROOT / "tests/external/solver.cpp", work / "solver.cpp")
    run("g++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-Iinclude",
        "-c", "solver.cpp", "-o", "solver.o", cwd=work)
    run("mpic++", "solver.o", "libbabelsim.a", *PETSC_LINK,
        "-o", "external-solver", cwd=work)

    # 一个带强类型描述的新模块从独立目录仅用公开 SDK 头文件编译并运行。
    shutil.copytree(ROOT / "src/physics/scalar_decay", work / "scalar_decay")
    decay_objects = []
    for source in sorted((work / "scalar_decay").glob("*.cpp")):
        output = source.with_suffix(".o")
        run("g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", "-Iinclude",
            "-c", source, "-o", output, cwd=work)
        decay_objects.append(output)
    (work / "decay_entry.cpp").write_text(
        '#include "babelsim/application.h"\n'
        'int main(int argc,char** argv){ return babelsim::runApplication(argc,argv); }\n')
    run("g++", "-std=c++17", "-Iinclude", "-c", "decay_entry.cpp", "-o", "decay_entry.o", cwd=work)
    run("mpic++", "decay_entry.o", *decay_objects, "libbabelsim.a", *PETSC_LINK,
        "-o", "external-scalar-decay", cwd=work)
    decay_case = work / "scalar_decay_case"
    run(work / "external-scalar-decay", "-template", "scalarDecay", "-output", decay_case, cwd=work)
    run(work / "external-scalar-decay", "-case", decay_case, "-run", "sdk", cwd=work)
    with (decay_case / "results/sdk/0.05/rank-0000/C.csv").open() as stream:
        decay_values = [float(row["value0"]) for row in csv.DictReader(stream)]
    expected_decay = 1.0
    for _ in range(5):
        expected_decay = (expected_decay + 0.01 * 0.1) / (1.0 + 0.01 * 2.0)
    assert len(decay_values) == 1 and abs(decay_values[0] - expected_decay) < 1e-11

    # 把整个私有 SIMPLE 模块作为维护对象在仓库外重建。
    # 不提供框架 internal/、MPI/Eigen 头；算法自己的私有头可正常使用。
    shutil.copytree(ROOT / "src/physics/simple", work / "simple")
    (work / "RANS").mkdir()
    shutil.copy(ROOT / "src/physics/RANS/api.h", work / "RANS/api.h")
    shutil.copy(ROOT / "src/physics/RANS/config.h", work / "RANS/config.h")
    simple_objects = []
    for source in sorted((work / "simple").glob("*.cpp")):
        output = source.with_suffix(".o")
        run("g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", "-Iinclude",
            "-c", source, "-o", output, cwd=work)
        simple_objects.append(output)
    (work / "simple_entry.cpp").write_text(
        '#include "babelsim/application.h"\n'
        'int main(int argc,char** argv){ return babelsim::runApplication(argc,argv); }\n')
    run("g++", "-std=c++17", "-Iinclude", "-c", "simple_entry.cpp", "-o", "simple_entry.o", cwd=work)
    run("mpic++", "simple_entry.o", *simple_objects, "libbabelsim.a", *PETSC_LINK,
        "-o", "external-simple", cwd=work)
    simple_case = work / "simple_case"
    shutil.copytree(ROOT / "cases/poiseuille", simple_case, ignore=shutil.ignore_patterns("results", "post"))
    for count in (1, 2, 4):
        result = run("mpirun", "-np", count, work / "external-simple", "-case", simple_case,
                     "-run", f"np{count}", cwd=work)
        assert "converged=true" in result.stdout, result.stdout
        # 一次诊断由框架统一输出，不能让每个进程都打印一份相同日志。
        assert sum("converged=true" in line for line in result.stdout.splitlines()) == 1
    for count in (2, 4):
        run("python3", ROOT / "tools/compare_parallel_results.py", simple_case / "results/np1",
            simple_case / f"results/np{count}", "--atol", "5e-6", "--rtol", "5e-6", cwd=work)
    print("external_solver_test: private SIMPLE module rebuilt against public framework headers; 1/2/4 ranks passed")

    (work / "single.cpp").write_text(
        '#include "babelsim/application.h"\nbabelsim::SolverResult solveCase(babelsim::Case&){return babelsim::SolverResult::completed();}\n'
        'const babelsim::SolverRegistration single("single",solveCase);\n'
        'int main(int argc,char** argv){ return babelsim::runApplication(argc,argv); }\n')
    run("g++", "-std=c++17", "-Iinclude", "-fsyntax-only", "single.cpp", cwd=work)

    negative = {
        "field_data": 'auto pointer = field.data(); (void)pointer;',
        "field_index": 'field[0] = 1.0;',
        "field_resize": 'field.mutableData().resize(10);',
        "mesh_arrays": 'mesh.cell_volumes[0] = 0.0;',
        "mesh_partition": 'auto cells = mesh.ownedCellCount(); (void)cells;',
        "mesh_mutation": 'mesh.setOwnership({1,1,1}, 0, 0, 1, 0);',
        "mesh_replacement": 'mesh = explicitPoly();',
        "equation_storage": 'auto equation = equ::createEquation(field); equation.discrete();',
        "face_kernel": 'math::integratedNormalGradient(field, field, 0);',
    }
    expected_diagnostics = {
        "field_data": "data", "field_index": "operator[]", "field_resize": "mutableData",
        "mesh_arrays": "cell_volumes", "mesh_partition": "ownedCellCount",
        "mesh_mutation": "setOwnership", "mesh_replacement": "operator=",
        "equation_storage": "discrete", "face_kernel": "integratedNormalGradient",
    }
    mesh_initialization = (
        'Mesh explicitPoly(){ '
        'std::vector<Vec3> points{{{0,0,0},{1,0,0},{1,1,0},{0,1,0},'
        '{0,0,1},{1,0,1},{1,1,1},{0,1,1}}}; '
        'std::vector<PolyhedralFaceSpec> faces{{'
        '{{0,4,7,3},0,-1,0},{{1,2,6,5},0,-1,0},{{0,1,5,4},0,-1,0},'
        '{{3,7,6,2},0,-1,0},{{0,3,2,1},0,-1,0},{{4,5,6,7},0,-1,0}}}; '
        'return Mesh::polyhedral(points,faces,{{"all",PatchKind::Generic}}); }\n')
    for name, body in negative.items():
        source = work / f"{name}.cpp"
        source.write_text('#include "babelsim/equ.h"\n#include "babelsim/solver.h"\n'
                          'using namespace babelsim;\n'
                          + mesh_initialization + 'int main(){ Mesh mesh = explicitHex();\n'
                          'ScalarField field(mesh, FieldLocation::Cell);\n' + body + '\n}\n')
        failure = run("g++", "-std=c++17", "-Iinclude", "-fsyntax-only", source, cwd=work, success=False)
        assert expected_diagnostics[name] in failure.stderr, (name, failure.stderr)
    (work / "private.cpp").write_text('#include "internal/field_access.h"\n')
    run("g++", "-Iinclude", "-fsyntax-only", "private.cpp", cwd=work, success=False)

    # 后处理读取器以普通 g++ 链接且不带 libmpi，防止头文件/静态库传递依赖回归。
    (work / "reader.cpp").write_text(
        '#include "babelsim/result_reader.h"\n'
        'int main(int argc,char** argv){ if(argc!=2)return 2;\n'
        'return babelsim::readParallelResults(argv[1], 32).fields.empty(); }\n')
    run("g++", "-std=c++17", "-Iinclude", "reader.cpp", "libbabelsim.a", "-o", "reader", cwd=work)

    for solver, physics in (
        ("transport_extension", "diffusivity 0.1\nsource 2\n"),
        ("coupled_extension", "diffusivity 0.1\ncoupling 1\n"),
        ("vector_extension", "strength 2\n"),
    ):
        case = work / solver
        shutil.copytree(ROOT / "cases/heat", case, ignore=shutil.ignore_patterns("results", "post"))
        path = case / "case.bs"
        path.write_text(path.read_text().replace("solver heat", f"solver {solver}"))
        (case / "physics/thermal.bs").write_text(physics)
        method_profiles = {
            "transport_extension": ["transport"],
            "coupled_extension": ["temperature", "concentration"],
            "vector_extension": ["momentum", "pressureCorrection"],
        }
        methods = ["time euler"]
        for name in method_profiles[solver]:
            methods.extend([
                f"equation.{name}.interpolation corrected",
                f"equation.{name}.gradient leastSquares",
                f"equation.{name}.convection upwind",
                f"equation.{name}.diffusion corrected",
            ])
        (case / "numerics/methods.bs").write_text("\n".join(methods) + "\n")
        solutions = []
        for name in method_profiles[solver]:
            ksp = "cg" if name == "pressureCorrection" else "bicgstab"
            pc = "hypre" if name == "pressureCorrection" else "blockJacobi"
            solutions.extend([
                f"linearSolver.{name}.method {ksp}",
                f"linearSolver.{name}.preconditioner {pc}",
                f"linearSolver.{name}.absoluteTol 1e-14",
                f"linearSolver.{name}.relativeTol 1e-10",
                f"linearSolver.{name}.maxIterations 1000",
            ])
        (case / "numerics/solution.bs").write_text("\n".join(solutions) + "\n")
        field = (case / "fields/initial/T.field").read_text().replace("field T", "field C")
        field = field.replace("type fixedValue value (1)", "type zeroGradient")
        field = field.replace("type fixedValue value (0)", "type zeroGradient")
        (case / "fields/initial/C.field").write_text(field)
        for count in (1, 2, 4):
            run("mpirun", "-np", count, work / "external-solver", "-case", case,
                "-run", f"np{count}", cwd=work)
            result = case / "results" / f"np{count}" / "0.05"
            run(work / "reader", result, cwd=work)
            if solver == "transport_extension":
                assert all(abs(float(row["value0"]) - 0.1) < 1e-10 for row in rows(result, "C").values())
            elif solver == "coupled_extension":
                T, C, dt = 1.0, 0.0, 0.01
                for _ in range(5):
                    T, C = (T + dt*C)/(1-dt*dt), (C + dt*T)/(1-dt*dt)
                for name, exact in (("T", T), ("C", C)):
                    assert all(abs(float(row["value0"]) - exact) < 1e-9 for row in rows(result, name).values())
                assert not list(result.rglob("previous*.csv"))
            else:
                for row in rows(result, "U").values():
                    for component, coordinate in enumerate(("x", "y", "z")):
                        exact = 0.1 * (component + 1 + float(row[coordinate]))
                        assert abs(float(row[f"value{component}"]) - exact) < 1e-9
                for name, exact in (("p", 3.0), ("rAU", 0.01)):
                    assert all(abs(float(row["value0"]) - exact) < 1e-9 for row in rows(result, name).values())
                for row in rows(result, "energy").values():
                    exact = 0.005*sum((i + 1 + float(row[axis]))**2 for i, axis in enumerate(("x", "y", "z")))
                    assert abs(float(row["value0"]) - exact) < 1e-9
                for row in rows(result, "stress").values():
                    assert [float(row[f"value{i}"]) for i in range(9)] == list(range(1, 10))
                assert not list(result.rglob("force.csv"))

    # 启动器负向夹具：某个 rank 失败不能被其他 rank 的成功状态掩盖。
    (work / "failure.cpp").write_text(
        '#include "babelsim/application.h"\n#include "babelsim/case.h"\n#include <cstdlib>\n#include <iostream>\n'
        'babelsim::SolverResult failure(babelsim::Case& problem){\n'
        ' (void)problem.read.physics().number("strength");\n'
        ' auto& field=problem.create.scalarField("failed",0.0); problem.output.select(field);\n'
        ' const char* rank=std::getenv("OMPI_COMM_WORLD_RANK");\n'
        ' return rank && rank[0]==\'0\' ? babelsim::SolverResult::numericalFailure() : babelsim::SolverResult::completed(); }\n'
        '#if defined(TEST_EMPTY)\n'
        '#elif defined(TEST_NULL)\n'
        ' const babelsim::SolverRegistration entry(nullptr,failure);\n'
        '#elif defined(TEST_NULL_FUNCTION)\n'
        ' const babelsim::SolverRegistration entry("vector_extension",nullptr);\n'
        '#elif defined(TEST_EMPTY_NAME)\n'
        ' const babelsim::SolverRegistration entry("",failure);\n'
        '#elif defined(TEST_UNKNOWN)\n'
        ' const babelsim::SolverRegistration entry("different_solver",failure);\n'
        '#else\n'
        ' const babelsim::SolverRegistration entry("vector_extension",failure);\n'
        '#endif\n'
        'int main(int argc,char** argv){ return babelsim::runApplication(argc,argv,\n'
        ' [](const char* message){ std::cerr << message << "\\n"; }); }\n')
    # 重名来自另一个源文件，确保错误检查不依赖翻译单元的静态初始化顺序。
    (work / "duplicate.cpp").write_text(
        '#include "babelsim/application.h"\nbabelsim::SolverResult failure(babelsim::Case&);\n'
        'const babelsim::SolverRegistration duplicate("vector_extension",failure);\n')
    run("g++", "-std=c++17", "-Iinclude", "-c", "duplicate.cpp", "-o", "duplicate.o", cwd=work)
    for name, definition, expected in (("negative", "TEST_NEGATIVE", None),
                                       ("duplicate", "TEST_DUPLICATE", "duplicate solver registration"),
                                       ("empty", "TEST_EMPTY", "no registered solvers"),
                                       ("null", "TEST_NULL", "invalid solver registration"),
                                       ("null_function", "TEST_NULL_FUNCTION", "invalid solver registration"),
                                       ("empty_name", "TEST_EMPTY_NAME", "empty solver name"),
                                       ("unknown", "TEST_UNKNOWN", "unknown BabelSim solver")):
        run("g++", "-std=c++17", "-Iinclude", f"-D{definition}", "-c", "failure.cpp", "-o", "failure.o", cwd=work)
        objects = ["failure.o", "duplicate.o"] if name == "duplicate" else ["failure.o"]
        run("mpic++", *objects, "libbabelsim.a", *PETSC_LINK, "-o", name, cwd=work)
        failure = run("mpirun", "-np", 2, work / name, "-case", case, "-run", name, cwd=work, success=False)
        if expected:
            assert expected in failure.stderr
        else:
            assert failure.returncode == 2, (name, failure.returncode, failure.stderr)
        assert not (case / "results" / name).exists(), "failed application wrote successful output"

print("external_solver_test: typed scalarDecay rebuilt from public SDK, plus equation/coupled/vector solvers, 1/2/4 ranks, 13 negative API checks, 7 application failures, MPI-free reader passed")
