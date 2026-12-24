"""维护者约束：按真实头文件依赖检查层级，而不把目录名称当成隔离证明。"""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
files = sorted(path for folder in (ROOT / "include", ROOT / "src")
               for path in folder.rglob("*") if path.suffix in (".h", ".cpp"))
texts = {path: path.read_text() for path in files}


# Check each external header independently. A local Eigen kernel may not import MPI.
def check_external(path, name):
    if re.search(r"(?:^|/)(?:mpi\w*\.h|mpich/|mpi/)", name, re.I):
        assert (path.is_relative_to(ROOT / "src/parallel") or
                path.is_relative_to(ROOT / "src/backend") or
                path == ROOT / "src/runtime/application.cpp"), (path, name)
    if re.search(r"(?:^|/)petsc", name, re.I):
        assert path.is_relative_to(ROOT / "src/backend"), (path, name)
    if re.search(r"(?:^|/)Eigen/", name):
        assert path == ROOT / "src/discretization/gradients.cpp", (path, name)
    if name == "metis.h":
        assert path.is_relative_to(ROOT / "src/parallel"), (path, name)


edges = {}
for path, text in texts.items():
    dependencies = set()
    for delimiter, name in re.findall(r'#\s*include\s*([<"])([^">]+)[">]', text):
        candidates = [directory / name for directory in (path.parent, ROOT / "include", ROOT / "src")]
        target = next((candidate.resolve() for candidate in candidates if candidate.is_file()), None)
        if target is None and delimiter == '<' and not name.startswith(("babelsim/", "internal/")):
            check_external(path, name)
            continue
        assert target in texts, (path, "unresolved project include", name)
        dependencies.add(target)
    edges[path] = dependencies


def closure(path, stack=()):
    assert path not in stack, "include cycle: " + " -> ".join(str(p.relative_to(ROOT)) for p in (*stack, path))
    result = {path}
    for dependency in edges[path]:
        result.update(closure(dependency, (*stack, path)))
    return result


closures = {path: closure(path) for path in files}
# 公开语义只有 equ/math 一层：表达式式方程及其解释器、方程级控制已随层一起删除，
# 方程必须显式组装；保留内部 FvmExecution 这个有限体积后端名称。
for retired in ("include/babelsim/fvm.h", "include/babelsim/fvc.h",
                "include/babelsim/eqn.h", "src/discretization/fvm_expression.cpp",
                "src/discretization/equation_expression.cpp",
                "src/internal/equation_control.h"):
    assert not (ROOT / retired).exists(), retired
# The production algebra API is the backend-neutral equation/field API. The
# retired Eigen matrix assembly and solver interfaces must not return.
for retired in ("include/babelsim/assembly.h", "include/babelsim/linear_solver.h",
                "include/babelsim/distributed_solver.h", "src/backend/eigen_mpi.cpp",
                "src/backend/eigen_assembly.cpp", "src/backend/algebraic_multigrid.cpp",
                "src/backend/algebraic_multigrid.h", "src/algebra/linear_solver.cpp",
                "src/algebra/distributed_solver.cpp", "src/algebra/inplace_preconditioner.h"):
    assert not (ROOT / retired).exists(), retired
assert not re.search(r'\b(?:createFaceField|loadMethods|bool\s+loop\s*\()',
                     texts[ROOT / "include/babelsim/case.h"])
for path, text in texts.items():
    assert not re.search(r'\b(?:fvm|fvc)\s*::|namespace\s+(?:fvm|fvc)\b|'
                         r'babelsim/(?:fvm|fvc)\.h|\b(?:FvmTermKind|ScalarFvmTerm|VectorFvmTerm)\b', text), path
# Named fields are borrowed from Case. Do not silently copy them with plain auto.
# This deliberately allows explicit snapshots (const ScalarField old = U) and
# value results from mathematical expressions.
field_borrow = re.compile(
    r"\bauto\s+\w+\s*=\s*\w+\s*\.\s*(?:load|create|fields)\s*\.", re.S)
for folder in (ROOT / "src/physics", ROOT / "docs/examples", ROOT / "tests/external"):
    for path in folder.rglob("*.cpp"):
        assert not field_borrow.search(path.read_text()), (path, "use auto& for Case fields")
for name in ("mesh.h", "field.h"):
    assert all(path.name in {"mesh.h", "field.h", "vector.h"}
               for path in closures[ROOT / "include/babelsim" / name]), name

implementation_headers = {
    "runtime.h", "parallel.h", "mpi_support.h", "parallel_writer.h",
    "discrete_equation.h", "operators.h",
}
for name in implementation_headers:
    assert not (ROOT / "include/babelsim" / name).exists(), name
# include/ 自身提供全部项目头依赖，不能偷偷要求使用者再添加 -Isrc。
for path in (ROOT / "include").rglob("*.h"):
    assert all(dependency.is_relative_to(ROOT / "include")
               for dependency in closures[path]), path

# 应用只调用通用入口；各 Solver 在自己的 main.cpp 注册，不能回到集中名单。
launcher = texts[ROOT / "src/apps/babelsim_solve.cpp"]
assert "runApplication(argc, argv," in launcher
assert not re.search(r'SolverRegistration|SolverEntry|runHeat|runSimple|runTransport', launcher)
for path in (ROOT / "src/physics").glob("*/main.cpp"):
    assert len(re.findall(r'\bSolverRegistration\b', texts[path])) == 1, path

# 格式实现归 IO，MPI 生命周期归运行基础设施。
for path in (ROOT / "src/apps").glob("*.cpp"):
    for dependency in closures[path]:
        assert dependency.name not in implementation_headers, (path, dependency)
    assert not re.search(r'MPI_|ParallelContext|HaloExchange|\.data\(|std::ofstream|'
                         r'face_vertices|owned_cells', texts[path]), path

# RunTime 负责运行生命周期与时间推进；FVM 的装配/工作区不能重新回到这个文件。
runtime = texts[ROOT / "src/runtime/runtime.cpp"]
assert not re.search(r'Eigen::|SparseAssembly|DiscreteEquation|EquationTerm|gradient_workspace', runtime)
assert "integratedNormalGradient" not in texts[ROOT / "include/babelsim/math.h"]
assert "volumeScaledInverseDiagonal" not in texts[ROOT / "include/babelsim/equ.h"]
assert all(path.name != "runtime.h" for path in
           closures[ROOT / "src/discretization/fvm_execution.cpp"])

# FVM 前端只通过粗粒度 ComputeBackend 同步、归约和求解；具体 PETSc/MPI/装配
# 类型只能出现在后端实现中。这样更换后端不会修改数学表达或 FVM 离散源码。
fvm_execution = ROOT / "src/discretization/fvm_execution.cpp"
fvm_dependencies = closures[fvm_execution]
assert ROOT / "src/internal/compute_backend.h" in fvm_dependencies
backend = closures[ROOT / "src/backend/petsc_backend.cpp"]
assert any(path.name == "compute_backend.h" for path in backend)
assert any(path.name == "petsc_linear_system.h" for path in backend)
assert any(path.name == "parallel.h" for path in backend)
assert "MatSetPreallocationCOO" in texts[ROOT / "src/backend/petsc_linear_system.cpp"]
assert "KSPSolve" in texts[ROOT / "src/backend/petsc_linear_system.cpp"]
assert not (ROOT / "src/discretization/assembly.cpp").exists()
assert (ROOT / "src/backend/petsc_assembly_plan.cpp").exists()

# A dependency reached through another header is still a dependency of the caller.
# Core data, execution contracts, and local kernels cannot import a concrete backend.
allowed_private = {
    "apps": set(),
    "core": {"core", "internal"},
    "geometry": {"geometry", "core", "internal"},
    "internal": {"internal"},
    "parallel": {"parallel", "internal"},
    "backend": {"backend", "parallel", "internal"},
    "discretization": {"discretization", "internal"},
    "runtime": {"runtime", "internal", "io", "parallel"},
    "io": {"io", "internal", "parallel"},
}
core_headers = {"mesh.h", "field.h", "vector.h", "geometry.h", "solver_control.h"}
local_headers = core_headers | {"equ.h", "equation_control.h", "math.h", "methods.h",
                                "solver.h", "time.h", "time_discretization.h", "history.h"}
storage_headers = {"field_access.h", "mesh_access.h", "boundary_evaluation.h"}


def check_dependency(path, dependency):
    if dependency == path:
        return
    layer = path.relative_to(ROOT / "src").parts[0]
    if dependency.is_relative_to(ROOT / "include"):
        if layer in {"core", "geometry", "internal", "parallel", "backend"}:
            assert dependency.name in core_headers, (path, dependency)
        if layer == "discretization":
            assert dependency.name in local_headers, (path, dependency)
        return
    target = dependency.relative_to(ROOT / "src").parts[0]
    assert target in allowed_private[layer], (path, dependency)
    if layer in {"core", "geometry", "parallel"} and target == "internal":
        assert dependency.name in storage_headers, (path, dependency)
    if path.name == "compute_backend.h":
        assert dependency.name == "discrete_equation.h", (path, dependency)
    if layer in {"backend", "io"}:
        assert dependency.name != "fvm_execution.h", (path, dependency)


for path in files:
    if path.is_relative_to(ROOT / "src") and not path.is_relative_to(ROOT / "src/physics"):
        for dependency in closures[path]:
            check_dependency(path, dependency)

for check, caller, dependency in (
    (check_external, "include/babelsim/solver.h", "petscsys.h"),
    (check_external, "src/internal/compute_backend.h", "mpi.h"),
    (check_external, "src/discretization/gradients.cpp", "mpi.h"),
    (check_external, "src/discretization/field_math.cpp", "Eigen/Core"),
    (check_dependency, "src/backend/petsc_backend.cpp", ROOT / "src/runtime/runtime.h"),
    (check_dependency, "src/parallel/distributed_mesh.cpp", ROOT / "include/babelsim/mesh_io.h"),
    (check_dependency, "src/io/mesh_reader.cpp", ROOT / "src/discretization/operators.h"),
    (check_dependency, "src/discretization/diagnostics.cpp", ROOT / "src/parallel/parallel.h"),
):
    try:
        check(ROOT / caller, dependency)
    except AssertionError:
        continue
    raise AssertionError((caller, "accepted forbidden dependency", dependency))

assert not (ROOT / "src/internal/simple_discretization.h").exists()
assert not (ROOT / "src/discretization/simple_discretization.cpp").exists()


def check_solver(path, text, dependencies):
    # 本算法内的私有状态合法，但所有跨模块能力必须来自公开 Solver API。
    module = ROOT / "src/physics" / path.relative_to(ROOT / "src/physics").parts[0]
    for dependency in dependencies:
        allowed_model_interface = (dependency == ROOT / "src/physics/RANS/api.h" and
                                   module.name in {"simple", "transient_simple", "piso"})
        assert (dependency.is_relative_to(ROOT / "include") or
                dependency.is_relative_to(module) or allowed_model_interface), (path, dependency)
        assert dependency.name not in implementation_headers, (path, dependency)
    code = re.sub(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\])*"', '', text, flags=re.S)
    assert not re.search(r'\bdetail\s*::|MPI_|ParallelContext|HaloExchange|mutableData|'
                         r'\.(?:data|values|internal)\s*\(|SparseAssembly|'
                         r'\b(?:CSR|LDU|Eigen|owned_cells|owned_faces|ghost|communicator)\b', code), path


for path in files:
    if path.is_relative_to(ROOT / "src/physics"):
        check_solver(path, texts[path], closures[path])

# 负向验收：检查器本身必须拒绝曾经漏过的私有接口、存储访问和运行后端包含链。
momentum = ROOT / "src/physics/simple/main.cpp"
for body, dependency in (
    ('detail::fieldData(m_U)[0] = Vec3{};', None),
    ('detail::meshData(m_U.mesh());', None),
    ('m_U.mutableData();', None),
    ('', ROOT / "src/internal/field_access.h"),
    ('', ROOT / "src/runtime/runtime.h"),
    ('', ROOT / "src/discretization/operators.h"),
):
    try:
        check_solver(momentum, texts[momentum] + body,
                     closures[momentum] | ({dependency} if dependency else set()))
    except AssertionError:
        continue
    raise AssertionError("architecture guard accepted an internal dependency: " + body + str(dependency))

# 主 Solver 不操作底层对象；数值算法的修正循环不属于存储循环。
for path in list((ROOT / "src/physics").glob("*/main.cpp")) + [
        ROOT / "tests/examples/coupled_scalar.cpp", ROOT / "tests/external/solver.cpp"]:
    assert not re.search(r'MPI_|ParallelContext|HaloExchange|mutableData|\.data\(|'
                         r'RunTime|SparseAssembly', path.read_text()), path
# Each solver owns its complete algorithm in one main.cpp file. Runtime validation
# gathers only the parameters, fields and equation terms used by that function.
for module in ("simple", "transient_simple", "piso"):
    assert sorted(p.name for p in (ROOT / "src/physics" / module).iterdir()) == ["main.cpp"]
    text = texts[ROOT / "src/physics" / module / "main.cpp"]
    assert (re.search(r"(?:\.solve\(|equ::solve\()", text)) and "problem.equation(" in text
    assert "solveIncompressible" not in text
    if module == "piso":
        # Total-pressure Rhie-Chow form: pressure-free HbyA plus temporal
        # correction, then the flux of the actual assembled pressure matrix.
        assert "math::flux(HbyA, pressureOptions)" in text
        assert "equ::ScalarDiffusion pressureEquation" in text
        assert "phi = phiH + pressureEquation.faceFlux()" in text
        assert "rAUf * temporalFlux" in text
    else:
        assert re.search(r"math::interpolate\(rAU \* gradP(?:, pressureOptions)?\)", text)
    assert "coupling::" not in text
assert "while (time.value() < time.end())" in texts[ROOT / "src/physics/transient_simple/main.cpp"]
for path, text in texts.items():
    assert not re.search(r"\b(?:ModuleDescription|ConfigurationDescription|read\.config\()", text), path
# The model contract has no data or transport implementation.
model_api = texts[ROOT / "src/physics/RANS/api.h"]
assert "virtual TransportResult solveTransport(const ScalarField& kinematics) = 0" in model_api
assert "equ::" not in model_api
for name in ("k_omega", "k_epsilon", "spalart_allmaras"):
    text = texts[ROOT / "src/physics/RANS" / (name + ".cpp")]
    assert "equ::solve" in text and "equ::ddt" in text
    assert '#include "model.h"' not in text
for name in ("thermal.h", "transport.h", "simple.h", "simple_control.h",
             "transient_simple.h", "equation.h", "solvers.h"):
    assert not (ROOT / "include/babelsim" / name).exists(), name

# Runtime is silent; Physics chooses when to call an opt-in IO reporter.
for path in (ROOT / "src/runtime").glob("*.cpp"):
    assert not re.search(r'std::(?:cout|cerr|clog)|\b(?:printf|fprintf|puts)\s*\(', texts[path]), path
for path in (ROOT / "include/babelsim/monitor.h", ROOT / "src/io/monitor.cpp",
             ROOT / "src/runtime/monitor.cpp"):
    assert not re.search(r'SimpleProgress|SimpleControl|rans::|relativeResidual|tolerance|\.converged\(',
                         re.sub(r'//[^\n]*', '', texts[path])), path
for path in (ROOT / "src/physics").rglob("*.cpp"):
    assert not re.search(r'\beqn::|\.loop\s*\(|diagnostics::report', texts[path]), path
    assert not re.search(r'std::(?:cout|cerr|clog)|primaryProcess\s*\(|return\s+[02]\s*;', texts[path]), path
    assert not re.search(r'math::(?:copy|history|saveOld|createHomogeneousField)|equ::response', texts[path]), path

print(f"architecture_test: {len(files)} sources/headers, acyclic includes and layer boundaries passed")
