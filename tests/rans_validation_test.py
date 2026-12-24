"""Model-equation verification, homogeneous decay, and SIMPLE/PISO integration.

The decay oracle is derived from the published transport equations independently
of the C++ discretization. These are equation verification tests, not a claim of
general wall-flow validation for high-Re models without a wall-function workflow.
"""
import csv
import argparse
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
BASE = Path(tempfile.mkdtemp(prefix="babelsim-rans-validation-"))
ENV = dict(os.environ, TMPDIR="/tmp")
parser = argparse.ArgumentParser()
parser.add_argument("--solver", type=Path, required=True)
parser.add_argument("--equations", type=Path, required=True)
args = parser.parse_args()
SOLVER = args.solver.resolve()
EQUATIONS = args.equations.resolve()


def block(header, entries):
    body = "".join(f"    {key} {value}\n" for key, value in entries)
    return f"{header} {{\n{body}}}\n"


def set_block_value(path, header, key, value):
    text = path.read_text()
    pattern = re.compile(rf"(?ms)^({re.escape(header)}\s*\{{\n)(.*?)(^\}})")
    match = pattern.search(text)
    if match is None:
        text += ("\n" if text and not text.endswith("\n") else "") + block(header, [(key, value)])
    else:
        body = match.group(2)
        setting = re.compile(rf"(?m)^(\s*{re.escape(key)}\s+).*$")
        if setting.search(body):
            body = setting.sub(lambda found: found.group(1) + str(value), body, count=1)
        else:
            body += f"    {key} {value}\n"
        text = text[:match.start()] + match.group(1) + body + match.group(3) + text[match.end():]
    path.write_text(text)


def remove_block_values(path, header, keys):
    text = path.read_text()
    pattern = re.compile(rf"(?ms)^({re.escape(header)}\s*\{{\n)(.*?)(^\}})")
    match = pattern.search(text)
    if match is None:
        return
    body = "\n".join(
        line for line in match.group(2).splitlines()
        if not line.strip() or line.strip().split(maxsplit=1)[0] not in keys
    )
    if body:
        body += "\n"
    path.write_text(text[:match.start()] + match.group(1) + body +
                    match.group(3) + text[match.end():])


def run(case, ranks, label, expected=0, executable="babelsim-solve"):
    binary = EQUATIONS if executable == "rans_equations_test" else SOLVER
    command = ["mpirun", "-np", str(ranks), str(binary)]
    command += [str(case)] if executable == "rans_equations_test" else ["-case", str(case), "-run", label]
    result = subprocess.run(command, cwd=ROOT, env=ENV, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=240)
    (BASE / (case.name + "-" + label + ".log")).write_text(result.stdout)
    assert result.returncode == expected, (command, result.returncode, result.stdout[-4000:])
    return result.stdout


def field(name, kind, value, boundary="zeroGradient"):
    patches = ["hot", "cold", "lower", "upper", "front", "back"]
    entries = "\n".join(f"    {p} {{ type {boundary}" +
        (f" value ({value})" if boundary == "fixedValue" else "") + " }" for p in patches)
    return (f"field {name}\n{{\ntype {kind}\nlocation cell\ninternal uniform ({value})\n"
            f"boundary\n{{\n{entries}\n}}\n}}\n")


def case(label, model, method="euler", dt=0.01, end=0.1, fixed=False, clipping=False,
         include_pressure=True):
    target = BASE / label
    shutil.copytree(ROOT / "cases/heat", target, ignore=shutil.ignore_patterns("results", "post"))
    path = target / "case.bs"
    path.write_text(path.read_text().replace("solver heat", "solver " +
        ("simple" if method == "steady" else "transientSimple")) + "\nghostLayers 3\n")
    equation_names = ["momentum"]
    if include_pressure:
        equation_names.append("pressureCorrection")
    if model == "SA":
        equation_names.append("nuTildaTransport")
    elif model == "kOmega":
        equation_names.extend(["kTransport", "omegaTransport"])
    elif model == "kEpsilon":
        equation_names.extend(["kTransport", "epsilonTransport"])
    methods = [f"time {method}\n"]
    for name in equation_names:
        methods.append(block(f"equation {name}", [
            ("interpolation", "linear"), ("gradient", "leastSquares"),
            ("convection", "upwind"), ("diffusion", "orthogonal")]))
    (target / "numerics/methods.bs").write_text("\n".join(methods))
    (target / "control.bs").write_text(f"startTime 0\nendTime {end}\ndeltaT {dt}\n")
    (target / "output.bs").write_text("directory results\nrun final\nwriteInterval 100000\n")
    solution = ""
    for name in equation_names:
        solution += block(f"linearSolver {name}", [
            ("method", "bicgstab"), ("preconditioner", "blockJacobi"),
            ("absoluteTol", "1e-14"), ("relativeTol", "1e-12"),
            ("maxIterations", 2000)])
    solution = block("coupling", [
        ("maxIterations", 40 if clipping else 3000),
        ("velocityRelaxation", 0.7),
        ("pressureRelaxation", 0.3),
    ]) + solution
    convergence = [("velocity", "1e-9"), ("continuity", "1e-9"),
                   ("pressureCorrection", "1e-9"), ("momentum", "1e-9")]
    if model != "none": convergence.append(("turbulence", "1e-10"))
    solution += block("convergence", convergence)
    if model != "none": solution += block("turbulence", [("relaxation", "0.7")])
    (target / "numerics/solution.bs").write_text(solution)
    physics = f"density 1\ndynamicViscosity 0.01\nturbulenceModel {model}\n"
    if model == "SA":
        physics += (
            "saNuTildaMin 1e-14\nsaWallDistanceMin 1e-12\n"
            "saCb1 0.1355\nsaCb2 0.622\nsaSigma 0.6666666666666666\n"
            "saKappa 0.41\nsaCw2 0.3\nsaCw3 2\nsaCv1 7.1\n"
            "saCt3 1.2\nsaCt4 0.5\nsaCw1 3.2390678167757287\n")
    elif model == "kOmega":
        physics += (
            "kMin 1e-12\nomegaMin 1e-12\nmaxTurbulentViscosityRatio 1e5\n"
            "kOmegaBetaStar 0.09\nkOmegaBeta 0.075\nkOmegaGamma 0.5555555555555556\n"
            "kOmegaSigmaK 0.5\nkOmegaSigmaOmega 0.5\n")
    elif model == "kEpsilon":
        minimum = "1" if clipping else "1e-12"
        physics += (
            f"kMin {minimum}\nepsilonMin {minimum}\nkEpsilonCmu 0.09\n"
            "kEpsilonC1 1.44\nkEpsilonC2 1.92\nkEpsilonSigmaK 1\n"
            "kEpsilonSigmaEpsilon 1.3\n")
    (target / "physics/thermal.bs").write_text(physics)
    for name, kind, value in [("U","vector","0 0 0"),("p","scalar","1"),
        ("k","scalar","1"),("omega","scalar","1"),("epsilon","scalar","1"),
        ("nuTilda","scalar","0.3"),("wallDistance","scalar","0.5")]:
        bc = "fixedValue" if name == "U" or (fixed and name not in ("p","wallDistance")) else "zeroGradient"
        (target / "fields/initial" / (name + ".field")).write_text(field(name,kind,value,bc))
    return target


def values(case, label, name):
    result = {}
    for path in sorted((case / "results" / label).glob("rank-*/" + name + ".csv")):
        for row in csv.DictReader(path.open()):
            key = int(row["global_id"])
            assert key not in result
            result[key] = float(row["value0"])
    assert len(result) == 32, (case, label, name, len(result))
    return result


def sa_rhs(nu):
    chi = nu/0.01
    fv1 = chi**3/(chi**3+7.1**3)
    fv2 = 1-chi/(1+chi*fv1)
    ft2 = 1.2*math.exp(-0.5*chi**2)
    st = max(nu*fv2/(0.41**2*0.5**2), 1e-30)
    r = max(0, min(nu/(st*0.41**2*0.5**2), 10))
    g = r+0.3*(r**6-r)
    fw = g*(65/(g**6+64))**(1/6)
    cw1 = 0.1355/0.41**2+(1+0.622)/(2/3)
    return 0.1355*(1-ft2)*st*nu - (cw1*fw-0.1355*ft2/0.41**2)*nu**2/0.5**2


def exact(model, end):
    if model == "kOmega":
        return {"omega": 1/(1+0.075*end), "k": (1+0.075*end)**(-0.09/0.075)}
    if model == "kEpsilon":
        k = (1+0.92*end)**(-1/0.92)
        return {"k": k, "epsilon": k**1.92}
    nu, steps = 0.3, 20000
    h = end/steps
    for _ in range(steps):
        a = sa_rhs(nu); b = sa_rhs(nu+h*a/2)
        c = sa_rhs(nu+h*b/2); d = sa_rhs(nu+h*c)
        nu += h*(a+2*b+2*c+d)/6
    return {"nuTilda": nu}


def use_piso(fixture):
    path = fixture / "case.bs"
    path.write_text(path.read_text().replace("solver transientSimple", "solver piso"))
    path = fixture / "numerics/solution.bs"
    set_block_value(path, "coupling", "maxIterations", 1)
    set_block_value(path, "coupling", "nCorrectors", 1)
    set_block_value(path, "coupling", "initializePotentialFlow", "false")
    set_block_value(path, "coupling", "consistentPressureCorrection", "false")
    set_block_value(path, "turbulence", "coupling", "iterated")
    set_block_value(path, "turbulence", "correctors", 3000)
    remove_block_values(path, "coupling", {"pressureRelaxation"})
    remove_block_values(path, "convergence", {"velocity", "momentum", "pressureCorrection"})


summary = {"evidence": str(BASE), "decay": [], "steady": []}
print("RANS evidence:", BASE, flush=True)
for model in ("SA", "kOmega", "kEpsilon"):
    fixture = case("coefficients-" + model, model, dt=0.001, end=0.001,
                   include_pressure=False)
    for ranks in (1,2,4):
        run(fixture, ranks, f"coefficients-{model}-{ranks}", executable="rans_equations_test")
    reference = exact(model, 0.1)
    for method in ("euler", "bdf2"):
        errors = []
        for dt in (0.01, 0.005, 0.0025):
            fixture = case(f"decay-{model}-{method}-{dt}", model, method, dt)
            run(fixture, 1, "serial")
            error = max(abs(v-reference[name]) for name in reference
                        for v in values(fixture,"serial",name).values())
            errors.append(error)
            if dt == 0.005:
                for ranks in (2,4):
                    run(fixture,ranks,f"np{ranks}")
                    for name in reference:
                        a, b = values(fixture,"serial",name), values(fixture,f"np{ranks}",name)
                        assert max(abs(a[i]-b[i]) for i in a) < 1e-9
            # One momentum pass must still converge relaxed model transport at
            # the same time level. Compare to the independently iterated solver.
            use_piso(fixture)
            for ranks in ((1,2,4) if dt == 0.005 else (1,)):
                label = f"piso-np{ranks}"
                run(fixture, ranks, label)
                for name in reference:
                    a, b = values(fixture,"serial",name), values(fixture,label,name)
                    assert max(abs(a[i]-b[i]) for i in a) < 2e-8, (model,method,dt,ranks,name)
        ratios = [errors[i]/errors[i+1] for i in (0,1)]
        assert min(ratios) > (1.8 if method == "euler" else 3.2), (model,method,errors,ratios)
        row = dict(model=model,method=method,errors=errors,ratios=ratios)
        summary["decay"].append(row)
        print(json.dumps(row), flush=True)

for model in ("none","SA","kOmega","kEpsilon"):
    fixture = case("steady-"+model,model,"steady",fixed=True)
    for ranks in (1,2,4):
        text = run(fixture,ranks,f"np{ranks}")
        assert "converged=true" in text
        if ranks > 1:
            for name in ({"SA":["nuTilda","mut"],"kOmega":["k","omega","mut"],
                          "kEpsilon":["k","epsilon","mut"],"none":["p"]}[model]):
                a,b = values(fixture,"np1",name),values(fixture,f"np{ranks}",name)
                assert max(abs(a[i]-b[i]) for i in a) < 1e-8
    summary["steady"].append(model)

fixture = case("clipping-rejection","kEpsilon",dt=1,end=1,clipping=True)
for ranks in (1,2,4):
    text = run(fixture,ranks,f"np{ranks}",expected=2)
    assert "converged=true" not in text
    assert max(map(float,re.findall(r"rTurb=([0-9.eE+-]+)",text))) > 1e-4
    assert not (fixture / "results" / f"np{ranks}").exists()

use_piso(fixture)
path = fixture / "numerics/solution.bs"
for ranks in (1,2,4):
    run(fixture, ranks, f"piso-np{ranks}", expected=2)
    assert not (fixture / "results" / f"piso-np{ranks}").exists()

fixture = case("piso-linear-rejection", "kOmega", dt=0.01, end=0.01, fixed=True)
use_piso(fixture)
path = fixture / "numerics/solution.bs"
set_block_value(path, "linearSolver kTransport", "preconditioner", "jacobi")
set_block_value(path, "linearSolver kTransport", "maxIterations", 1)
for ranks in (1,2,4):
    text = run(fixture, ranks, f"np{ranks}", expected=2)
    assert "linear=inexact" in text and "converged=true" not in text
    assert not (fixture / "results" / f"np{ranks}").exists()

# Standard segregated PISO: one unrelaxed turbulence update per physical
# step. Compare against the independently derived sequential BDF2 recurrence;
# pre-solve nonlinear residuals are diagnostics, not a linear-solve gate.
fixture = case("piso-segregated-komega", "kOmega", "bdf2", dt=0.01, end=0.03)
use_piso(fixture)
path = fixture / "numerics/solution.bs"
set_block_value(path, "turbulence", "relaxation", 1)
set_block_value(path, "turbulence", "coupling", "segregated")
set_block_value(path, "turbulence", "correctors", 1)
set_block_value(path, "coupling", "initializePotentialFlow", "true")
w_old = k_old = 1.0
w_older = k_older = 1.0
for step in range(3):
    a0 = 100.0 if step == 0 else 150.0
    w_rhs = 100*w_old if step == 0 else 200*w_old-50*w_older
    k_rhs = 100*k_old if step == 0 else 200*k_old-50*k_older
    w_new = w_rhs/(a0+0.075*w_old)
    k_new = k_rhs/(a0+0.09*w_new)
    w_older, w_old = w_old, w_new
    k_older, k_old = k_old, k_new
for ranks in (1, 2, 4):
    text = run(fixture, ranks, f"np{ranks}")
    assert "turbulenceSettled=false" in text
    for name, expected in (("omega", w_old), ("k", k_old)):
        assert max(abs(v-expected) for v in values(fixture, f"np{ranks}", name).values()) < 1e-9

# An omega floor must also protect the viscosity closure from a huge k/omega.
fixture = case("komega-viscosity-bound", "kOmega", dt=0.001, end=0.001)
use_piso(fixture)
path = fixture / "numerics/solution.bs"
set_block_value(path, "turbulence", "relaxation", 1)
set_block_value(path, "turbulence", "coupling", "segregated")
set_block_value(path, "turbulence", "correctors", 1)
path = fixture / "physics/thermal.bs"
path.write_text(re.sub(r"(?m)^maxTurbulentViscosityRatio\s+.*$",
    "maxTurbulentViscosityRatio 10", path.read_text()))
(fixture / "fields/initial/omega.field").write_text(field("omega", "scalar", "1e-20"))
for ranks in (1, 2, 4):
    run(fixture, ranks, f"np{ranks}")
    assert max(values(fixture, f"np{ranks}", "mut").values()) <= 0.1*(1+1e-10)
    assert min(values(fixture, f"np{ranks}", "omega").values()) > 0

path = fixture / "numerics/solution.bs"
set_block_value(path, "turbulence", "relaxation", "0.7")
text = run(fixture, 1, "invalid-relaxation", expected=1)
assert "requires turbulence.relaxation 1" in text
summary["segregated_piso"] = "sequential BDF2 recurrence, viscosity bound, relaxation validation: passed"

# Grouping the model's iterations must change work scheduling, not time history
# or the converged discrete state. Cover all three closures and MPI partitions.
grouped = []
for model in ("SA", "kOmega", "kEpsilon"):
    fixture = case("grouped-piso-" + model, model, method="bdf2", dt=0.01, end=0.03)
    use_piso(fixture)
    path = fixture / "numerics/solution.bs"
    set_block_value(path, "coupling", "maxIterations", 200)
    for key in ("velocity", "momentum", "pressureCorrection"):
        set_block_value(path, "convergence", key, "1e-9")
    set_block_value(path, "turbulence", "correctors", 1)
    base_settings = path.read_text()
    reference_log = run(fixture, 1, "reference")
    names = {"SA": ["nuTilda", "mut"], "kOmega": ["k", "omega", "mut"],
             "kEpsilon": ["k", "epsilon", "mut"]}[model]
    reference = {name: values(fixture, "reference", name) for name in names}
    reference_passes = sum(map(int, re.findall(r"^PISO (\d+) .*converged=true", reference_log, re.M)))
    for ranks in (1, 2, 4):
        path.write_text(base_settings)
        set_block_value(path, "turbulence", "correctors", 4)
        text = run(fixture, ranks, f"grouped-np{ranks}")
        completed = re.findall(r"^PISO (\d+) .*converged=true", text, re.M)
        assert len(completed) == 3 and "linear=inexact" not in text
        assert sum(map(int, completed)) < reference_passes, (model, ranks)
        for name, expected in reference.items():
            actual = values(fixture, f"grouped-np{ranks}", name)
            assert max(abs(actual[i] - expected[i]) for i in actual) < 1e-8, (model, ranks, name)
    path.write_text(base_settings)
    set_block_value(path, "turbulence", "correctors", 0)
    run(fixture, 1, "invalid-corrector-limit", expected=1)
    grouped.append(model)
summary["grouped_piso"] = dict(models=grouped, ranks=[1, 2, 4], steps=3,
                               history_and_state="matched one-correction reference")

(BASE / "summary.json").write_text(json.dumps(summary,indent=2))
print("rans_validation_test: published terms, temporal order, SIMPLE/PISO 1/2/4 ranks and clipping/linear rejection passed",flush=True)
