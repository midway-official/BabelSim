#!/usr/bin/env python3
"""Run paired CPU-only benchmarks sequentially and retain compact evidence.

The work directory is temporary. After each successful field comparison, mesh
exports and full result fields are deleted. The JSON output contains inputs,
hashes, commands, step timing, validation and field-error statistics.
"""
import argparse
import csv
import datetime
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile

import benchmark_backend as bench
from analyze_backend_study import check_foam
from time_backend_study import sha

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"


def save(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def run(arguments, env):
    command = list(map(str, arguments))
    print("RUN", " ".join(command), flush=True)
    subprocess.run(command, cwd=ROOT, env=env, check=True)


def validate_babel(trial, config, ranks):
    import re
    reports = [json.loads(p.read_text()) for p in sorted(trial.glob("rank-*.json"))]
    if len(reports) != ranks or sum(p["partition"]["ownedCells"] for p in reports) != config["cells"]:
        raise ValueError("BabelSim performance rank/cell coverage mismatch")
    log = (trial / "log").read_text()
    steps = []
    for match in re.finditer(r"^PISO \d+ (.*\btime=\S+.*)$", log, re.M):
        values = dict(item.split("=", 1) for item in match[1].split() if "=" in item)
        steps.append(values)
    if len(steps) != config["steps"]:
        raise ValueError("BabelSim time-step count mismatch")
    for index, step in enumerate(steps, 1):
        if (step["accepted"] != "true" or step["converged"] != "true" or step["linear"] != "ok"
                or abs(float(step["time"]) - index * config["dt"]) > 1e-12):
            raise ValueError(f"BabelSim rejected or failed time step {index}")
        mass_limit = 1e-7 if "turbulence" in config else 1e-5
        if float(step["mass"]) > mass_limit:
            raise ValueError(f"BabelSim continuity threshold exceeded at step {index}")
        if int(step["correctors"]) != (1 if "turbulence" in config else 2):
            raise ValueError("BabelSim pressure-correction work differs from the scaling profile")
    # The scaling profile performs one initial projection, then three velocity
    # components, the configured pressure corrections and each transported scalar.
    expected_solves = 1 + sum(int(step["correctors"]) for step in steps) + (
        5 if "turbulence" in config else 3) * config["steps"]
    for report in reports:
        if (report["status"] != "converged" or report["ranks"] != ranks
                or report["reportedIterationIntervals"] != config["steps"] - 1
                or report["linearSolves"] != expected_solves
                or report["trueResidualChecks"] < report["linearSolves"]):
            raise ValueError("BabelSim incomplete residual checks or unsuccessful solve")
        if any(eq["lastStatus"] != "converged" for eq in report["local"]["equationSystems"]):
            raise ValueError("BabelSim final linear equation did not converge")
    return {"acceptedSteps": len(steps), "linearSolvesPerRank": expected_solves,
            "steps": steps, "performanceByRank": reports}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "build/babelsim-solve")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--work", type=Path, help="new, empty temporary workspace")
    parser.add_argument("--ranks", type=int, nargs="+", choices=(1, 2, 4, 8), default=[1, 2, 4, 8])
    parser.add_argument("--cases", nargs="+", choices=("cavity", "cylinder"), default=["cavity", "cylinder"])
    parser.add_argument("--cavity-steps", type=int, default=120)
    parser.add_argument("--cylinder-steps", type=int, default=60)
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--cpus", default="2,4,6,8,10,12,14,16")
    args = parser.parse_args()
    if args.repeat < 1 or min(args.cavity_steps, args.cylinder_steps) < 3:
        parser.error("need at least one repeat and three steps per case")
    args.binary = args.binary.resolve(strict=True)
    args.output = args.output.resolve()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists():
        parser.error("output already exists, choose a new evidence file")
    if args.work:
        work = args.work.resolve()
        work.mkdir(parents=True, exist_ok=False)
    else:
        work = Path(tempfile.mkdtemp(prefix="babelsim-comparison-"))
    (work / ".backend-comparison").write_text(str(args.output) + "\n")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    env.setdefault("HWLOC_COMPONENTS", "-gl")
    os.environ.update(env)
    source_paths = sorted(set(ROOT.glob("src/**/*")) | set(ROOT.glob("include/**/*")))
    source_hashes = {str(p.relative_to(ROOT)): sha(p) for p in source_paths if p.is_file()}
    source_hashes["Makefile"] = sha(ROOT / "Makefile")
    result = {
        "status": "running", "start": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "binarySHA256": sha(args.binary), "sourceSHA256": source_hashes,
        "gitCommit": bench.run_text(["git", "rev-parse", "HEAD"]),
        "host": bench.host_metadata(), "build": bench.build_metadata(),
        "environment": {name: env.get(name) for name in (
            "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "HWLOC_COMPONENTS")},
        "scriptsSHA256": {p.name: sha(p) for p in (
            Path(__file__), TOOLS / "prepare_backend_study.py", TOOLS / "prepare_backend_foam.py",
            TOOLS / "time_backend_study.py", TOOLS / "compare_backend_case_fields.py",
            TOOLS / "analyze_backend_study.py", TOOLS / "benchmark_backend.py")},
        "metric": "monotonic wall time from first to penultimate completed time-step report",
        "outputExcluded": True, "initializationExcluded": True, "repeat": args.repeat,
        "cases": {}, "measurements": [],
    }
    save(args.output, result)
    try:
        for case in args.cases:
            steps = args.cavity_steps if case == "cavity" else args.cylinder_steps
            for profile in ("long", "scaling"):
                run([sys.executable, TOOLS / "prepare_backend_study.py", work, case,
                     "--steps", steps, "--profile", profile], env)
            folder = work / "scaling" / case
            config = json.loads((folder / "inputs.json").read_text())
            result["cases"][case] = {
                "inputs": config,
                "dictionaries": {str(p.relative_to(folder)): p.read_text()
                                 for p in sorted(folder.rglob("*"))
                                 if p.suffix in (".bs", ".field")},
            }
            check = subprocess.run([str(args.binary), "-case", str(folder), "-check"],
                                   cwd=ROOT, env=env, text=True, capture_output=True)
            result["cases"][case]["initializationCheck"] = {
                "exitCode": check.returncode, "output": check.stdout + check.stderr}
            save(args.output, result)
            if check.returncode:
                raise RuntimeError(f"{case} initialization check failed: {check.stdout}{check.stderr}")
            shutil.rmtree(work / "long" / case)
            for ranks in args.ranks:
                run(["openfoam", "-c", shlex.join(map(str, (
                    sys.executable, TOOLS / "prepare_backend_foam.py", work, case,
                    "--profile", "scaling", "--ranks", ranks)))], env)
                foam_info = json.loads((folder / "foam/mesh.json").read_text())
                for repeat in range(1, args.repeat + 1):
                    labels = {"babelsim": f"babelsim-r{ranks}-n{repeat}",
                              "openfoam": f"foam-r{ranks}-n{repeat}"}
                    pair = {"case": case, "ranks": ranks, "repeat": repeat,
                            "openfoamInputs": foam_info}
                    # No other solver, decomposition or compilation runs here.
                    for software in ("babelsim", "openfoam"):
                        command = [sys.executable, TOOLS / "time_backend_study.py", work, case,
                                   "foam" if software == "openfoam" else args.binary,
                                   labels[software], "--profile", "scaling", "--ranks", ranks,
                                   "--cpus", args.cpus]
                        if software == "openfoam":
                            command = ["openfoam", "-c", shlex.join(map(str, command))]
                        run(command, env)
                        trial = work / "scaling/runs" / f"{case}-{labels[software]}"
                        timing = json.loads((trial / "timing.json").read_text())
                        validation = (check_foam((trial / "log").read_text(), config, ranks)
                                      if software == "openfoam" else validate_babel(trial, config, ranks))
                        if software == "openfoam" and not validation["passed"]:
                            raise ValueError("OpenFOAM residual or continuity validation failed")
                        pair[software] = {"timing": timing, "validation": validation,
                                          "logSHA256": sha(trial / "log")}
                    pair["speedupOfBabelsim"] = (pair["openfoam"]["timing"]["computeSeconds"] /
                                                  pair["babelsim"]["timing"]["computeSeconds"])
                    comparison = work / "comparison.json"
                    command = [sys.executable, TOOLS / "compare_backend_case_fields.py", folder,
                               labels["babelsim"], folder,
                               work / "scaling/runs" / f"{case}-{labels['openfoam']}",
                               "--ranks", ranks, "--output", comparison]
                    if case == "cavity":
                        command.append("--pressure-demean")
                    else:
                        command += ["--fields", "U", "p", "k", "omega", "mut"]
                    run(command, env)
                    pair["fieldComparison"] = json.loads(comparison.read_text())
                    result["measurements"].append(pair)
                    save(args.output, result)
                    print(f"DONE {case} ranks={ranks} repeat={repeat} "
                          f"OF/BabelSim={pair['speedupOfBabelsim']:.3f}", flush=True)
                    shutil.rmtree(folder / "results" / labels["babelsim"])
                    for label in labels.values():
                        shutil.rmtree(work / "scaling/runs" / f"{case}-{label}")
                shutil.rmtree(folder / "foam")
            shutil.rmtree(folder)
        result["status"] = "complete"
        result["end"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
        save(args.output, result)
        with args.output.with_suffix(".csv").open("w", newline="") as stream:
            columns = ["case", "ranks", "repeat", "computeIntervals", "babelsimSeconds", "openfoamSeconds", "speedup"]
            writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
            writer.writeheader()
            for pair in result["measurements"]:
                writer.writerow(dict(case=pair["case"], ranks=pair["ranks"], repeat=pair["repeat"],
                    computeIntervals=pair["babelsim"]["timing"]["computeIntervals"],
                    babelsimSeconds=pair["babelsim"]["timing"]["computeSeconds"],
                    openfoamSeconds=pair["openfoam"]["timing"]["computeSeconds"],
                    speedup=pair["speedupOfBabelsim"]))
        shutil.rmtree(work)
    except BaseException as error:
        result.update(status="failed", error=str(error), temporaryWorkspace=str(work))
        save(args.output, result)
        raise
    print(args.output, flush=True)


if __name__ == "__main__":
    main()
