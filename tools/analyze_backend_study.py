#!/usr/bin/env python3
"""Verify step work and compare timing and owned-cell fields for the backend study."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import statistics

import numpy as np

from time_backend_study import sha


def check_foam(log, cfg, ranks=8):
    blocks = re.split(r"^Time = (\S+)", log, flags=re.M)
    assert len(blocks) == 2 * cfg["steps"] + 1 and re.search(rf"nProcs\s*:\s*{ranks}\b", log)
    mass, final_p, residuals = [], [], []
    iterations, skipped = {}, {}
    rel = .1 if "turbulence" in cfg else .05
    for step, (time, block) in enumerate(zip(blocks[1::2], blocks[2::2]), 1):
        assert abs(float(time) - step * cfg["dt"]) < 1e-12
        solves = re.findall(r"Solving for (\w+), Initial residual = ([^,]+), "
                            r"Final residual = ([^,]+), No Iterations (\d+)", block)
        names = ["Ux", "Uy", "Uz", "p", "p"]
        if "turbulence" in cfg:
            names.extend(["k", "omega"])
        assert sorted(r[0] for r in solves) == sorted(names), (step, solves)
        pressure = 0
        for var, start, end, its in solves:
            assert np.isfinite([float(start), float(end)]).all()
            iterations[var] = iterations.get(var, 0) + int(its)
            skipped[var] = skipped.get(var, 0) + int(its == "0")
            target = 1e-5
            if var == "p":
                target = 1e-6 if pressure else max(1e-6, rel * float(start))
                if pressure:
                    final_p.append(float(end))
                pressure += 1
            residuals.append(float(end) / target)
        local = re.findall(r"sum local = ([^,]+)", block)
        assert len(local) == 2
        mass.append(float(local[-1]))
    assert np.isfinite(residuals + mass).all()
    return dict(maxFinalPressure=max(final_p), maxMass=max(mass), skipped=skipped,
                iterations=iterations,
                linearFailures=sum(v > 1.00001 for v in residuals),
                maxResidualRatio=max(residuals), linearSolves=len(residuals),
                passed=max(residuals) <= 1.00001 and max(mass) <= 1e-7)


def check_babel(trial, log, cfg, folder):
    ranks = [json.loads(p.read_text()) for p in sorted(trial.glob("rank-*.json"))]
    assert [j["rank"] for j in ranks] == list(range(8))
    assert sum(j["partition"]["ownedCells"] for j in ranks) == cfg["cells"]
    steps = re.findall(r"^(?:PISO|Transient SIMPLE) (\d+) (.*converged=true.*)$", log, re.M)
    assert len(steps) == cfg["steps"]
    passes = sum(int(it) for it, _ in steps)
    piso = (folder / "case.bs").read_text().strip() == "solver piso"
    solution = (folder / "numerics/solution.bs").read_text()

    def setting(key, default=0):
        match = re.search(rf"^\s*{key}\s+(\w+)", solution, re.M)
        return int(match[1]) if match else default

    initial = (setting("initialNonOrthogonalCorrections") + 1
               if "initializePotentialFlow true" in solution else 0)
    correctors = setting("nCorrectors", 1)
    maximum = setting("maxCorrectors", correctors)
    tolerance = re.search(r"^\s*coupling\s+([0-9.eE+-]+)$", solution, re.M)
    counts = Counter()
    if piso:
        assert passes == len(steps)
        counts = Counter(int(re.search(r"correctors=(\d+)", line)[1]) for _, line in steps)
        assert all(correctors <= used <= maximum for used in counts)
    pressure_count = ((setting("nonOrthogonalCorrections") + 1) *
                      (sum(n * freq for n, freq in counts.items()) if piso else passes))
    expected = initial + pressure_count + (3 + (2 if "turbulence" in cfg else 0)) * passes
    for j in ranks:
        assert (j["status"] == "converged" and j["ranks"] == 8 and
                j["partition"]["globalCells"] == cfg["cells"] and
                j["reportedIterationIntervals"] == passes - 1 and
                j["linearSolves"] == expected and j["trueResidualChecks"] >= expected and
                j["outputWrites"] == 2)
        assert all(s["lastStatus"] == "converged" for s in j["local"]["equationSystems"])
    mass, coupling = [], []
    settled = 0
    for i, (_, line) in enumerate(steps, 1):
        values = dict(token.split("=", 1) for token in line.split() if "=" in token)
        assert values["linear"] == "ok" and float(values["mass"]) <= 1e-8
        mass.append(float(values["mass"]))
        if piso:
            assert values["accepted"] == "true"
            coupling.append(float(values["rCoupling"]))
            if tolerance:
                assert coupling[-1] <= float(tolerance[1])
            settled += values["turbulenceSettled"] == "true"
            assert abs(float(values["time"]) - i * cfg["dt"]) < 1e-12
        else:
            assert max(float(values[key]) for key in ["dU", "dP", "rU"]) <= 1e-6
    metrics = {k: max(j[k] for j in ranks) for k in (
        "caseSetupSeconds", "solverComputeSeconds", "iterationComputeSeconds", "outputSeconds",
        "linearSolveSeconds", "globalReductionSeconds", "haloSeconds", "matrixUpdateSeconds",
        "krylovIterations", "haloExchanges", "globalReductions", "trueResidualChecks",
        "preconditionerRetries", "matrixValueUpdates", "rhsOnlySolves",
        "preconditionerSetups", "residualCheckSeconds", "haloBytes")}
    metrics["pressureSolves"] = pressure_count
    pressure = [s for j in ranks for s in j["local"]["equationSystems"]
                if s["identity"] == ("scalar:pressureCorrection:p" if piso
                                     else "scalar:pressureCorrection:pPrime")]
    assert len(pressure) == 8 and all(p["linearSolves"] == metrics["pressureSolves"] for p in pressure)
    if piso:
        metrics["maxCoupling"] = max(coupling)
        metrics["correctors"] = dict(sorted(counts.items()))
        if "turbulence" in cfg:
            metrics["turbulenceSettledSteps"] = settled
    return dict(metrics, passed=True, passes=passes, maxMass=max(mass), linearSolves=expected,
                pressureSeconds=max(s["solveSeconds"] for s in pressure),
                pressureIterations=pressure[0]["krylovIterations"],
                pressureRhsOnly=pressure[0]["rhsOnlySolves"])


def read_run(folder, label, cfg):
    trial = folder.parent / "runs" / f"{folder.name}-{label}"
    rec = json.loads((trial / "timing.json").read_text())
    ts = np.array(rec["steps"])
    assert rec["exitCode"] == 0 and rec["inputsSHA256"] == sha(folder / "inputs.json")
    assert len(ts) == cfg["steps"] and min(np.diff(ts)) > 0
    log = (trial / "log").read_text()
    if label.startswith("foam"):
        values = check_foam(log, cfg)
    else:
        values = check_babel(trial, log, cfg, folder)
        for i in range(8):
            path = folder / "results" / label / f"rank-{i:04d}" / "metadata.bs"
            metadata = dict(line.split(maxsplit=1) for line in path.read_text().splitlines())
            assert int(metadata["rank"]) == i and int(metadata["ranks"]) == 8
            assert abs(float(metadata["time"]) - cfg["steps"] * cfg["dt"]) < 1e-12
    return dict(values, start=rec["start"], end=rec["end"], binary=rec["binarySHA256"],
                cpus=rec["cpus"], steps=len(ts), wall=rec["seconds"],
                msPerStep=1000 * float(ts[-2] - ts[0]) / (len(ts)-2),
                maxRSSKiB=int((trial / "time").read_text().split()[3]))


def babel_field(folder, label, name, count):
    cells = np.empty((count, 7 if name == "U" else 5))
    seen = np.zeros(count, bool)
    for i in range(8):
        path = folder / "results" / label / f"rank-{i:04d}" / (name + ".csv")
        rows = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
        ids = rows[:, 0].astype(np.int64)
        assert (np.array_equal(ids, rows[:, 0]) and ids.min() >= 0 and ids.max() < count
                and not seen[ids].any() and np.unique(ids).size == len(ids))
        seen[ids] = True
        cells[ids] = rows
    assert seen.all() and np.isfinite(cells).all()
    return cells[:, 1:4], cells[:, 4:]


def foam_list(path, dtype, count=None):
    text = path.read_text()
    uniform = re.search(r"internalField\s+uniform\s+([^;]+);", text)
    if uniform:
        values = np.fromstring(uniform[1].strip("()"), dtype=dtype, sep=" ")
        return np.broadcast_to(values, (count, len(values)))
    pos = text.index("internalField") if "internalField" in text else text.index("}")
    match = re.search(r"\n(\d+)\s*\(\s*\n", text[pos:])
    n = int(match[1])
    start = pos + match.end()
    body = text[start:text.index("\n)", start)]
    return np.fromstring(body.replace("(", " ").replace(")", " "), dtype=dtype, sep=" ").reshape(n, -1)


def foam_field(folder, label, name, count):
    data = np.empty((count, 3 if name == "U" else 1))
    seen = np.zeros(count, bool)
    for i in range(8):
        proc = f"processor{i}"
        ids = foam_list(folder / "foam" / proc / "constant/polyMesh/cellProcAddressing", int).ravel()
        assert ids.min() >= 0 and ids.max() < count and not seen[ids].any()
        assert np.unique(ids).size == len(ids)
        seen[ids] = True
        filename = "nut" if name == "mut" else name
        path = folder.parent / "runs" / f"{folder.name}-{label}" / "fields" / proc / filename
        if label == "initial":
            path = folder / "foam" / proc / "0" / filename
        values = foam_list(path, float, len(ids))
        assert values.shape == data[ids].shape
        data[ids] = values
    assert seen.all() and np.isfinite(data).all()
    return data


def compare(work, folder, cfg, labels):
    """Match global cell IDs. Density is one and closed cavity p has a free offset."""
    output = {}
    turbulent = "turbulence" in cfg
    n = cfg["cells"]
    for name in (["U", "p", "k", "omega", "mut"] if turbulent else ["U", "p"]):
        values = output[name] = {}
        if name != "mut":
            ini = foam_field(folder, "initial", name, n)
            if turbulent:
                src = np.loadtxt(folder / "fields/initial" / (name + ".initial.dat"))
                assert np.array_equal(src[:, 0], np.arange(n))
                values["initialMaxAbs"] = float(np.max(np.abs(ini - src[:, 1:])))
            else:
                values["initialMaxAbs"] = float(np.max(np.abs(ini)))
            assert values["initialMaxAbs"] < 1e-10
        centres, base = babel_field(folder, labels["base"], name, n)
        foam = foam_field(folder, labels["foam"], name, n)

        def fix_pressure(field):
            if name == "p" and not turbulent:
                field -= field.mean()

        fix_pressure(base)
        fix_pressure(foam)
        fixed_piso = None
        for profile, label in labels.items():
            if profile == "foam":
                continue
            if profile == "base":
                a = base
            else:
                case = (folder if profile == "final" else work / profile / folder.name)
                other, a = babel_field(case, label, name, n)
                assert np.max(np.abs(centres - other)) < 1e-11
                fix_pressure(a)
            diff = values[profile] = dict(
                maxAbs=float(np.max(np.abs(a - base))),
                relativeL2=float(np.linalg.norm(a - base) / np.linalg.norm(base)),
                vsFoamL2=float(np.linalg.norm(a - foam) / np.linalg.norm(foam)),
                vsFoamMaxAbs=float(np.max(np.abs(a - foam))))
            if profile == "final":
                diff["centreMax"] = float(np.max(np.abs(centres - other)))
                assert diff["relativeL2"] <= 1e-6 and diff["maxAbs"] <= 1e-4, (name, diff)
            if profile == "piso":
                fixed_piso = a
            if profile == "adaptive":
                diff["vsFixedPisoL2"] = float(np.linalg.norm(a - fixed_piso) /
                                               np.linalg.norm(fixed_piso))
        print(folder.name, name, values, flush=True)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--offset", type=int, default=0,
                        help="number of exploratory base and foam runs preceding the series")
    parser.add_argument("--fields", action="store_true")
    parser.add_argument("--adaptive", action="store_true", help="include adaptive PISO series")
    parser.add_argument("--extra", nargs="*", choices=("ls", "central", "lscentral"), default=[],
                        help="additional cylinder profiles (one screening run each)")
    args = parser.parse_args()
    if args.rounds < 1 or args.offset < 0:
        parser.error("need positive round count and a non-negative offset")
    summary, intervals = {}, []
    for case in ("cavity", "cylinder"):
        folder = args.work / "long" / case
        cfg = json.loads((folder / "inputs.json").read_text())
        foam_info = json.loads((folder / "foam/mesh.json").read_text())
        assert foam_info["cells"] == cfg["cells"] and foam_info["meshSHA256"] in cfg["sha256"].values()
        runs, median, labels = {}, {}, {}
        variants = ["base", "final", "piso", "foam"] + (["simple"] if case == "cavity" else args.extra)
        if args.adaptive:
            variants.append("adaptive")
        for variant in variants:
            group = []
            source = folder if variant in ("base", "final", "foam") else args.work / variant / case
            settings = json.loads((source / "inputs.json").read_text())
            assert all(settings[k] == v for k, v in cfg.items() if k != "sha256")
            for key, value in cfg["sha256"].items():
                if key.startswith(("mesh/", "fields/")) or key in ("control.bs", "output.bs"):
                    assert settings["sha256"][key] == value
            start = 1 + (args.offset if variant in ("base", "foam") else 0)
            labels[variant] = variant + str(start)
            count = 1 if variant in args.extra else args.rounds
            for i in range(start, start + count):
                label = variant + str(i)
                rec = runs[label] = read_run(source, label, settings)
                group.append(rec)
                intervals.append((rec["start"], rec["end"]))
            assert len(set(r["binary"] for r in group)) == 1
            if variant not in ("base", "foam"):
                assert group[0]["binary"] == runs[labels["final"]]["binary"]
            median[variant] = {k: statistics.median(r[k] for r in group) for k in group[0]
                               if type(group[0][k]) in (int, float)}
            print(case, variant, "ms/step", [round(r["msPerStep"], 2) for r in group],
                  "median", round(median[variant]["msPerStep"], 2), flush=True)
        entry = summary[case] = dict(runs=runs, median=median)
        if args.fields:
            entry["compared"] = labels
            entry["fields"] = compare(args.work, folder, cfg, labels)
    intervals.sort()
    assert all(a[1] <= b[0] for a, b in zip(intervals, intervals[1:]))
    assert len({tuple(r["cpus"]) for c in summary.values() for r in c["runs"].values()}) == 1
    assert all(r["passed"] for c in summary.values() for r in c["runs"].values())
    (args.work / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to enable result verification")
    main()
