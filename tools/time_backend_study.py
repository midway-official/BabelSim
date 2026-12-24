#!/usr/bin/env python3
"""Time one serially scheduled MPI run. Use openfoam for the FOAM environment."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import time


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("case", choices=("cavity", "cylinder"))
    parser.add_argument("binary", help="path to babelsim-solve or 'foam'")
    parser.add_argument("label")
    parser.add_argument("--profile", help="input subdirectory, for example scaling or long")
    parser.add_argument("--cpus", default="2,4,6,8,10,12,14,16")
    parser.add_argument("--ranks", type=int, choices=(1, 2, 4, 8), default=8)
    parser.add_argument("--no-write", action="store_true",
                        help="expect OpenFOAM output to be disabled during case preparation")
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9_-]+", args.label):
        parser.error("invalid run label")
    if args.profile and not re.fullmatch(r"[a-zA-Z0-9_-]+", args.profile):
        parser.error("invalid profile")
    root = args.work.resolve() / args.profile if args.profile else args.work.resolve()
    folder = root / args.case
    trial = root / "runs" / f"{args.case}-{args.label}"
    inputs = json.loads((folder / "inputs.json").read_text())
    for name, expected in inputs["sha256"].items():
        if sha(folder / name) != expected:
            raise ValueError(f"changed input {name}")
    foam = args.binary == "foam"
    cpus = [int(c) for c in args.cpus.split(",")]
    if (args.ranks < 1 or len(set(cpus)) != len(cpus) or len(cpus) < args.ranks
            or not set(cpus) <= os.sched_getaffinity(0)):
        parser.error("choose at least --ranks distinct available CPUs")
    cpus = cpus[:args.ranks]
    if foam:
        executable = shutil.which("icoFoam" if args.case == "cavity" else "pisoFoam")
        if not executable:
            parser.error("run this command inside the OpenFOAM environment")
        binary = Path(executable)
        case = folder / "foam"
        details = json.loads((case / "mesh.json").read_text())
        if details.get("ranks", args.ranks) != args.ranks:
            raise ValueError("OpenFOAM decomposition does not match --ranks")
        if details["meshSHA256"] != inputs["sha256"][next(n for n in inputs["sha256"] if n.endswith(".mesh"))]:
            raise ValueError("mesh mismatch")
        for name, expected in details["files"].items():
            if sha(case / name) != expected:
                raise ValueError(f"changed FOAM input {name}")
        stamp = f'{inputs["dt"] * inputs["steps"]:g}'
        if ((case / stamp).exists() if args.ranks == 1 else
                any((case / f"processor{i}" / stamp).exists() for i in range(len(cpus)))):
            raise ValueError("existing time directory, choose a fresh run")
        if args.no_write:
            interval = re.search(r"^writeInterval\s+([^;]+);", (case / "system/controlDict").read_text(), re.M)
            if not interval or float(interval[1]) <= inputs["steps"]:
                raise ValueError("prepare OpenFOAM with --no-write before measuring")
        options = ["-case", str(case)] + (["-parallel"] if args.ranks > 1 else [])
        marker = re.compile(r"^ExecutionTime = ")
    else:
        binary = Path(args.binary).resolve(strict=True)
        options = ["-case", str(folder), "-run", args.label, "-performance", str(trial)]
        marker = re.compile(r"^(Transient SIMPLE |PISO \d+ ).*converged=true")
        if (folder / "results" / args.label).exists():
            raise ValueError("run already exists")
    trial.mkdir(parents=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")
    # CPU-only runs need no GL display enumeration. On WSL an unavailable X
    # display can otherwise stall hwloc before MPI_Init has completed.
    env.setdefault("HWLOC_COMPONENTS", "-gl")
    pin = 'cpus=(' + " ".join(map(str, cpus)) + '); exec taskset -c "${cpus[OMPI_COMM_WORLD_RANK]}" stdbuf -oL "$@"'
    cmd = ["/usr/bin/time", "-f", "%e %U %S %M %x", "-o", str(trial / "time"),
           "mpirun", "--bind-to", "none", "-np", str(args.ranks), "bash", "-c", pin, "pin", str(binary), *options]
    record = dict(binarySHA256=sha(binary), inputsSHA256=sha(folder / "inputs.json"),
                  cpus=cpus, ranks=args.ranks, case=args.case, command=cmd,
                  start=datetime.datetime.now(datetime.timezone.utc).isoformat())
    steps, foam_clocks, foam_cpu = [], [], []
    with (trial / "log").open("w", buffering=1) as log:
        start = time.monotonic()
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              env=env, text=True) as process:
            for line in process.stdout:
                if marker.match(line):
                    steps.append(time.monotonic() - start)
                    if foam:
                        clock = re.search(r"ExecutionTime = (\S+) s\s+ClockTime = (\S+) s", line)
                        if not clock:
                            raise ValueError("unrecognized OpenFOAM timing line")
                        foam_cpu.append(float(clock[1]))
                        foam_clocks.append(float(clock[2]))
                log.write(line)
        record.update(exitCode=process.returncode, seconds=time.monotonic() - start,
                      end=datetime.datetime.now(datetime.timezone.utc).isoformat(), steps=steps,
                      computeIntervals=max(0, len(steps) - 1),
                      firstToLastReportSeconds=steps[-1] - steps[0] if len(steps) > 1 else None,
                      resultOutputDisabled=bool(foam and args.no_write))
    if foam:
        record.update(foamClockSeconds=foam_clocks, foamExecutionSeconds=foam_cpu)
        if args.no_write and len(foam_clocks) > 1:
            record.update(computeSeconds=foam_clocks[-1] - foam_clocks[0],
                          computeMetric="OpenFOAM ClockTime(last) - ClockTime(first)",
                          computeResolutionSeconds=1.0)
        elif len(steps) > 2:
            # A final output is inside OpenFOAM's last timing line.
            record.update(computeSeconds=steps[-2] - steps[0],
                          computeIntervals=len(steps) - 2,
                          computeMetric="monotonic wall time, first to penultimate report",
                          resultOutputExcluded=True)
    else:
        reports = [json.loads(path.read_text()) for path in sorted(trial.glob("rank-*.json"))]
        if (len(reports) == args.ranks and all(
                report["status"] == "converged" and
                report["reportedIterationIntervals"] == inputs["steps"] - 1 for report in reports)):
            record.update(backendIterationComputeSeconds=max(
                              report["iterationComputeSeconds"] for report in reports),
                          computeSeconds=steps[-2] - steps[0],
                          computeIntervals=len(steps) - 2,
                          computeMetric="monotonic wall time, first to penultimate report",
                          resultOutputExcluded=True)
    (trial / "timing.json").write_text(json.dumps(record, indent=2) + "\n")
    if process.returncode or len(steps) != inputs["steps"] or "computeSeconds" not in record:
        raise RuntimeError(f"failed or incomplete run, see {trial / 'log'}")
    if foam and not args.no_write:
        fields = trial / "fields"
        fields.mkdir()
        for i in range(len(cpus)):
            source = case / stamp if args.ranks == 1 else case / f"processor{i}" / stamp
            source.rename(fields / f"processor{i}")
    print(trial, "computeSeconds", record["computeSeconds"],
          "intervals", record["computeIntervals"], flush=True)


if __name__ == "__main__":
    main()
