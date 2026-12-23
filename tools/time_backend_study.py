#!/usr/bin/env python3
"""Time one serially scheduled 8-rank run. Use openfoam for the FOAM environment."""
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
    parser.add_argument("--cpus", default="2,4,6,8,10,12,14,16")
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9_-]+", args.label):
        parser.error("invalid run label")
    folder = args.work.resolve() / args.case
    trial = args.work.resolve() / "runs" / f"{args.case}-{args.label}"
    inputs = json.loads((folder / "inputs.json").read_text())
    for name, expected in inputs["sha256"].items():
        if sha(folder / name) != expected:
            raise ValueError(f"changed input {name}")
    foam = args.binary == "foam"
    cpus = [int(c) for c in args.cpus.split(",")]
    if len(set(cpus)) != 8 or len(cpus) != 8 or not set(cpus) <= os.sched_getaffinity(0):
        parser.error("choose 8 distinct available CPUs")
    if foam:
        binary = Path(shutil.which("icoFoam" if args.case == "cavity" else "pisoFoam"))
        case = folder / "foam"
        details = json.loads((case / "mesh.json").read_text())
        if details["meshSHA256"] != inputs["sha256"][next(n for n in inputs["sha256"] if n.endswith(".mesh"))]:
            raise ValueError("mesh mismatch")
        for name, expected in details["files"].items():
            if sha(case / name) != expected:
                raise ValueError(f"changed FOAM input {name}")
        stamp = f'{inputs["dt"] * inputs["steps"]:g}'
        if any((case / f"processor{i}" / stamp).exists() for i in range(len(cpus))):
            raise ValueError("existing time directory, choose a fresh run")
        options = ["-case", str(case), "-parallel"]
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
    pin = 'cpus=(' + " ".join(map(str, cpus)) + '); exec taskset -c "${cpus[OMPI_COMM_WORLD_RANK]}" stdbuf -oL "$@"'
    cmd = ["/usr/bin/time", "-f", "%e %U %S %M %x", "-o", str(trial / "time"),
           "mpirun", "--bind-to", "none", "-np", "8", "bash", "-c", pin, "pin", str(binary), *options]
    record = dict(binarySHA256=sha(binary), inputsSHA256=sha(folder / "inputs.json"),
                  cpus=cpus, case=args.case, command=cmd,
                  start=datetime.datetime.now(datetime.timezone.utc).isoformat())
    steps = []
    with (trial / "log").open("w", buffering=1) as log:
        start = time.monotonic()
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              env=env, text=True) as process:
            for line in process.stdout:
                if marker.match(line):
                    steps.append(time.monotonic() - start)
                log.write(line)
        record.update(exitCode=process.returncode, seconds=time.monotonic() - start,
                      end=datetime.datetime.now(datetime.timezone.utc).isoformat(), steps=steps)
    (trial / "timing.json").write_text(json.dumps(record, indent=2) + "\n")
    if process.returncode or len(steps) != inputs["steps"]:
        raise RuntimeError(f"failed or incomplete run, see {trial / 'log'}")
    if foam:
        fields = trial / "fields"
        fields.mkdir()
        for i in range(len(cpus)):
            (case / f"processor{i}" / stamp).rename(fields / f"processor{i}")
    print(trial, record["seconds"], (steps[-2]-steps[0])/(len(steps)-2), flush=True)


if __name__ == "__main__":
    main()
