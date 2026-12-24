#!/usr/bin/env python3
"""Check plain-text case templates, preflight and the canonical block DSL."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import subprocess
import tempfile


def run(command: list[str], ok: bool = True) -> subprocess.CompletedProcess[str]:
    result = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if ok and result.returncode != 0:
        raise AssertionError(f"{command} failed ({result.returncode})\n{result.stdout}\n{result.stderr}")
    if not ok and result.returncode == 0:
        raise AssertionError(f"{command} accepted an invalid request")
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--solver", required=True, type=Path)
    args = parser.parse_args()
    solver = str(args.solver.resolve())
    listed = run([solver, "-list"]).stdout
    for name in ("heat", "transport", "simple", "transientSimple", "piso", "scalarDecay"):
        assert f"{name} (solver)" in listed, (name, listed)
    for name in ("SA", "kOmega", "kEpsilon"):
        assert f"{name} (model)" in listed, (name, listed)

    description = run([solver, "-describe", "heat", "-format", "json"]).stdout
    assert '"title": "heat"' in description and '"kind": "solver"' in description
    run([solver, "-describe", "unknown"], ok=False)

    with tempfile.TemporaryDirectory(prefix="babelsim-case-template-") as directory:
        work = Path(directory)
        for name in ("heat", "transport", "simple", "transientSimple", "piso", "scalarDecay"):
            case = work / name
            run([solver, "-template", name, "-output", str(case)])
            assert (case / "case.bs").read_text() == f"solver {name}\n"
            assert (case / "mesh/domain.mesh").is_file()
            assert (case / "numerics/methods.bs").is_file()
            assert (case / "numerics/solution.bs").is_file()
            run([solver, "-case", str(case), "-check"])
            assert not (case / "results").exists()
            run([solver, "-template", name, "-output", str(case)], ok=False)

        heat = work / "heat"
        run([solver, "-case", str(heat), "-run", "generated"])
        result = heat / "results/generated/rank-0000/T.csv"
        with result.open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 1 and abs(float(rows[0]["value0"]) - 0.05) < 1e-10

        methods = heat / "numerics/methods.bs"
        methods.write_text("time euler\nequation.temperature.diffusion orthogonal\n")
        failure = run([solver, "-case", str(heat), "-check"], ok=False)
        assert "dotted names are unsupported" in failure.stderr, failure.stderr

        run([solver, "-template", "kOmega", "-output", str(work / "no-model-template")], ok=False)
        assert not (work / "no-model-template").exists()

    print("case_template_workflow_test: plain case templates, preflight, run and canonical block DSL passed")


if __name__ == "__main__":
    main()
