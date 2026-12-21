#!/usr/bin/env python3
"""Create a small, self-contained BabelSim tutorial case without overwriting data."""

from __future__ import annotations

import argparse
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]


def methods(names: list[str], time: str) -> str:
    result = f"time {time}\n"
    for name in names:
        result += f"\nequation {name} {{\n"
        if name in ("momentum", "transport"):
            result += "    convection upwind\n"
        result += "    diffusion orthogonal\n}\n"
    return result


def linear(names: list[str]) -> str:
    return "".join(f"\nlinearSolver {name} {{\n    method bicgstab\n"
                   "    preconditioner hypre\n    relativeTol 1e-10\n    absoluteTol 1e-14\n}\n"
                   for name in names)


def field(name: str, kind: str, initial: str, boundaries: dict[str, str]) -> str:
    return (f"field {name}\n{{\n    type {kind}\n    location cell\n"
            f"    internal uniform ({initial})\n    boundary\n    {{\n" +
            "".join(f"        {patch} {{ {value} }}\n" for patch, value in boundaries.items()) +
            "    }\n}\n")


def create(template: str, target: Path) -> None:
    # lexists-like check also rejects an existing dangling symlink.
    if target.exists() or target.is_symlink():
        raise ValueError(f"output already exists: {target}; choose a new directory")
    target.mkdir(parents=True)
    try:
        for directory in ("mesh", "fields/initial", "physics", "numerics"):
            (target / directory).mkdir(parents=True, exist_ok=True)
        flow = template in {"simple", "piso"}
        names = ["temperature"] if template in {"heat", "custom-heat"} else (
            ["transport"] if template == "transport" else (
                ["momentum", "pressureCorrection"] if flow else ["temperature", "concentration"]))
        solver = {"custom-heat": "customHeat", "coupled": "coupledScalar"}.get(template, template)
        patches = (["inlet", "outlet", "lower_wall", "upper_wall", "front", "back"] if flow else
                   (["inlet", "outlet", "lower", "upper", "front", "back"] if template == "transport" else
                    ["hot", "cold", "lower", "upper", "front", "back"]))
        kinds = ["inlet", "outlet", "wall", "wall", "symmetry", "symmetry"] if flow else ["generic"] * 6
        command = [sys.executable, str(ROOT / "tools/generate_hexa_mesh.py"),
                   str(target / "mesh/domain.mesh"), "--cells", "32", "8" if flow else "4", "1",
                   "--bounds", "0", "0", "0", "4" if flow else "1", "1" if flow else "0.2", "0.1"]
        for face, patch, kind in zip(("minus_x", "plus_x", "minus_y", "plus_y", "minus_z", "plus_z"), patches, kinds):
            command += ["--patch", face, patch, kind]
        subprocess.run(command, check=True)
        (target / "case.bs").write_text(f"solver {solver}\n")
        (target / "control.bs").write_text("startTime 0\nendTime 0.05\ndeltaT 0.01\n")
        (target / "output.bs").write_text("run baseline\nwriteInterval 1\n")
        (target / "numerics/methods.bs").write_text(methods(names, "steady" if template == "simple" else "euler"))
        algorithm = ""
        if template == "simple":
            algorithm = ("coupling {\n    maxIterations 1200\n    velocityRelaxation 0.5\n"
                         "    pressureRelaxation 0.3\n}\nconvergence {\n    continuity 1e-7\n"
                         "    velocity 1e-6\n    momentum 1e-6\n    pressureCorrection 1e-6\n}\n")
        elif template == "piso":
            algorithm = "coupling {\n    maxIterations 1\n    nCorrectors 2\n    maxCorrectors 4\n}\n"
        elif template == "coupled":
            algorithm = "coupling { maxIterations 100 }\nconvergence { coupling 1e-10 }\n"
        (target / "numerics/solution.bs").write_text(algorithm + linear(names))
        if flow:
            (target / "physics/model.bs").write_text("density 1\ndynamicViscosity 0.01\nturbulenceModel none\n")
            velocity = dict(zip(patches, ("type fixedValue value (1 0 0)", "type zeroGradient",
                                         "type fixedValue value (0 0 0)", "type fixedValue value (0 0 0)",
                                         "type symmetry", "type symmetry")))
            pressure = {patch: "type symmetry" if patch in {"front", "back"} else "type zeroGradient"
                        for patch in patches}
            pressure["outlet"] = "type fixedValue value (0)"
            (target / "fields/initial/U.field").write_text(field("U", "vector", "0 0 0", velocity))
            (target / "fields/initial/p.field").write_text(field("p", "scalar", "0", pressure))
        elif template == "transport":
            (target / "physics/model.bs").write_text("storage 1\ndiffusivity 0.01\nsource 0\n")
            scalar = {patch: "type symmetry" for patch in patches}
            scalar.update(inlet="type fixedValue value (1)", outlet="type zeroGradient")
            velocity = {patch: "type symmetry" for patch in patches}
            velocity.update(inlet="type fixedValue value (1 0 0)", outlet="type zeroGradient")
            (target / "fields/initial/C.field").write_text(field("C", "scalar", "0", scalar))
            (target / "fields/initial/U.field").write_text(field("U", "vector", "1 0 0", velocity))
        else:
            scalar = {patch: "type symmetry" for patch in patches}
            scalar.update(hot="type fixedValue value (1)", cold="type fixedValue value (0)")
            (target / "fields/initial/T.field").write_text(field("T", "scalar", "0", scalar))
            if template == "coupled":
                (target / "physics/model.bs").write_text("diffusivity 0.1\ncoupling 0.2\n")
                scalar.update(hot="type fixedValue value (0)")
                (target / "fields/initial/C.field").write_text(field("C", "scalar", "0", scalar))
                (target / "output.bs").write_text("run baseline\nwriteInterval 1\nwriteFields T C total\n")
            else:
                (target / "physics/model.bs").write_text("density 1\nheatCapacity 1\nconductivity 0.1\nsource 0\n")
    except BaseException:
        # This directory was created by this invocation; no existing data is removed.
        shutil.rmtree(target)
        raise


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--template", choices=("heat", "transport", "simple", "piso", "custom-heat", "coupled"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        create(args.template, args.output.absolute())
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"create_case: {error}\n")
    print(f"Created {args.template} case: {args.output.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
