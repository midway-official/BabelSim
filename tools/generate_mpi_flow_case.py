#!/usr/bin/env python3
"""Build a SIMPLE or PISO flow case using a generated triangular-prism mesh."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil


U_FIELD = """field U
{
 type vector
 location cell
 internal uniform (0 0 0)
 boundary
 {
  inlet { type fixedValue value (1 0 0) }
  outlet { type zeroGradient }
  lower_wall { type fixedValue value (0 0 0) }
  upper_wall { type fixedValue value (0 0 0) }
  front { type symmetry }
  back { type symmetry }
 }
}
"""

P_FIELD = """field p
{
 type scalar
 location cell
 internal uniform (0)
 boundary
 {
  inlet { type zeroGradient }
  outlet { type fixedValue value (0) }
  lower_wall { type zeroGradient }
  upper_wall { type zeroGradient }
  front { type symmetry }
  back { type symmetry }
 }
}
"""

COMMON_METHODS = """equation.momentum.interpolation linear
equation.momentum.gradient greenGauss
equation.momentum.convection upwind
equation.momentum.diffusion orthogonal
equation.pressureCorrection.interpolation linear
equation.pressureCorrection.gradient greenGauss
equation.pressureCorrection.convection upwind
equation.pressureCorrection.diffusion orthogonal
"""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh-case", type=Path, required=True,
                        help="generated heat case whose mesh will be reused")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--solver", choices=("simple", "piso"), required=True)
    parser.add_argument("--max-iterations", type=int, default=100,
                        help="SIMPLE outer cap; PISO performs one step")
    args = parser.parse_args()
    if args.max_iterations < 1:
        parser.error("max-iterations must be positive")

    source_mesh = args.mesh_case.resolve() / "mesh.mesh"
    case = args.output.resolve()
    case.mkdir(parents=True, exist_ok=True)
    (case / "mesh").mkdir(exist_ok=True)
    mesh_path = case / "mesh/flow.mesh"
    rename = {
        "patch hot wall": "patch inlet inlet",
        "patch cold wall": "patch outlet outlet",
        "patch lower symmetry": "patch lower_wall wall",
        "patch upper symmetry": "patch upper_wall wall",
    }
    with source_mesh.open(encoding="ascii") as source, mesh_path.open("w", encoding="ascii") as target:
        for line in source:
            stripped = line.strip()
            replacement = rename.get(stripped)
            target.write(replacement + "\n" if replacement is not None else line)

    fields = case / "fields/initial"
    fields.mkdir(parents=True, exist_ok=True)
    (fields / "U.field").write_text(U_FIELD, encoding="utf-8")
    (fields / "p.field").write_text(P_FIELD, encoding="utf-8")
    physics = case / "physics"
    physics.mkdir(exist_ok=True)
    (physics / "flow.bs").write_text(
        "density 1\ndynamicViscosity 0.01\nturbulenceModel none\n", encoding="utf-8")
    numerics = case / "numerics"
    numerics.mkdir(exist_ok=True)
    if args.solver == "simple":
        methods = "time steady\n" + COMMON_METHODS
        solution = (
            f"coupling.maxIterations {args.max_iterations}\ncoupling.velocityRelaxation 0.5\ncoupling.pressureRelaxation 0.3\n"
            "convergence.continuity 1e-7\nconvergence.velocity 1e-6\n"
            "convergence.momentum 1e-6\nconvergence.pressureCorrection 1e-6\n"
            "linearSolver.momentum.method bicgstab\nlinearSolver.momentum.preconditioner blockJacobi\n"
            "linearSolver.momentum.absoluteTol 1e-14\n"
            "linearSolver.momentum.relativeTol 1e-8\nlinearSolver.momentum.maxIterations 1000\n"
            "linearSolver.pressureCorrection.method cg\nlinearSolver.pressureCorrection.preconditioner hypre\n"
            "linearSolver.pressureCorrection.absoluteTol 1e-14\n"
            "linearSolver.pressureCorrection.relativeTol 1e-7\n"
            "linearSolver.pressureCorrection.maxIterations 1200\n")
        control = "startTime 0\nendTime 0\ndeltaT 1\n"
        output = "directory results\nrun final\nwriteFields U p\n"
    else:
        methods = "time euler\n" + COMMON_METHODS
        solution = (
            "coupling.maxIterations 1\ncoupling.nCorrectors 2\ncoupling.nonOrthogonalCorrections 0\n"
            "coupling.velocityRelaxation 1\nconvergence.continuity 1e-7\nconvergence.velocity 1e-7\n"
            "convergence.momentum 1e-6\nconvergence.pressureCorrection 1e-7\n"
            "linearSolver.momentum.method bicgstab\nlinearSolver.momentum.preconditioner blockJacobi\n"
            "linearSolver.momentum.absoluteTol 1e-12\n"
            "linearSolver.momentum.relativeTol 1e-8\nlinearSolver.momentum.maxIterations 1000\n"
            "linearSolver.pressureCorrection.method cg\nlinearSolver.pressureCorrection.preconditioner hypre\n"
            "linearSolver.pressureCorrection.absoluteTol 1e-13\n"
            "linearSolver.pressureCorrection.relativeTol 1e-8\n"
            "linearSolver.pressureCorrection.maxIterations 1200\n")
        control = "startTime 0\nendTime 0.01\ndeltaT 0.01\n"
        output = "directory results\nrun final\nwriteInterval 1\nwriteFields U p\n"
    (numerics / "methods.bs").write_text(methods, encoding="utf-8")
    (numerics / "solution.bs").write_text(solution, encoding="utf-8")
    (case / "control.bs").write_text(control, encoding="utf-8")
    (case / "output.bs").write_text(output, encoding="utf-8")
    (case / "case.bs").write_text(
        f"solver {args.solver}\nmesh mesh/flow.mesh\nfields fields/initial\n"
        "physics physics/flow.bs\nmethods numerics/methods.bs\n"
        "solution numerics/solution.bs\ncontrol control.bs\noutput output.bs\n"
        "ghostLayers 3\n", encoding="utf-8")
    info = json.loads((args.mesh_case.resolve() / "generation.json").read_text())
    info.update(solver=args.solver, case=str(case), simpleOuterCap=(
        args.max_iterations if args.solver == "simple" else None))
    (case / "generation.json").write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
