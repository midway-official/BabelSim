#!/usr/bin/env python3
"""Generate the two transient backend benchmarks from the production cases."""
import argparse
import json
import math
from pathlib import Path
import shutil

from time_backend_study import sha

ROOT = Path(__file__).resolve().parents[1]


def prepare(folder, name, steps, dt):
    src = ROOT / "cases" / name
    folder.mkdir(parents=True)
    for sub in ("physics", "numerics"):
        shutil.copytree(src / sub, folder / sub)
    (folder / "mesh").mkdir()
    fields = folder / "fields/initial"
    fields.mkdir(parents=True)
    for path in (src / "fields/initial").glob("*.field"):
        shutil.copyfile(path, fields / path.name)
    (folder / "control.bs").write_text(f"startTime 0\nendTime {steps * dt:g}\ndeltaT {dt:g}\n")
    return src


def cavity(folder, steps):
    from polyhedral_mesh import HEX_FACES, write_hex_v3
    n = 400
    prepare(folder, "cavity", steps, 0.0001)
    (folder / "case.bs").write_text("solver transientSimple\n")
    (folder / "physics/simple.bs").write_text(
        "density 1\ndynamicViscosity 0.001\nturbulenceModel none\n")
    (folder / "output.bs").write_text(f"run benchmark\nwriteInterval {steps}\nwriteFields U p\n")
    methods = folder / "numerics/methods.bs"
    methods.write_text(methods.read_text().replace("steady", "bdf2"))
    solution = folder / "numerics/solution.bs"
    solution.write_text(solution.read_text()
                        .replace("maxIterations 5000", "maxIterations 150")
                        .replace("velocityRelaxation 0.5", "velocityRelaxation 0.95")
                        .replace("pressureRelaxation 0.3", "pressureRelaxation 0.8")
                        .replace("    absoluteTol", "    warmStart true\n"
                                 "    preconditionerRebuildInterval 64\n    absoluteTol"))
    scale = 1.25
    x = [0.5 * (1 + math.tanh(scale * (2 * i / n - 1)) / math.tanh(scale)) for i in range(n + 1)]
    points = [(a, b, z) for z in (0., 1.) for b in x for a in x]
    cells = []
    patches = [(name, "wall" if i < 4 else "symmetry", []) for i, name in enumerate(
        ("cavity_left", "cavity_right", "cavity_bottom", "lid", "front", "back"))]
    for j in range(n):
        for i in range(n):
            cell = [i + a + (n + 1) * (j + b + (n + 1) * k) for k in (0, 1)
                    for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))]
            cells.append(cell)
            for side, active in enumerate((i == 0, i == n - 1, j == 0, j == n - 1, True, True)):
                if active:
                    patches[side][2].append([cell[k] for k in HEX_FACES[side]])
    write_hex_v3(folder / "mesh/cavity.mesh", points, cells, patches)
    return dict(cells=n * n, layers=1, minWidth=x[1], maxWidth=x[n // 2] - x[n // 2 - 1],
                reynolds=1000, steps=steps, dt=0.0001)


def cylinder(folder, steps):
    src = prepare(folder, "cylinder_re3900_urans", steps, 0.001)
    shutil.copyfile(src / "case.bs", folder / "case.bs")
    (folder / "output.bs").write_text(f"run benchmark\nwriteInterval {steps}\nwriteFields U p k omega mut\n")
    solution = folder / "numerics/solution.bs"
    linear = solution.read_text().split("linearSolver momentum", 1)[1]
    solution.write_text("""coupling {
    maxIterations 1
    nCorrectors 3
    nonOrthogonalCorrections 1
    velocityRelaxation 1
    initializePotentialFlow true
    initialNonOrthogonalCorrections 3
    consistentPressureCorrection false
}

convergence {
    continuity 1e-8
    turbulence 1e-6
}

turbulence {
    relaxation 1
    coupling segregated
    correctors 1
}

linearSolver momentum""" + linear)
    layers = 20
    mesh = "mesh/cylinder_re3900.mesh"
    with (src / mesh).open() as f:
        assert f.readline().strip() == "BABELSIM_MESH 3"
        assert f.readline().strip() == "vertices"
        points = [f.readline().split() for _ in range(int(f.readline()))]
        nv = len(points) // 2
        assert len(points) == 2 * nv
        assert all(a[:2] == b[:2] for a, b in zip(points[:nv], points[nv:]))
        assert f.readline().strip() == "faces"
        sides, low, high = [], [], []
        for _ in range(int(f.readline())):
            tag, size, owner, other, patch, *ring = f.readline().split()
            assert tag == "face" and int(size) == len(ring)
            face = (int(owner), int(other), int(patch), tuple(map(int, ring)))
            group = low if patch == "4" else high if patch == "5" else sides
            group.append(face)
        footer = f.read()
    nc = len(low)
    assert len(high) == nc == 49350
    assert all(a[0] == b[0] == i and a[3] == tuple(k - nv for k in reversed(b[3]))
               for i, (a, b) in enumerate(zip(low, high)))
    # The upper cap of each interior layer is shared with the cell above it.
    # Only the first and last planes remain physical symmetry boundaries.
    with (folder / mesh).open("w") as out:
        out.write(f"BABELSIM_MESH 3\nvertices\n{nv*(layers + 1)}\n")
        for k in range(layers + 1):
            for x, y, _ in points[:nv]:
                out.write(f"{x} {y} {k / 10:g}\n")
        out.write(f"faces\n{len(sides)*layers+nc*(layers + 1)}\n")
        for k in range(layers):
            offset = k * nc
            for owner, other, patch, ring in sides:
                neighbour = other + offset if other >= 0 else -1
                a, b, c, d = ring
                z = k * nv
                out.write(f"face 4 {owner+offset} {neighbour} {patch} {a+z} {b+z} {c+z} {d+z}\n")
            if k == 0:
                for owner, _, _, (a, b, c) in low:
                    out.write(f"face 3 {owner} -1 4 {a} {b} {c}\n")
            for owner, _, _, (a, b, c) in high:
                neighbour = owner + offset + nc if k + 1 < layers else -1
                patch = -1 if k + 1 < layers else 5
                z = k * nv
                out.write(f"face 3 {owner+offset} {neighbour} {patch} {a+z} {b+z} {c+z}\n")
        out.write(footer)
    for path in (src / "fields/initial").glob("*.initial.dat"):
        header, *rows = path.read_text().splitlines()
        assert len(rows) == nc
        values = [row.split(maxsplit=1)[1] for row in rows]
        with (folder / "fields/initial" / path.name).open("w") as out:
            out.write(header + "\n")
            for k in range(layers):
                for i, value in enumerate(values):
                    out.write(f"{k*nc+i} {value}\n")
    return dict(cells=nc * layers, layers=layers, span=2., reynolds=3900,
                steps=steps, dt=0.001, turbulence="kOmega")


def prepare_variant(folder, name, profile):
    """Keep the geometry, initial conditions and time grid of the reference."""
    reference = folder / "long" / name
    target = folder / profile / name
    data = json.loads((reference / "inputs.json").read_text())
    for key, digest in data["sha256"].items():
        path = target / key
        path.parent.mkdir(parents=True, exist_ok=True)
        if sha(reference / key) != digest:
            raise ValueError(f"modified reference input {key}")
        shutil.copyfile(reference / key, path)

    if profile == "scaling":
        # The strong-scaling comparison changes numerical controls only.
        # Geometry, physical parameters and initial fields come from long/.
        prepare_scaling(target, name)
        return data

    sol = target / "numerics/solution.bs"
    if profile == "simple":
        sol.write_text(sol.read_text().replace("velocityRelaxation 0.95", "velocityRelaxation 1")
                       .replace("pressureRelaxation 0.8", "pressureRelaxation 1"))
        return data

    turbulent = name == "cylinder"
    (target / "case.bs").write_text("solver piso\n")
    methods = target / "numerics/methods.bs"
    text = methods.read_text().replace("time bdf2", "time euler")
    if turbulent:
        # The installed pisoFoam v2512 kOmega run prints these two coefficients.
        model = target / "physics/kOmega.bs"
        model.write_text(model.read_text().replace("kOmegaBeta 0.075", "kOmegaBeta 0.072")
                         .replace("kOmegaGamma 0.5555555555555556", "kOmegaGamma 0.52"))
        text = text.replace("limitedCorrected", "corrected")
        if profile in ("piso", "adaptive", "central"):
            text = text.replace("leastSquares", "greenGauss")
    if not turbulent or profile in ("central", "lscentral"):
        text = text.replace("linearUpwind", "central")
    methods.write_text(text)

    linear = sol.read_text().split("linearSolver momentum", 1)[1]
    linear = linear.replace("preconditionerRebuildInterval 64", "preconditionerRebuildInterval 256")
    if turbulent:
        # Warm start both transported scalars. Final tolerances stay unchanged.
        linear = linear.replace("    maxIterations 1500\n}",
                                "    maxIterations 1500\n    warmStart true\n"
                                "    preconditionerRebuildInterval 128\n}")
    pressure = ("    nonOrthogonalCorrections 0\n    intermediatePressureRelativeTolerance 1e-4"
                if turbulent else "    intermediatePressureRelativeTolerance 1e-5")
    corrections = "    nCorrectors 2"
    check = ""
    if profile == "adaptive":
        # Check the actual coupled momentum defect after every correction.
        # Use the final pressure tolerance on every pass eligible for acceptance.
        corrections = f"    nCorrectors {1 if turbulent else 2}\n    maxCorrectors 10"
        check = "    coupling " + ("1e-8" if turbulent else "1e-6") + "\n"
        if turbulent:
            pressure = "    nonOrthogonalCorrections 0"
    transport = """    turbulence 1e-6
}

turbulence {
    relaxation 1
    coupling segregated
    correctors 1
""" if turbulent else ""
    sol.write_text(f"""coupling {{
    maxIterations 1
{corrections}
{pressure}
    velocityRelaxation 1
    initializePotentialFlow false
    consistentPressureCorrection false
}}

convergence {{
    continuity 1e-8
{check}{transport}}}

linearSolver momentum{linear}""")
    return data


def prepare_scaling(target, name):
    turbulent = name == "cylinder"
    (target / "case.bs").write_text("solver piso\n")
    methods = target / "numerics/methods.bs"
    text = methods.read_text().replace("time bdf2", "time euler")
    if not turbulent:
        text = text.replace("linearUpwind", "central")
        for equation in ("momentum", "pressureCorrection"):
            text = text.replace(f"equation {equation} {{", f"equation {equation} {{\n    gradient leastSquares")
    methods.write_text(text)
    if turbulent:
        model = target / "physics/kOmega.bs"
        model.write_text(model.read_text().replace("kOmegaBeta 0.075", "kOmegaBeta 0.072")
                         .replace("kOmegaGamma 0.5555555555555556", "kOmegaGamma 0.52"))
    linear = (target / "numerics/solution.bs").read_text().split("linearSolver momentum", 1)[1]
    if turbulent:
        linear = linear.replace("relativeTol 1e-6", "relativeTol 1e-4")
    else:
        linear = """ {
    method bicgstab
    preconditioner blockJacobi
    absoluteTol 1e-12
    relativeTol 1e-6
    maxIterations 1500
    warmStart true
}

linearSolver pressureCorrection {
    method cg
    preconditioner hypre
    absoluteTol 1e-12
    relativeTol 1e-4
    maxIterations 1500
    preconditionerRebuildInterval 64
    warmStart true
}
"""
    (target / "numerics/solution.bs").write_text(f"""coupling {{
    maxIterations 1
    nCorrectors {1 if turbulent else 2}
{"    nonOrthogonalCorrections 0" if turbulent else ""}
    velocityRelaxation 1
    initializePotentialFlow true
{"    initialNonOrthogonalCorrections 0" if turbulent else ""}
    consistentPressureCorrection false
}}

convergence {{
    continuity {'1e-7' if turbulent else '1e-5'}
""" + ("""    turbulence 1e-6
}

turbulence {
    relaxation 1
    coupling segregated
    correctors 1
""" if turbulent else "") + "}\n\nlinearSolver momentum" + linear)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("case", choices=("cavity", "cylinder"))
    parser.add_argument("--steps", type=int, default=60)
    parser.add_argument("--profile", choices=("long", "piso", "adaptive", "simple", "ls", "central", "lscentral", "scaling"),
                        default="long", help="generate long first, then derive settings from it")
    args = parser.parse_args()
    if args.steps < 3:
        parser.error("at least 3 time steps required")
    if ((args.case == "cavity" and args.profile in ("ls", "central", "lscentral"))
            or (args.case == "cylinder" and args.profile == "simple")):
        parser.error("unsupported profile for this case")
    folder = args.directory / args.profile / args.case
    if folder.exists():
        parser.error(f"directory already exists: {folder}")
    if args.profile == "long":
        data = (cavity if args.case == "cavity" else cylinder)(folder, args.steps)
    else:
        data = prepare_variant(args.directory, args.case, args.profile)
    data["sha256"] = {str(p.relative_to(folder)): sha(p)
                      for p in sorted(folder.rglob("*")) if p.is_file()}
    (folder / "inputs.json").write_text(json.dumps(data, indent=2) + "\n")
    print(folder, data["cells"], "cells")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to enable mesh validation")
    main()
