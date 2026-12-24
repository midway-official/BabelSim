#!/usr/bin/env python3
"""Export the two backend-study meshes and fields to the installed OpenFOAM tutorials."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np

from time_backend_study import sha


def header(path, kind):
    return ("FoamFile\n{\n    version 2.0;\n    format ascii;\n"
            f"    class {kind};\n    object {path.name};\n}}\n\n")


def write_list(path, kind, rows, count):
    with path.open("w") as out:
        out.write(header(path, kind) + f"{count}\n(\n")
        for row in rows:
            out.write(row + "\n")
        out.write(")\n")


def mesh(source, dest, nc):
    # OpenFOAM needs internal faces sorted by owner, then neighbour, followed
    # by contiguous patches. Cell IDs and vertex rings stay in the source order.
    dest.mkdir(parents=True)
    with source.open() as file:
        assert file.readline().strip() == "BABELSIM_MESH 3" and file.readline().strip() == "vertices"
        nv = int(file.readline())
        points = ("(" + file.readline().strip() + ")" for _ in range(nv))
        write_list(dest / "points", "vectorField", points, nv)
        assert file.readline().strip() == "faces"
        nf = int(file.readline())
        cells = np.empty((nf, 3), dtype=np.int32)
        rings = []
        for i in range(nf):
            tag, size, owner, other, patch, ring = file.readline().split(None, 5)
            assert tag == "face" and int(size) == len(ring.split())
            cells[i] = int(owner), int(other), int(patch)
            rings.append(size + "(" + ring.strip() + ")")
        assert file.readline().strip() == "patches"
        patches = [file.readline().split()[1:] for _ in range(int(file.readline()))]
        assert file.read().strip() == "end"
    owner, other, patch = cells.T
    assert np.all((other < 0) == (patch >= 0)) and owner.min() >= 0 and owner.max() < nc
    assert other.max() < nc and np.all((other < 0) | (owner < other))
    assert np.all(np.bincount(np.r_[owner, other[other >= 0]], minlength=nc) >= 4)
    indices = np.flatnonzero(other >= 0)
    indices = indices[np.lexsort((other[indices], owner[indices]))]
    groups = [indices]
    boundary = []
    offset = len(indices)
    for i, (name, kind) in enumerate(patches):
        faces = np.flatnonzero(patch == i)
        groups.append(faces)
        # The cylinder farfield combines two planes with different normals.
        typ = {"symmetry": "symmetry", "wall": "wall"}.get(kind, "patch")
        boundary.append(f"{name}\n{{ type {typ}; nFaces {len(faces)}; startFace {offset}; }}")
        offset += len(faces)
    assert offset == nf
    order = np.concatenate(groups)
    write_list(dest / "boundary", "polyBoundaryMesh", boundary, len(boundary))
    write_list(dest / "owner", "labelList", map(str, owner[order]), nf)
    write_list(dest / "neighbour", "labelList", map(str, other[indices]), len(indices))
    write_list(dest / "faces", "faceList", (rings[i] for i in order), nf)
    return patches, dict(cells=nc, points=nv, faces=nf, internalFaces=len(indices),
                         meshSHA256=sha(source))


def field(folder, case, name, patches, cells):
    dims = {"U": "0 1 -1", "p": "0 2 -2", "k": "0 2 -2", "omega": "0 0 -1", "nut": "0 2 -1"}
    vector = name == "U"
    src = folder / "fields/initial"
    path = case / "0" / name
    text = (src / (name + ".field")).read_text() if name != "nut" else ""
    with path.open("w") as out:
        out.write(header(path, "volVectorField" if vector else "volScalarField"))
        out.write(f"dimensions [{dims[name]} 0 0 0 0];\n")
        if "internal file" in text:
            kind = "vector" if vector else "scalar"
            out.write(f"internalField nonuniform List<{kind}>\n{cells}\n(\n")
            with (src / (name + ".initial.dat")).open() as file:
                assert file.readline().startswith("#")
                for i in range(cells):
                    key, values = file.readline().strip().split(None, 1)
                    assert int(key) == i
                    out.write(("(" + values + ")" if vector else values) + "\n")
                assert not file.read().strip()
            out.write(");\n")
        else:
            # OpenFOAM initializes calculated nut from k and omega.
            value = "0"
            if name != "nut":
                value = re.search(r"internal\s+uniform\s+\(([^)]+)\)", text)[1]
            out.write("internalField uniform " + ("(" + value + ")" if vector else value) + ";\n")
        out.write("boundaryField\n{\n")
        for patch, kind in patches:
            if kind == "symmetry":
                bc = "type symmetry;"
            elif name == "nut":
                bc = "type calculated; value uniform 0;"
            else:
                match = re.search(rf"\b{patch}\s*\{{\s*type (\w+)(?: value \(([^)]+)\))?", text)
                typ, value = match.groups()
                assert typ in ("fixedValue", "zeroGradient")
                bc = f"type {typ};"
                if value is not None:
                    bc += " value uniform " + ("(" + value + ")" if vector else value) + ";"
            out.write(f"    {patch} {{ {bc} }}\n")
        out.write("}\n")


def replace(text, key, value):
    result, count = re.subn(rf"^{key}\s+[^;]+;", f"{key} {value};", text, flags=re.M)
    assert count == 1
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("case", choices=("cavity", "cylinder"))
    parser.add_argument("--profile", help="input subdirectory, for example scaling or long")
    parser.add_argument("--ranks", type=int, choices=(1, 2, 4, 8), default=8)
    parser.add_argument("--decomposition", help="hierarchical decomposition, e.g. 4,2,1")
    parser.add_argument("--no-write", action="store_true", help="disable time-step result output")
    args = parser.parse_args()
    shape = tuple(map(int, args.decomposition.split(","))) if args.decomposition else {
        1: (1, 1, 1), 2: (2, 1, 1), 4: (2, 2, 1),
        8: (2, 2, 2) if args.case == "cylinder" else (4, 2, 1),
    }[args.ranks]
    if len(shape) != 3 or min(shape) < 1 or np.prod(shape) != args.ranks:
        parser.error("decomposition dimensions must multiply to --ranks")
    if args.profile and not re.fullmatch(r"[a-zA-Z0-9_-]+", args.profile):
        parser.error("invalid profile")
    root = args.work.resolve() / args.profile if args.profile else args.work.resolve()
    folder = root / args.case
    settings = json.loads((folder / "inputs.json").read_text())
    for name, digest in settings["sha256"].items():
        if sha(folder / name) != digest:
            raise ValueError("modified input " + name)
    case = folder / "foam"
    case.mkdir()
    (case / "0").mkdir()
    system = case / "system"
    system.mkdir()
    turbulent = args.case == "cylinder"
    tutorial = Path(os.environ["FOAM_TUTORIALS"]) / "incompressible" / (
        "pisoFoam/RAS/cavity" if turbulent else "icoFoam/cavity/cavity")
    source = next((folder / "mesh").glob("*.mesh"))
    patches, info = mesh(source, case / "constant/polyMesh", settings["cells"])
    for name in (["U", "p", "k", "omega", "nut"] if turbulent else ["U", "p"]):
        field(folder, case, name, patches, settings["cells"])
    for name in ("fvSchemes", "fvSolution"):
        shutil.copyfile(tutorial / "system" / name, system / name)
    transport = (tutorial / "constant/transportProperties").read_text()
    (case / "constant/transportProperties").write_text(
        replace(transport, "nu", 1 / settings["reynolds"]))
    if turbulent:
        model = (tutorial / "constant/turbulenceProperties").read_text()
        (case / "constant/turbulenceProperties").write_text(model.replace("kEpsilon", "kOmega"))
    # The RAS tutorial includes dozens of illustrative post-processing
    # functions (including a flow setter). Run just the physical solver.
    control = (tutorial / "system/controlDict").read_text().split("\nfunctions\n")[0]
    for key, value in [("startFrom", "startTime"), ("deltaT", settings["dt"]),
                       ("endTime", f'{settings["dt"] * settings["steps"]:g}'),
                       ("writeInterval", settings["steps"] + 1 if args.no_write else settings["steps"])]:
        control = replace(control, key, value)
    # Retain full mesh and initial-field precision during domain decomposition.
    (system / "controlDict").write_text(replace(control, "writePrecision", 17))
    decomp = (tutorial / "system/decomposeParDict").read_text()
    decomp = replace(decomp, "numberOfSubdomains", args.ranks)
    shape_text = "(" + " ".join(map(str, shape)) + ")"
    (system / "decomposeParDict").write_text(re.sub(r"\([23] [23] 1\)", shape_text, decomp))
    for cmd in ("checkMesh", "decomposePar") if args.ranks > 1 else ("checkMesh",):
        with (case / (cmd + ".log")).open("w") as out:
            subprocess.run([cmd, "-case", str(case)], stdout=out, stderr=subprocess.STDOUT, check=True)
    check = (case / "checkMesh.log").read_text()
    if "Mesh OK." not in check:
        raise ValueError("checkMesh failed, inspect " + str(case))
    (system / "controlDict").write_text(control)
    info["tutorial"] = str(tutorial)
    info["ranks"] = args.ranks
    info["decomposition"] = shape
    info["resultOutputDisabled"] = args.no_write
    info["tutorialNumericsSHA256"] = {
        name: sha(tutorial / "system" / name) for name in ("fvSchemes", "fvSolution")}
    info["files"] = {str(p.relative_to(case)): sha(p) for sub in ("system", "constant", "0")
                     for p in sorted((case / sub).rglob("*")) if p.is_file()}
    for i in range(args.ranks if args.ranks > 1 else 0):
        for path in (case / f"processor{i}").rglob("*"):
            if path.is_file():
                info["files"][str(path.relative_to(case))] = sha(path)
    (case / "mesh.json").write_text(json.dumps(info, indent=2) + "\n")
    print(case, info["cells"], "cells", info["faces"], "faces", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to enable mesh and field checks")
    main()
