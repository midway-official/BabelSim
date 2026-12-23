#!/usr/bin/env python3
"""Compare final BabelSim and OpenFOAM cell fields by global cell id."""
import argparse
import json
from pathlib import Path
import re

import numpy as np


def babel_fields(case, label, ranks):
    output = {}
    count, time_value = None, None
    for rank in range(ranks):
        root = case / "results" / label / f"rank-{rank:04d}"
        lines = [line.split() for line in (root / "metadata.bs").read_text().splitlines()]
        metadata = {line[0]: line[1] for line in lines if len(line) == 2}
        if int(metadata["rank"]) != rank or int(metadata["ranks"]) != ranks:
            raise ValueError(f"inconsistent BabelSim result metadata in {root}")
        current_count, current_time = int(metadata["global_cell_count"]), float(metadata["time"])
        if count is not None and (count != current_count or time_value != current_time):
            raise ValueError("BabelSim rank results have different meshes or times")
        count, time_value = current_count, current_time
        for tokens in lines:
            if tokens[0] != "field" or tokens[-1] != "cell":
                continue
            name = tokens[1]
            rows = np.loadtxt(root / f"{name}.csv", delimiter=",", skiprows=1, ndmin=2)
            ids = rows[:, 0].astype(np.int64)
            if (not np.array_equal(ids, rows[:, 0]) or len(np.unique(ids)) != len(ids)
                    or ids.min() < 0 or ids.max() >= count or not np.isfinite(rows).all()):
                raise ValueError(f"invalid or duplicate global ids in {root}/{name}.csv")
            if name not in output:
                output[name] = (np.empty((count, rows.shape[1] - 4)), np.zeros(count, bool))
            values, seen = output[name]
            if seen[ids].any():
                raise ValueError(f"duplicate ownership in {root}/{name}.csv")
            values[ids] = rows[:, 4:]
            seen[ids] = True
    if not output or any(not seen.all() for _, seen in output.values()):
        raise ValueError("incomplete global cell coverage in BabelSim results")
    return {name: values for name, (values, _) in output.items()}, count, time_value


def foam_list(path, count=None):
    text = path.read_text()
    if "internalField" in text:
        text = text[text.index("internalField"):]
        uniform = re.match(r"internalField\s+uniform\s+([^;]+);", text)
        if uniform:
            if count is None:
                raise ValueError(f"uniform field requires its cell count: {path}")
            values = np.fromstring(uniform[1].strip("()"), sep=" ")
            return np.broadcast_to(values, (count, len(values)))
    match = re.search(r"\n(\d+)\s*\(\s*\n", text)
    if not match:
        raise ValueError(f"unsupported OpenFOAM list format: {path}")
    count = int(match[1])
    body_start = match.end()
    body_end = text.find("\n)", body_start)
    if body_end < 0:
        raise ValueError(f"unterminated OpenFOAM list: {path}")
    body = text[body_start:body_end].replace("(", " ").replace(")", " ")
    values = np.fromstring(body, sep=" ")
    if len(values) % count:
        raise ValueError(f"wrong OpenFOAM list length: {path}")
    return values.reshape(count, -1)


def foam_fields(case, trial, ranks, wanted, count):
    output = {}
    seen = np.zeros(count, bool)
    for rank in range(ranks):
        root = trial / "fields" / f"processor{rank}"
        ids = (foam_list(case / "foam" / f"processor{rank}" /
                        "constant/polyMesh/cellProcAddressing").ravel().astype(np.int64)
               if ranks > 1 else np.arange(count))
        if (ids.min() < 0 or ids.max() >= count or len(np.unique(ids)) != len(ids)
                or seen[ids].any()):
            raise ValueError("invalid global cell ownership in OpenFOAM decomposition")
        seen[ids] = True
        for name in wanted:
            filename = "nut" if name == "mut" else name
            values = foam_list(root / filename, len(ids))
            if len(values) != len(ids) or not np.isfinite(values).all():
                raise ValueError(f"cell count mismatch in {root}/{filename}")
            if name not in output:
                output[name] = np.empty((count, values.shape[1]))
            output[name][ids] = values
    if not seen.all():
        raise ValueError("incomplete global cell coverage in OpenFOAM results")
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("babel_case", type=Path)
    parser.add_argument("babel_run")
    parser.add_argument("foam_case", type=Path)
    parser.add_argument("foam_trial", type=Path)
    parser.add_argument("--ranks", type=int, required=True)
    parser.add_argument("--fields", nargs="+", default=["U", "p"])
    parser.add_argument("--pressure-demean", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    babel, count, time_value = babel_fields(args.babel_case, args.babel_run, args.ranks)
    foam = foam_fields(args.foam_case, args.foam_trial, args.ranks, args.fields, count)
    result = {"ranks": args.ranks, "cells": count, "time": time_value,
              "pressureDemeaned": args.pressure_demean, "fields": {}}
    for name in args.fields:
        if name not in babel or name not in foam or babel[name].shape != foam[name].shape:
            raise ValueError(f"missing field or global-id coverage mismatch for {name}")
        lhs, rhs = babel[name], foam[name]
        if args.pressure_demean and name == "p":
            lhs -= lhs.mean(axis=0)
            rhs -= rhs.mean(axis=0)
        difference = lhs - rhs
        ref_norm = float(np.linalg.norm(rhs))
        result["fields"][name] = {
            "cells": count,
            "maxAbs": float(np.max(np.abs(difference))),
            "relativeL2": float(np.linalg.norm(difference) / ref_norm) if ref_norm else None,
            "babelRms": float(np.sqrt(np.mean(lhs * lhs))),
            "openfoamRms": float(np.sqrt(np.mean(rhs * rhs))),
        }
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(encoded)
    print(encoded, end="")


if __name__ == "__main__":
    main()
