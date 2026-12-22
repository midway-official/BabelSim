#!/usr/bin/env python3
"""Recreate the accepted 2026-09-28 solver-only experiments in a fresh directory."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys

import generate_mpi_scaling_case as heat


def set_block_value(text, block_name, key, value):
    lines = text.splitlines()
    header = f'{block_name} {{'
    try:
        start = next(i for i, line in enumerate(lines) if line.strip() == header)
    except StopIteration as error:
        raise ValueError(f'missing block {block_name}') from error
    end = next((i for i in range(start + 1, len(lines)) if lines[i].strip() == '}'), None)
    if end is None:
        raise ValueError(f'unclosed block {block_name}')
    replacement = f'    {key} {value}'
    found = next((i for i in range(start + 1, end)
                  if lines[i].strip().split(maxsplit=1)[0] == key), None)
    if found is None:
        lines.insert(end, replacement)
    else:
        lines[found] = replacement
    return '\n'.join(lines) + '\n'


def variant(base, target, old, new, extra=None, block_name=None):
    shutil.copytree(base, target)
    solution = target / 'numerics/solution.bs'
    text = solution.read_text()
    if block_name is None:
        if text.count(old) != 1:
            raise ValueError(f'expected exactly one configuration entry: {old}')
        text = text.replace(old, new)
    else:
        text = set_block_value(text, block_name, old, new)
    if extra is not None:
        block_name, key, value = extra
        text = set_block_value(text, block_name, key, value)
    solution.write_text(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--include-naca', action='store_true', help='also copy current NACA inputs for a five-step pressure-PC comparison')
    args = parser.parse_args()
    root = args.output.resolve()
    if root.exists():
        parser.error('output must be a new directory')
    root.mkdir(parents=True)
    for label, n in [('101', 37), ('500', 63)]:
        base = root / f'heat{label}-hypre'
        base.mkdir()
        mesh = base / 'mesh.mesh'
        info = heat.write_mesh(mesh, n, 0.15, 'heat')
        heat.write_case(base, mesh)
        info.update(case=str(base), meshBytes=mesh.stat().st_size)
        (base / 'generation.json').write_text(json.dumps(info, indent=2) + '\n')
        variant(base, root / f'heat{label}-bjacobi', 'preconditioner hypre', 'preconditioner blockJacobi')
        if label == '101':
            variant(base, root / 'heat101-gamg1', 'preconditioner hypre', 'preconditioner gamg',
                    ('linearSolver temperature', 'amgSmoothingSteps', 1))
    base = root / 'piso101-hypre'
    subprocess.run([sys.executable, str(Path(__file__).with_name('generate_mpi_flow_case.py')),
                    '--mesh-case', str(root / 'heat101-hypre'), '--output', str(base),
                    '--solver', 'piso'], check=True)
    (base / 'control.bs').write_text('startTime 0\nendTime 0.05\ndeltaT 0.01\n')
    solution = base / 'numerics/solution.bs'
    text = set_block_value(solution.read_text(), 'coupling', 'nCorrectors', 8)
    text = set_block_value(text, 'convergence', 'coupling', '1e-5')
    text = set_block_value(text, 'coupling', 'maxCorrectors', 50)
    solution.write_text(text)
    output = base / 'output.bs'
    output.write_text(output.read_text().replace('writeInterval 1', 'writeInterval 5'))
    variant(base, root / 'piso101-gamg1',
            'preconditioner', 'gamg',
            ('linearSolver pressureCorrection', 'amgSmoothingSteps', 1),
            'linearSolver pressureCorrection')
    if args.include_naca:
        source = Path(__file__).resolve().parents[1] / 'cases/naca0012'
        base = root / 'naca-hypre'
        base.mkdir()
        for name in ('case.bs', 'control.bs', 'output.bs'):
            shutil.copy2(source / name, base / name)
        for name in ('mesh', 'fields/initial', 'physics', 'numerics'):
            shutil.copytree(source / name, base / name)
        (base / 'control.bs').write_text('startTime 0\nendTime 0.05\ndeltaT 0.01\n')
        (base / 'output.bs').write_text('directory results\nrun final\nwriteInterval 5\n')
        variant(base, root / 'naca-gamg1',
                'preconditioner', 'gamg',
                ('linearSolver pressureCorrection', 'amgSmoothingSteps', 1),
                'linearSolver pressureCorrection')
    print(f'Created {9 if args.include_naca else 7} cases in {root}')


if __name__ == '__main__':
    main()
