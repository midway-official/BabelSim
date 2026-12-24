"""Adaptive pressure-corrector limits for steady and transient SIMPLE."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import argparse

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument('--solver', type=Path, required=True)
solver = parser.parse_args().solver.resolve()


def set_values(text, block_name, values):
    lines = text.splitlines()
    header = f"{block_name} {{"
    start = next((i for i, line in enumerate(lines) if line.strip() == header), None)
    if start is None:
        raise AssertionError(f"missing {block_name} block")
    end = next((i for i in range(start + 1, len(lines)) if lines[i].strip() == "}"), None)
    if end is None:
        raise AssertionError(f"unclosed {block_name} block")
    for key, value in values.items():
        found = next((i for i in range(start + 1, end)
                      if lines[i].strip() and
                      lines[i].strip().split(maxsplit=1)[0] == key), None)
        replacement = f"    {key} {value}"
        if found is None:
            lines.insert(end, replacement)
            end += 1
        else:
            lines[found] = replacement
    return "\n".join(lines) + "\n"


def run_case(base, solver_name, transient, minimum, maximum, continuity, label, ranks=1):
    case = base / label
    shutil.copytree(ROOT / 'cases/cavity', case,
                    ignore=shutil.ignore_patterns('results', 'post'))
    case_file = case / 'case.bs'
    case_file.write_text(case_file.read_text().replace('solver simple', f'solver {solver_name}'))
    if transient:
        (case / 'control.bs').write_text('startTime 0\nendTime 0.01\ndeltaT 0.01\n')
        methods = case / 'numerics/methods.bs'
        methods.write_text(methods.read_text().replace('time steady', 'time euler'))
    solution = case / 'numerics/solution.bs'
    settings = set_values(solution.read_text(), 'coupling', {
        'maxIterations': 1,
        'nCorrectors': minimum,
        'maxCorrectors': maximum,
    })
    settings = set_values(settings, 'convergence', {'continuity': continuity})
    solution.write_text(settings)

    process = subprocess.run(
        ['mpirun', '-np', str(ranks), str(solver), '-case', str(case)],
        env={**os.environ, 'OMP_NUM_THREADS': '1'},
        capture_output=True, text=True, timeout=120)
    if process.returncode not in (0, 2):
        raise AssertionError(process.stdout + process.stderr)
    name = 'Transient SIMPLE' if transient else 'SIMPLE'
    lines = [line for line in process.stdout.splitlines() if line.startswith(f'{name} 1 ')]
    if not lines:
        raise AssertionError(process.stdout + process.stderr)
    match = re.search(r'\bcorrectors=(\d+)\b', lines[-1])
    if not match:
        raise AssertionError(f"missing corrector count in {lines[-1]!r}")
    mass_match = re.search(r'\bmass=([^ ]+)', lines[-1])
    if not mass_match:
        raise AssertionError(f"missing continuity residual in {lines[-1]!r}")
    return int(match.group(1)), float(mass_match.group(1))


with tempfile.TemporaryDirectory(prefix='babelsim-simple-correctors-') as temporary:
    root = Path(temporary)
    for solver_name, transient in (('simple', False), ('transientSimple', True)):
        count, _ = run_case(root, solver_name, transient, 2, 6, '1e100', f'{solver_name}-minimum')
        assert count == 2, (solver_name, count)
        count, _ = run_case(root, solver_name, transient, 1, 3, '1e-300', f'{solver_name}-maximum')
        assert count == 3, (solver_name, count)
        _, baseline_mass = run_case(root, solver_name, transient, 1, 1, '1e100',
                                    f'{solver_name}-baseline', ranks=2)
        tolerance = max(baseline_mass * 0.5, 1e-300)
        count, mass = run_case(root, solver_name, transient, 1, 6, f'{tolerance:.17g}',
                               f'{solver_name}-threshold', ranks=2)
        assert count > 1, (solver_name, baseline_mass, tolerance, count)
        if count < 6:
            assert mass <= tolerance, (solver_name, baseline_mass, tolerance, count, mass)

print('simple_corrector_test: steady/transient minimum, residual threshold and cap passed')
