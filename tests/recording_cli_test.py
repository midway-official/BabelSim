"""Exercise the production CLI with a solver-free recording backend."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

solver = Path(sys.argv[1]).resolve()
root = Path(__file__).resolve().parents[1]
libraries = subprocess.check_output(["ldd", solver], text=True)
assert "libpetsc" not in libraries.lower(), libraries
listing = subprocess.check_output([solver, "-list"], text=True, timeout=60)
assert "heat" in listing and "piso" in listing, listing
with tempfile.TemporaryDirectory(prefix="babelsim-recording-") as directory:
    case = Path(directory) / "heat"
    shutil.copytree(root / "cases/heat", case, ignore=shutil.ignore_patterns("results", "post"))
    subprocess.run([solver, "-case", case, "-time", "recording"], check=True, timeout=60)
    assert list((case / "results/recording").rglob("T.csv"))
print("recording_cli_test: linked and ran production CLI without PETSc")
