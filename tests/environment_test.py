#!/usr/bin/env python3
"""Check BabelSim's host-tool environment isolation."""

from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
WRAPPER = ROOT / "tools" / "babelsim-env"


def run_probe(*command: str) -> str:
    environment = os.environ.copy()
    environment["LD_LIBRARY_PATH"] = (
        "/opt/xilinx/Vitis/2019.2/lib/lnx64.o/Ubuntu:"
        "/tmp/babelsim-host-libs:/opt/xilinx/Vivado/2019.2/lib"
    )
    environment["PATH"] = "/opt/xilinx/Vitis/2019.2/bin:/usr/bin:/tmp/babelsim-bin"
    environment["PKG_CONFIG_PATH"] = "/opt/xilinx/Vitis/2019.2/lib/pkgconfig:/tmp/babelsim-pkg"
    environment["PYTHONHOME"] = "/opt/xilinx/Vitis/2019.2/python"
    result = subprocess.run(
        [str(WRAPPER), *command],
        cwd=ROOT,
        env=environment,
        text=True,
        capture_output=True,
        check=False,
    )
    if result.returncode:
        raise AssertionError(
            f"wrapper failed with {result.returncode}\nstdout={result.stdout}\nstderr={result.stderr}"
        )
    return result.stdout


def run_vendor_only_probe(*command: str) -> str:
    environment = os.environ.copy()
    environment["PATH"] = "/opt/xilinx/Vitis/2019.2/bin"
    environment["LD_LIBRARY_PATH"] = "/opt/xilinx/Vitis/2019.2/lib/lnx64.o/Ubuntu"
    environment["PYTHONHOME"] = "/opt/xilinx/Vitis/2019.2/python"
    result = subprocess.run(
        [str(WRAPPER), *command],
        cwd=ROOT,
        env=environment,
        text=True,
        capture_output=True,
        check=False,
    )
    if result.returncode:
        raise AssertionError(
            f"vendor-only wrapper failed with {result.returncode}\n"
            f"stdout={result.stdout}\nstderr={result.stderr}"
        )
    return result.stdout


def main() -> None:
    if not WRAPPER.is_file() or not os.access(WRAPPER, os.X_OK):
        raise AssertionError(f"missing executable environment wrapper: {WRAPPER}")

    probe = r'''
import os
for name in ("PATH", "LD_LIBRARY_PATH", "PKG_CONFIG_PATH"):
    value = os.environ.get(name, "")
    assert all("xilinx" not in item.lower() and "vitis" not in item.lower()
               and "vivado" not in item.lower() for item in value.split(":"))
assert "/tmp/babelsim-host-libs" in os.environ["LD_LIBRARY_PATH"]
assert "/tmp/babelsim-pkg" in os.environ["PKG_CONFIG_PATH"]
assert os.environ["BABELSIM_ENV_ACTIVE"] == "1"
'''
    run_probe(sys.executable, "-c", probe)

    shell_probe = 'test "$BABELSIM_ENV_ACTIVE" = 1 && test -z "$PYTHONHOME"'
    run_probe("-c", shell_probe)
    run_vendor_only_probe(sys.executable, "-c", "assert __import__('sys').executable")
    print("BabelSim host environment isolation passed")


if __name__ == "__main__":
    main()
