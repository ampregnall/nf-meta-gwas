"""Helpers for testing the scripts in bin/. Run from the repository root:
    python -m pytest tests/python
Set PIPELINE_BIN to test a different copy of bin/."""

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pytest

BIN = Path(os.environ.get("PIPELINE_BIN", Path(__file__).parents[2] / "bin")).resolve()


@pytest.fixture
def run_script(tmp_path):
    """Run a script in a temporary directory, and fail the test if the script fails."""

    def run(name, *args):
        result = subprocess.run(
            [sys.executable, str(BIN / name), *map(str, args)],
            cwd=tmp_path, capture_output=True, text=True,
        )
        assert result.returncode == 0, result.stdout + result.stderr
        return result

    return run


@pytest.fixture
def load_script():
    """Import a script from bin/ without running main()."""

    def load(name):
        sys.dont_write_bytecode = True
        spec = importlib.util.spec_from_file_location(name, BIN / f"{name}.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module

    return load
