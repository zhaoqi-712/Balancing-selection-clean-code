"""scripts/run_balsel.sh: the generic launcher for any machine or SLURM cluster."""

import os
import shutil
import subprocess

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRIPT = os.path.join(REPO, "scripts", "run_balsel.sh")


def run(args, env_path):
    env = dict(os.environ, PATH=env_path)
    return subprocess.run(["bash", SCRIPT, *args], capture_output=True, text=True, env=env)


def test_syntax_and_help():
    assert subprocess.run(["bash", "-n", SCRIPT]).returncode == 0
    result = run(["--help"], os.environ["PATH"])
    assert result.returncode == 0 and "sbatch" in result.stdout and "BALSEL_ENV" in result.stdout
    assert run([], os.environ["PATH"]).returncode == 2


def test_missing_config_and_tools(tmp_path):
    result = run([str(tmp_path / "none.yml")], os.environ["PATH"])
    assert result.returncode == 2 and "config file not found" in result.stderr
    config = tmp_path / "c.yml"
    config.write_text("species: s\n")
    result = run([str(config)], "/usr/bin:/bin")
    if shutil.which("minimap2", path="/usr/bin:/bin"):
        pytest.skip("minimap2 is installed system-wide")
    assert result.returncode == 2 and "not found on PATH" in result.stderr and "minimap2" in result.stderr
