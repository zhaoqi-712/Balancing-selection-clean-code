"""Run external programs with logging."""

from __future__ import annotations

import shutil
import subprocess

from .log import get_logger

log = get_logger("tools")


class ToolError(RuntimeError):
    pass


def require(*programs: str) -> None:
    missing = [p for p in programs if shutil.which(p) is None]
    if missing:
        raise ToolError(f"program(s) not found on PATH: {', '.join(missing)}")


def run(
    cmd,
    stdout_path: str | None = None,
    check: bool = True,
    cwd: str | None = None,
    shell: bool = False,
    capture_stderr: bool = False,
) -> subprocess.CompletedProcess:
    """Run a command. With ``stdout_path`` the standard output is written to that file."""
    text = cmd if isinstance(cmd, str) else " ".join(str(c) for c in cmd)
    log.debug("run: %s", text)
    stderr = subprocess.PIPE if capture_stderr else None
    if stdout_path:
        with open(stdout_path, "w") as out:
            return subprocess.run(cmd, stdout=out, stderr=stderr, check=check, cwd=cwd, shell=shell)
    return subprocess.run(cmd, stderr=stderr, check=check, cwd=cwd, shell=shell)
